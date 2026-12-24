#!/usr/bin/env python3
"""Compare the desktop and web presets using the shared headless solver."""

import argparse
import ast
from dataclasses import asdict, dataclass, field
import hashlib
from importlib.metadata import version
import json
import math
from pathlib import Path
import subprocess
from types import SimpleNamespace

import numpy as np
from hotjass.core import BeamParams, HotJassModel, PlasmaParams
from hotjass.physics import E_CHARGE

ROOT = Path(__file__).resolve().parents[1]
MACHINES = (("PONTE", "PONTE"), ("ITER", "ITER"), ("JET", "JET"),
            ("ST40", "ST40"), ("T-15MD", "T-15MD"), ("TCV", "TCV"))


def assignments(nodes):
    return {target.id: node.value for node in nodes if isinstance(node, ast.Assign)
            for target in node.targets if isinstance(target, ast.Name)}


def load_functions(nodes, names, namespace, path):
    functions = {node.name: node for node in nodes if isinstance(node, ast.FunctionDef)}
    module = ast.Module(body=[functions[name] for name in names], type_ignores=[])
    exec(compile(module, str(path), "exec"), namespace)


class Entry:
    def __init__(self, value=None):
        self.value = value

    def get(self):
        return self.value

    def set(self, value):
        self.value = value

    def delete(self, *_):
        self.value = ""

    def insert(self, _, value):
        self.value = value


class DesktopControls(SimpleNamespace):
    def __getattr__(self, name):
        # All preset-owned variables are initialized by _apply_preset.
        if name.endswith("_var") or "_var_" in name:
            widget = Entry()
            setattr(self, name, widget)
            return widget
        raise AttributeError(name)


def desktop_model(path, name):
    tree = ast.parse(path.read_bytes(), filename=str(path))
    app_class = next(node for node in tree.body
                     if isinstance(node, ast.ClassDef) and node.name == "HIJassApp")
    globals_ = assignments(tree.body)
    scope = {"np": np, "HotJassModel": HotJassModel}
    for key in ("DEFAULT_EQUILIBRIUM", "CONFINEMENT_MODES", "ORBIT_MODELS", "CX_MODELS", "ROTATION_MODELS", "BALANCE_MODES",
                "SHINE_LABEL_TO_MODEL", "BEAM_SHARE_FIELDS", "DEFAULT_BEAM_ENERGY_FRACTIONS"):
        scope[key] = ast.literal_eval(globals_[key])
    from operating_point_rotation import NativeRotationSettings

    scope["ROTATION_DEFAULTS"] = NativeRotationSettings()
    scope["ROTATION_FIELDS"] = eval(compile(ast.Expression(globals_["ROTATION_FIELDS"]), str(path), "eval"), scope)
    load_functions(app_class.body, ("_set_entry", "_apply_preset", "_apply_inputs"), scope, path)
    config = assignments(app_class.body)
    app = DesktopControls(entries={}, _run=lambda: None,
                          _highlight_active_preset=lambda: None,
                          **{key: ast.literal_eval(config[key]) for key in
                             ("PRESET_ALIASES", "PLASMA_PRESETS", "MODEL_PRESETS",
                              "PLASMA_FIELDS", "MACHINE_HEATING_PRESETS")})
    init = next(node for node in app_class.body if isinstance(node, ast.FunctionDef)
                and node.name == "__init__")
    # Reuse the desktop's actual model construction and model settings.
    model_setup = [node for node in init.body if isinstance(node, ast.Assign)
                   and any(ast.unparse(target) == "self.model"
                           or ast.unparse(target).startswith("self.model.")
                           for target in node.targets)]
    exec(compile(ast.Module(body=model_setup, type_ignores=[]), str(path), "exec"),
         {**scope, "self": app})
    app.entries.update({f"plasma.{key}": Entry(str(default))
                        for _, key, default in app.PLASMA_FIELDS})
    # The preset initializes the remaining entry values. Register the
    # actual rail's entry keys so _set_entry sees the same widget layout.
    rail = next(node for node in app_class.body if isinstance(node, ast.FunctionDef)
                and node.name == "_build_rail")
    for node in ast.walk(rail):
        if not isinstance(node, ast.Call) or ast.unparse(node.func) != "self._add_entries":
            continue
        prefix, rows = node.args[1:3]
        if not isinstance(rows, ast.List):
            continue
        prefixes = (ast.literal_eval(prefix),) if isinstance(prefix, ast.Constant) else ("beam0", "beam1")
        for rail_prefix in prefixes:
            keys = [ast.literal_eval(row.elts[1]) for row in rows.elts if isinstance(row, ast.Tuple)]
            if rail_prefix.startswith("beam"):
                keys.extend(key for _, key in scope["BEAM_SHARE_FIELDS"])
            app.entries.update({f"{rail_prefix}.{key}": Entry() for key in keys})
    app.entries.update({f"rotation.{key}": Entry() for _, key, _ in scope["ROTATION_FIELDS"]})
    app._set_entry = lambda key, value: scope["_set_entry"](app, key, value)
    scope["_apply_preset"](app, name)
    errors = scope["_apply_inputs"](app, app.model)
    if errors:
        raise ValueError(f"{name} desktop input errors: {', '.join(errors)}")
    return app.model


class RailFrame:
    """Single-column table used by the actual web rail-loading functions."""

    def __init__(self, values):
        self.values = dict(values)
        self.loc = self

    def __getitem__(self, key):
        return self.values if key == "Value" else self.values[key[0]]

    def __setitem__(self, key, value):
        self.values[key[0]] = value

    def copy(self):
        return RailFrame(self.values)


def web_rail(path):
    tree = ast.parse(path.read_bytes(), filename=str(path))
    nodes = assignments(tree.body)
    scope = dict(np=np, PlasmaParams=PlasmaParams, BeamParams=BeamParams,
                 HotJassModel=HotJassModel, _highlight_machine=lambda _: None,
                 status=SimpleNamespace(object=""), machine_state={"selected": None, "custom_name": None})
    for key in ("DEVICE_PRESETS", "NBI_FRAC_KEYS", "NBI_FRAC_DEFAULTS", "NBI_SIZE_DEFAULTS", "NBI_STRING_KEYS",
                "FIELD_DEFAULTS", "SUM_GROUPS", "SUM_GROUP_DEFAULTS", "CONFINEMENT_MODES",
                "CONFINEMENT_MODE_MAP", "SHINE_THROUGH_MODELS", "SHINE_LABEL_TO_MODEL",
                "ORBIT_MODELS", "ORBIT_MODEL_MAP", "CX_MODELS", "CX_MODEL_MAP",
                "ROTATION_MODELS", "ROTATION_MODEL_MAP", "FAST_PRESSURE_PITCH2"):
        scope[key] = eval(compile(ast.Expression(nodes[key]), str(path), "eval"), scope)
    scope["_RAIL_TABLES"] = []
    rows_by_table = {}
    for name_prefix in ("plasma", "nbi1", "nbi2", "ecrh", "icrh", "cx_manual", "rotation_manual"):
        data = {}
        for row in nodes[name_prefix.upper() + "_ROWS"].elts:
            if isinstance(row, ast.Starred):
                data.update((key, str(value)) for key, value in scope["NBI_FRAC_DEFAULTS"].items()
                            if key.startswith(name_prefix + "_"))
            else:
                key, default = map(ast.literal_eval, (row.elts[0], row.elts[2]))
                data[key] = default
        table = SimpleNamespace(value=RailFrame(data))
        scope[name_prefix + "_table"] = table
        rows_by_table[name_prefix.upper() + "_ROWS"] = [(key, None, value, None) for key, value in data.items()]
        scope[name_prefix.upper() + "_KEYS"] = list(data)
        scope[name_prefix + "_baseline"] = data.copy()
        scope["_RAIL_TABLES"].append(table)

    for key in ("confinement_select", "equip_checkbox", "nbi1_direction_select", "nbi2_direction_select",
                "profile_avg_checkbox", "alpha_confined_slider", "tauE_enh_slider", "shine_through_select",
                "orbit_model_select", "cx_model_select", "rotation_model_select", "cm_energy_checkbox",
                "delayed_loss_slider", "beam_beam_checkbox", "fast_pressure_select"):
        initial = next(kw.value for kw in nodes[key].keywords if kw.arg == "value")
        scope[key] = SimpleNamespace(value=ast.literal_eval(initial))
    load_functions(tree.body, ("_parse_float", "_is_empty", "_empty_default", "_group_has_share",
                               "_raw_rail_values", "_apply_table_values", "apply_rail_values",
                               "_select_machine", "_nbi_val", "_plasma_val", "_rail_text", "_build_model",
                               "rail_values"),
                   scope, path)
    scope["NEW_MACHINE_CFG"] = eval(compile(ast.Expression(nodes["NEW_MACHINE_CFG"]), str(path), "eval"),
                                    rows_by_table)
    return scope


def web_model(path, name):
    scope = web_rail(path)
    scope["_select_machine"](name)
    model = scope["_build_model"]()
    if name in ("JET", "TCV") and (model.plasma.centrepost_radius != -1.0
                                  or not model.plasma.enable_equipartition):
        raise ValueError(f"{name}: clean web state must have automatic centre-post radius and exchange on")
    return model


@dataclass
class Comparison:
    rtol: float
    atol: float
    finite: int = 0
    matching_nan: int = 0
    matching_pos_inf: int = 0
    matching_neg_inf: int = 0
    exact_non_numeric: int = 0
    failed: int = 0
    max_absolute: float = 0.0
    max_relative: float = 0.0
    examples: list[str] = field(default_factory=list)

    def mismatch(self, path, detail):
        self.failed += 1
        if len(self.examples) < 10:
            self.examples.append(f"{path}: {detail}")

    def compare(self, left, right, path):
        if isinstance(left, dict) and isinstance(right, dict):
            if left.keys() != right.keys():
                self.mismatch(path, f"different keys: {sorted(left.keys() ^ right.keys())}")
            for key in sorted(left.keys() & right.keys()):
                self.compare(left[key], right[key], f"{path}.{key}")
        elif isinstance(left, (np.ndarray, list, tuple)) and isinstance(right, (np.ndarray, list, tuple)):
            if len(left) != len(right):
                self.mismatch(path, f"lengths {len(left)} vs {len(right)}")
            for index, (a, b) in enumerate(zip(left, right)):
                self.compare(a, b, f"{path}[{index}]")
        elif isinstance(left, (dict, np.ndarray, list, tuple)) or isinstance(right, (dict, np.ndarray, list, tuple)):
            self.mismatch(path, f"incompatible structure: {type(left).__name__} vs {type(right).__name__}")
        elif (isinstance(left, (bool, np.bool_)) or isinstance(right, (bool, np.bool_))
              or not isinstance(left, (int, float, np.number))
              or not isinstance(right, (int, float, np.number))):
            if left == right:
                self.exact_non_numeric += 1
            else:
                self.mismatch(path, f"{left!r} vs {right!r}")
        elif not (math.isfinite(left) and math.isfinite(right)):
            if math.isnan(left) and math.isnan(right):
                self.matching_nan += 1
            elif left == right and left == math.inf:
                self.matching_pos_inf += 1
            elif left == right and left == -math.inf:
                self.matching_neg_inf += 1
            else:
                self.mismatch(path, f"{left!r} vs {right!r} (non-finite mismatch)")
        else:
            self.finite += 1
            absolute = abs(float(left) - float(right))
            scale = max(abs(float(left)), abs(float(right)))
            relative = absolute / scale if scale else 0.0
            self.max_absolute = max(self.max_absolute, absolute)
            self.max_relative = max(self.max_relative, relative)
            if absolute > self.atol + self.rtol * scale:
                self.mismatch(path, f"{left!r} vs {right!r} (abs {absolute:.6g}, rel {relative:.6g})")


def scan_with_points(model, grid):
    # The public scan masks infeasible values. Capture every raw solve as well.
    points = []
    original = model._solve_point

    def capture(*args, **kwargs):
        point = original(*args, **kwargs)
        points.append(point)
        return point

    model._solve_point = capture
    try:
        scan = model.density_scan(grid)
    finally:
        del model._solve_point
    if len(points) != len(grid):
        raise RuntimeError(f"Expected {len(grid)} solves, collected {len(points)}")
    return scan, points


def compare_machine(desktop, reference, names, rtol, atol):
    desktop_name, web_name = names
    hi = desktop_model(desktop, desktop_name)
    web = web_model(reference, web_name)
    grid = np.linspace(hi.plasma.n_e_min, hi.plasma.n_e_max, 21)
    a, pa = scan_with_points(hi, grid)
    b, pb = scan_with_points(web, grid)

    inputs = Comparison(0.0, 0.0)
    desktop_plasma = asdict(hi.plasma)
    web_plasma = asdict(web.plasma)
    for scan_bound in ("n_e_min", "n_e_max"):
        desktop_plasma.pop(scan_bound)
        web_plasma.pop(scan_bound)
    for name, left, right in (
        ("density", a["n_e_requested"], b["n_e_requested"]),
        ("PlasmaParams", desktop_plasma, web_plasma),
        ("BeamParams", [asdict(beam) for beam in hi.beams], [asdict(beam) for beam in web.beams]),
        ("TokamakConfig", asdict(hi._tokamak_config()), asdict(web._tokamak_config())),
        ("BeamSpec", [asdict(beam) for beam in hi._beam_specs()],
         [asdict(beam) for beam in web._beam_specs()]),
        ("stored_tau_E", (hi.plasma.tauE_e, hi.plasma.tauE_i), (web.plasma.tauE_e, web.plasma.tauE_i)),
        ("auxiliary_power_W", hi._aux_powers_w(), web._aux_powers_w()),
    ):
        inputs.compare(left, right, name)

    comparison = Comparison(rtol, atol)
    comparison.compare(a, b, "density_scan")
    points = []
    for density, left, right in zip(grid, pa, pb):
        comparison.compare(asdict(left), asdict(right), f"OperatingPoint(ne={density:g})")
        # Derived volume-integrated fast-ion energy in joules.
        left_energy = left.nb0_m3 * hi.plasma_volume() * left.avg_fast_energy_keV * 1e3 * E_CHARGE
        right_energy = right.nb0_m3 * web.plasma_volume() * right.avg_fast_energy_keV * 1e3 * E_CHARGE
        comparison.compare(left_energy, right_energy, f"stored_fast_ion_J(ne={density:g})")
        points.append({
            "central_density_m-3": float(density),
            "hi_fns_feasible": bool(left.feasible),
            "hot_jass_feasible": bool(right.feasible),
            "hi_fns_infeasible_reason": left.infeasible_reason,
            "hot_jass_infeasible_reason": right.infeasible_reason,
            "radial_profiles": bool(left.rho_profile) and bool(right.rho_profile),
        })
    return {"hi_fns_preset": desktop_name, "hot_jass_preset": web_name,
            "points": points, "solver_inputs": asdict(inputs), "solver_outputs": asdict(comparison)}


def source_metadata(path):
    commit = subprocess.check_output(["git", "-C", str(path.parent), "rev-parse", "HEAD"], text=True).strip()
    status = subprocess.check_output(
        ["git", "-C", str(path.parent), "status", "--porcelain", "--", path.name], text=True)
    return {"commit": commit, "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "source_modified": bool(status)}


def write_report(path, results):
    lines = ["# HI-FNS and HOT-JASS density-scan regression", "",
             f"- hotjass {results['hotjass_version']}",
             f"- HI-FNS commit `{results['hi_fns']['commit']}`",
             f"- HOT-JASS commit `{results['hot_jass']['commit']}`",
             f"- Absolute tolerance {results['atol']:g}, relative tolerance {results['rtol']:g}.",
             "- Linear 21-point grids use each HI-FNS preset’s scan bounds for both models.",
             "- Input checks compare all preset plasma and beam parameters except scan bounds, "
             "which have no HOT-JASS rail fields.",
             "- Fresh web controls for every preset. JET and TCV require automatic centre-post radius and electron–ion exchange on.",
             "- Both application input paths ran headlessly against the same installed library.",
             "- Compared all scan outputs and raw operating-point fields, including profiles and infeasible states. Matching NaNs and same-sign infinities count separately.", "",
             "| Preset | Density bounds (m⁻³) | HI-FNS feasible | HOT-JASS feasible | Points with radial profiles | Max abs. | Max rel. |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for case in results["machines"]:
        pts = case["points"]
        out = case["solver_outputs"]
        label = case["hi_fns_preset"]
        if label != case["hot_jass_preset"]:
            label += " / " + case["hot_jass_preset"]
        lines.append(f"| {label} | {pts[0]['central_density_m-3']:.2e}–{pts[-1]['central_density_m-3']:.2e} | "
                     f"{sum(p['hi_fns_feasible'] for p in pts)}/{len(pts)} | "
                     f"{sum(p['hot_jass_feasible'] for p in pts)}/{len(pts)} | "
                     f"{sum(p['radial_profiles'] for p in pts)} | {out['max_absolute']:.3g} | {out['max_relative']:.3g} |")
    totals = results["totals"]
    lines.extend(["", f"{totals['paired_points']} paired operating points. "
                  f"{totals['hi_fns_feasible']} feasible in HI-FNS and {totals['hot_jass_feasible']} feasible in HOT-JASS.",
                  f"{totals['finite']} finite numerical comparisons, {totals['matching_nan']} matching NaN pairs, "
                  f"{totals['matching_pos_inf']} matching +∞ pairs and {totals['matching_neg_inf']} matching −∞ pairs.",
                  f"{totals['input_failures']} input and {totals['output_failures']} output mismatches.",
                  "", "Maximum absolute errors use each output’s native units. The JSON report includes the full density grids, per-point feasibility and reasons, and mismatch examples.",
                  "", "## Reproduce",
                  "", "Run from the HI-FNS checkout with its Python environment. The command exits nonzero on a mismatch.",
                  "", '```bash',
                  ".venv/bin/python benchmarks/preset_scan.py --hot-jass ../HOT-Jass_web --out-dir benchmark-results",
                  '```'])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hot-jass", type=Path, default=ROOT.parent / "HOT-Jass_web",
                        help="HOT-JASS checkout containing app.py")
    parser.add_argument("--out-dir", type=Path, default=Path("benchmark-results"))
    parser.add_argument("--rtol", type=float, default=1e-12)
    parser.add_argument("--atol", type=float, default=0.0)
    args = parser.parse_args()
    if not all(math.isfinite(t) and t >= 0 for t in (args.rtol, args.atol)):
        parser.error("tolerances must be finite and nonnegative")
    desktop = ROOT / "hi_fns_app.py"
    web = args.hot_jass.resolve() / "app.py"
    if not web.is_file():
        parser.error(f"HOT-JASS app.py not found at {web}; use --hot-jass")
    results = {"hi_fns": source_metadata(desktop), "hot_jass": source_metadata(web),
               "hotjass_version": version("hotjass"), "rtol": args.rtol, "atol": args.atol,
               "machines": []}
    for names in MACHINES:
        print(f"Comparing {names[0]} / {names[1]}", flush=True)
        results["machines"].append(compare_machine(desktop, web, names, args.rtol, args.atol))
    machines = results["machines"]
    points = [p for case in machines for p in case["points"]]
    results["totals"] = {
        "paired_points": len(points),
        "hi_fns_feasible": sum(p["hi_fns_feasible"] for p in points),
        "hot_jass_feasible": sum(p["hot_jass_feasible"] for p in points),
        "input_failures": sum(case["solver_inputs"]["failed"] for case in machines),
        "output_failures": sum(case["solver_outputs"]["failed"] for case in machines),
        **{key: sum(case["solver_outputs"][key] for case in machines)
           for key in ("finite", "matching_nan", "matching_pos_inf", "matching_neg_inf")},
        **{key: max(case["solver_outputs"][key] for case in machines)
           for key in ("max_absolute", "max_relative")},
    }
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "preset-scan.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    write_report(args.out_dir / "preset-scan.md", results)
    totals = results["totals"]
    print(f"{totals['paired_points']} paired points. Reports: {args.out_dir.resolve()}")
    return int(bool(totals["input_failures"] or totals["output_failures"]))


if __name__ == "__main__":
    raise SystemExit(main())
