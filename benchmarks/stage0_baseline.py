"""Record or check pre-upgrade HI-FNS behavior through the normal Run worker."""

import argparse
from dataclasses import asdict
from importlib.metadata import distribution
import json
from pathlib import Path
import platform
from queue import Queue
from types import MethodType, SimpleNamespace

import numpy as np

from benchmarks.preset_scan import Comparison, MACHINES, ROOT, desktop_model
from hi_fns_app import (
    DEFAULT_EQUILIBRIUM, EQUILIBRIUM_MODELS, FAST_ION_DEFAULTS, PARTICLE_DEFAULTS,
    HIJassApp,
)

REFERENCE = Path(__file__).with_name("results") / "stage0-baseline.json"
POINT_FIELDS = (
    "Te_keV", "Ti_keV", "P_NB_total_w", "P_shine_w", "P_capt_w", "P_orbit_loss_w",
    "P_cx_loss_w", "P_useful_w", "P_delayed_loss_w", "P_e_w", "P_i_w", "f_capture",
    "f_orbit_loss", "f_cx_loss", "pf_thermal_w", "pf_beam_w", "pf_dd_thermal_w",
    "pf_dd_beam_w", "pf_total_w", "neutron_rate_s",
)
CURRENT_FIELDS = ("I_p_A", "I_nb_A", "I_bs_A", "I_ind_A", "q0", "q_edge")
PROFILE_FIELDS = ("deposition_rho", "beam_birth_profiles_m3s", "beam_pitch_profiles")


def json_values(value):
    """Use JSON null for unavailable numeric samples, preserving their positions."""
    if isinstance(value, np.ndarray):
        return json_values(value.tolist())
    if isinstance(value, np.generic):
        return json_values(value.item())
    if isinstance(value, dict):
        return {key: json_values(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [json_values(item) for item in value]
    if isinstance(value, float) and not np.isfinite(value):
        if not np.isnan(value):
            raise ValueError(f"Unexpected infinite value: {value}")
        return None
    return value


def selected(obj, fields):
    return {field: getattr(obj, field) for field in fields}


def run_case(preset, label):
    model = desktop_model(ROOT / "hi_fns_app.py", preset)
    inputs = {"plasma": asdict(model.plasma), "beams": [asdict(b) for b in model.beams]}
    worker = SimpleNamespace(_result_queue=Queue())
    HIJassApp._worker(worker, model, preset, "Operating point", preset,
                      PARTICLE_DEFAULTS, FAST_ION_DEFAULTS, label)
    result = worker._result_queue.get_nowait()
    if not result.ok:
        raise RuntimeError(f"{preset} / {label}: {result.error}")
    op = result.op
    if not op.feasible:
        raise RuntimeError(f"{preset} / {label}: {op.infeasible_reason}")
    current = result.model.current_drive(op)
    np.testing.assert_allclose(
        op.P_NB_total_w, op.P_shine_w + op.P_orbit_loss_w + op.P_cx_loss_w
        + op.P_delayed_loss_w + op.P_e_w + op.P_i_w, rtol=1e-8, atol=1e-6,
        err_msg=f"{preset} / {label} beam power ledger",
    )
    np.testing.assert_allclose(
        current.I_p_A, current.I_nb_A + current.I_bs_A + current.I_ind_A,
        rtol=1e-8, atol=1e-6, err_msg=f"{preset} / {label} current ledger",
    )
    point = {
        "volume_m3": result.volume_m3,
        "operating_point": selected(op, POINT_FIELDS),
        "current": selected(current, CURRENT_FIELDS),
    }
    if preset == "PONTE":
        components = result.model.beam_components()
        edges = np.linspace(0.0, 1.0, 41)
        diagnostics = SimpleNamespace(_component_power_stages=HIJassApp._component_power_stages)
        diagnostics._deposition_power_bins = MethodType(HIJassApp._deposition_power_bins, diagnostics)
        for index, (_, beam) in enumerate(components):
            bins = diagnostics._deposition_power_bins(op, beam, index, result.volume_m3, edges)
            if bins is None:
                raise RuntimeError(f"{label}: confined birth power failed to close for component {index}")
        # Call the same reconstruction used by the deposition plot, before display smoothing.
        heating = {}
        for channel, watts in (("e", op.P_e_w), ("i", op.P_i_w)):
            bins = HIJassApp._nbi_heating_bins(diagnostics, result, components, edges, channel)
            if bins is None:
                raise RuntimeError(f"{label}: missing {channel} heating profile")
            np.testing.assert_allclose(bins.sum() * 1e6, watts, rtol=1e-8, atol=1e-6)
            heating[channel] = bins
        point["profiles"] = {
            **selected(op, PROFILE_FIELDS),
            "heating_edges": edges,
            "heating_MW_per_bin": heating,
            "current": selected(current, ("rho", "j_nb", "j_bs", "q")),
        }
        if label != DEFAULT_EQUILIBRIUM:
            eq = result.model.equilibrium
            point["geometry"] = {
                "axis_m": eq.axis,
                "boundary_bounds_m": eq.boundary.bounds,
                "trace_label": eq.radial_coordinate,
                "trace_edges": result.model.trace.edges,
                "shell_volume_m3": result.model.trace.shell_volume_m3,
            }
    return inputs, result.scan, point


def capture():
    cases = {}
    for preset, _ in MACHINES:
        print(f"{preset} / {DEFAULT_EQUILIBRIUM}", flush=True)
        inputs, scan, point = run_case(preset, DEFAULT_EQUILIBRIUM)
        cases[preset] = {"inputs": inputs, "scan": scan, "points": {DEFAULT_EQUILIBRIUM: point}}
        if preset == "PONTE":
            for label in EQUILIBRIUM_MODELS:
                if label == DEFAULT_EQUILIBRIUM:
                    continue
                print(f"{preset} / {label}", flush=True)
                _, shaped_scan, point = run_case(preset, label)
                if scan.keys() != shaped_scan.keys():
                    raise RuntimeError(f"{label}: reduced scan keys changed")
                for key in scan:
                    np.testing.assert_array_equal(shaped_scan[key], scan[key], err_msg=f"{label} / {key}")
                cases[preset]["points"][label] = point
    return json_values({
        "schema_version": 1,
        "defaults": {
            "equilibrium": DEFAULT_EQUILIBRIUM,
            "particle": asdict(PARTICLE_DEFAULTS),
            "fast_ion": asdict(FAST_ION_DEFAULTS),
        },
        "cases": cases,
    })


def environment():
    packages = {}
    for name in ("beamplasma", "hotjass", "numpy", "scipy", "contourpy", "matplotlib", "customtkinter"):
        package = distribution(name)
        origin = json.loads(package.read_text("direct_url.json") or "{}")
        packages[name] = {"version": package.version, **origin.get("vcs_info", {})}
    return {"python": platform.python_version(), "packages": packages}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path, help="Record a candidate baseline at this path.")
    args = parser.parse_args()
    observed = capture()
    if args.write:
        observed["environment"] = environment()
        args.write.write_text(json.dumps(observed, allow_nan=False, indent=2) + "\n", encoding="utf-8")
        return
    expected = json.loads(REFERENCE.read_text(encoding="utf-8"))
    expected.pop("environment")  # Versions describe the recording environment.
    exact = Comparison(0.0, 0.0)
    for preset in expected["cases"]:
        exact.compare(observed["cases"][preset]["inputs"], expected["cases"][preset]["inputs"], preset)
    exact.compare(observed["defaults"], expected["defaults"], "defaults")
    numerical = Comparison(1e-7, 1e-9)
    numerical.compare(observed, expected, "baseline")
    failures = exact.failed + numerical.failed
    if failures:
        for example in exact.examples + numerical.examples:
            print(example)
        raise SystemExit(f"Stage 0 baseline failed: {failures} mismatches")
    print(f"Stage 0 baseline passed: {numerical.finite} numeric values checked.")


if __name__ == "__main__":
    main()
