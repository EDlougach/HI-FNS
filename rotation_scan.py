"""Scan fixed-total-power co/counter beam splits with the native rotation solver."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np


QUANTITIES = ("omega_rad_s", "domega_dpsi_n_rad_s")


def _fields(record, required, optional=()):
    if not isinstance(record, dict) or not set(required) <= record.keys() <= set(required) | set(optional):
        raise ValueError(f"Expected {', '.join(required)}. Optional: {', '.join(optional)}.")


def _number(value, name):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number.")
    return float(value)


def _name(value, label):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label} must be a nonempty string.")
    return value


def _vector(values, name):
    if not isinstance(values, list) or not values:
        raise ValueError(f"{name} must be a nonempty array.")
    return np.array([_number(value, name) for value in values])


def _digest(document):
    encoded = json.dumps(document, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(encoded).hexdigest()


def _targets(items):
    if not isinstance(items, list) or not items:
        raise ValueError("Supply at least one rotation or shear target.")
    targets = {}
    for item in items:
        _fields(item, ("id", "quantity", "psi_n"), ("minimum", "maximum"))
        key = _name(item["id"], "Target ID")
        psi = _number(item["psi_n"], "Target psi_n")
        lo, hi = item.get("minimum"), item.get("maximum")
        if key in targets or item["quantity"] not in QUANTITIES or not 0 <= psi <= 1:
            raise ValueError(f"{key}: expected a unique ID, recognized quantity and psi_n in [0, 1].")
        if lo is None and hi is None:
            raise ValueError(f"{key}: supply at least one target bound.")
        if lo is not None:
            lo = _number(lo, "Minimum")
        if hi is not None:
            hi = _number(hi, "Maximum")
        if lo is not None and hi is not None and lo > hi:
            raise ValueError(f"{key}: target bounds are reversed.")
        targets[key] = dict(item, minimum=lo, maximum=hi)
    return targets


def _value(psi, omega, target):
    location = target["psi_n"]
    if not psi[0] <= location <= psi[-1]:
        return None
    if target["quantity"] == "omega_rad_s":
        return float(np.interp(location, psi, omega))
    if len(psi) < 2:
        return None
    right = min(max(int(np.searchsorted(psi, location, side="right")), 1), len(psi) - 1)
    return float((omega[right] - omega[right - 1]) / (psi[right] - psi[right - 1]))


def _passes(value, target):
    lo, hi = target["minimum"], target["maximum"]
    return value is not None and (lo is None or value >= lo) and (hi is None or value <= hi)


def _constraint(start, end, lower, upper):
    """Allowed phase interval for an affine target, clipped to [0, 1]."""
    slope = end - start
    if slope == 0:
        return (0.0, 1.0) if _passes(start, {"minimum": lower, "maximum": upper}) else None
    a = -math.inf if lower is None else (lower - start) / slope
    b = math.inf if upper is None else (upper - start) / slope
    if slope < 0:
        a = -math.inf if upper is None else b
        b = math.inf if lower is None else (lower - start) / slope
    lo, hi = max(0.0, a), min(1.0, b)
    return (lo, hi) if lo <= hi else None


def _intersect(intervals):
    if any(interval is None for interval in intervals):
        return None
    lo = max(interval[0] for interval in intervals)
    hi = min(interval[1] for interval in intervals)
    return [lo, hi] if lo <= hi else None


def _powers(total, fraction, co, counter):
    return {co: total * (1.0 - fraction), counter: total * fraction}


def case_at_powers(case, cache, powers, scenario):
    from rotation_torque_cache import scale_case

    response = scale_case(cache, case, power_overrides=powers)
    scales = {}
    for key, name in (
        ("diffusivity_scale", "face_diffusivity_m2_s"),
        ("pinch_scale", "face_pinch_m_s"),
    ):
        scale = _number(scenario.get(key, 1), key)
        if scale < 0:
            raise ValueError(f"{key} must be nonnegative.")
        response["transport"][name] = [value * scale for value in response["transport"][name]]
        scales[key] = scale
    edge = _number(scenario.get("edge_omega_rad_s", response["samples"][0]["edge_omega_rad_s"]), "Edge rotation")
    response["samples"][0]["edge_omega_rad_s"] = edge
    return response, scales


def _response(case, cache, powers, scenario):
    from rotation_transport import solve_rotation

    response, scales = case_at_powers(case, cache, powers, scenario)
    solved = solve_rotation(response)
    row = solved["samples"][0]
    by_beam = {
        source["beamline_id"]: math.fsum(row["beam_sources"][source["id"]]["thermal_torque_Nm"])
        for source in solved["beam_components"]
    }
    return {
        "psi_n": np.asarray(solved["psi_n_centres"]),
        "psi_n_edges": solved["psi_n_edges"],
        "omega": np.asarray(row["omega_rad_s"]),
        "cumulative": np.r_[0.0, np.cumsum(row["shell_thermal_torque_Nm"])],
        "beamline_torque_Nm": by_beam,
        "edge_omega_rad_s": row["edge_omega_rad_s"],
        **scales,
    }


def _mix(a, b, weight):
    return (1.0 - weight) * a + weight * b


def load_reference(path):
    from rotation_case import read_case

    record = read_case(path)
    if isinstance(record, dict) and record.get("format") == "hi-fns-tgyro-comparison":
        record = record.get("scan_reference")
    _fields(record, ("format", "schema_version", "id", "scenario_id", "source", "kind", "total_power_MW",
                     "counter_fraction", "psi_n", "omega_rad_s", "beam_configuration_id"))
    if (record["format"] != "hi-fns-rotation-scan-reference" or type(record["schema_version"]) is not int
            or record["schema_version"] != 1
            or record["kind"] not in ("coupled_mmm", "prescribed_mmm", "full_orbit", "tgyro_tglf_neo", "other")):
        raise ValueError("Expected a v1 rotation scan reference and a recognized comparison kind.")
    for key in ("id", "scenario_id", "source", "beam_configuration_id"):
        _name(record[key], key)
    psi, omega = (_vector(record[key], key) for key in ("psi_n", "omega_rad_s"))
    if (len(psi) != len(omega) or np.any(np.diff(psi) <= 0) or psi[0] < 0 or psi[-1] > 1
            or _number(record["total_power_MW"], "Reference power") <= 0
            or not 0 <= _number(record["counter_fraction"], "Reference counter fraction") <= 1):
        raise ValueError("Reference profile coordinates or power are invalid.")
    return record


def _scenario(spec, base, total, co, counter, fractions, targets, references):
    from rotation_case import read_case, validate_case

    _fields(spec, ("id", "case", "cache"), ("diffusivity_scale", "pinch_scale", "edge_omega_rad_s"))
    label = _name(spec["id"], "Scenario ID")
    case_path = base / _name(spec["case"], "Case path")
    cache_path = base / _name(spec["cache"], "Cache path")
    case, cache = read_case(case_path), read_case(cache_path)
    validate_case(case)
    beams = {source["beamline_id"]: source["direction"] for source in case["beam_components"]}
    if beams != {co: "co", counter: "counter"}:
        raise ValueError(f"{label}: case must declare the selected co and counter beamlines and directions.")
    configuration = case["provenance"].get("beam_configuration_id")
    for reference in references:
        if reference["beam_configuration_id"] != configuration:
            raise ValueError(f"{reference['id']}: reference beam configuration differs from the scenario.")
    bounds = (fractions[0], fractions[-1])
    start, end = [_response(case, cache, _powers(total, f, co, counter), spec) for f in bounds]
    psi = start["psi_n"]
    endpoint_targets = {}
    limits = []
    for key, target in targets.items():
        low, high = [_value(psi, row["omega"], target) for row in (start, end)]
        if low is None or high is None:
            raise ValueError(f"{label}: target {key} is outside the native shell-centre domain.")
        endpoint_targets[key] = (low, high)
        limits.append(_constraint(low, high, target["minimum"], target["maximum"]))
    phases = _intersect(limits)

    points = []
    found_references = []
    for f in fractions:
        weight = (f - bounds[0]) / (bounds[1] - bounds[0])
        omega = _mix(start["omega"], end["omega"], weight)
        cumulative = _mix(start["cumulative"], end["cumulative"], weight)
        values = {key: _mix(*endpoints, weight) for key, endpoints in endpoint_targets.items()}
        points.append({
            "counter_fraction": f,
            "beam_power_MW": _powers(total, f, co, counter),
            "beamline_torque_Nm": {
                line: _mix(start["beamline_torque_Nm"][line], end["beamline_torque_Nm"][line], weight)
                for line in (co, counter)
            },
            "omega_rad_s": omega.tolist(),
            "domega_dpsi_n_rad_s": (np.diff(omega) / np.diff(psi)).tolist(),
            "cumulative_torque_Nm": cumulative.tolist(),
            "target_values": values,
            "targets_met": all(_passes(values[key], target) for key, target in targets.items()),
        })
        for reference in references:
            if reference["counter_fraction"] != f:
                continue
            radii = np.asarray(reference["psi_n"])
            external = np.asarray(reference["omega_rad_s"])
            external_values = {key: _value(radii, external, target) for key, target in targets.items()}
            known = {key: value for key, value in external_values.items() if value is not None}
            violated = any(not _passes(value, targets[key]) for key, value in known.items())
            status = False if violated else True if len(known) == len(targets) else None
            found_references.append(dict(
                reference, target_values=external_values, targets_met=status, native_target_values=values,
                native_targets_met=points[-1]["targets_met"],
                target_delta={key: None if value is None else value - values[key]
                              for key, value in external_values.items()},
            ))
    net_lo, net_hi = start["cumulative"][-1], end["cumulative"][-1]
    balance = None
    if net_lo != net_hi and min(net_lo, net_hi) <= 0 <= max(net_lo, net_hi):
        balance = float(_mix(*bounds, -net_lo / (net_hi - net_lo)))
    return {
        "id": label,
        "case_id": case["case_id"],
        "case_sha256": _digest(case),
        "cache_sha256": _digest(cache),
        "anchor_case_ids": [anchor["case_id"] for anchor in cache["anchors"].values()],
        "equilibrium_id": case["equilibrium"]["id"],
        "beam_configuration_id": configuration,
        "psi_n": psi.tolist(),
        "psi_n_edges": start["psi_n_edges"],
        "shear_psi_n": ((psi[:-1] + psi[1:]) / 2).tolist(),
        "diffusivity_scale": start["diffusivity_scale"],
        "pinch_scale": start["pinch_scale"],
        "edge_omega_rad_s": start["edge_omega_rad_s"],
        "balanced_counter_fraction": balance,
        "target_counter_fraction_range": None if phases is None else [_mix(*bounds, p) for p in phases],
        "points": points,
        "references": found_references,
    }


def run_scan(study, *, base_dir):
    """Solve two endpoint profiles per scenario and intersect their affine target windows."""
    _fields(study, ("format", "schema_version", "scan_id", "total_power_MW", "co_beamline_id",
                    "counter_beamline_id", "counter_fractions", "targets", "scenarios"), ("reference_files",))
    if (study["format"] != "hi-fns-rotation-scan" or type(study["schema_version"]) is not int
            or study["schema_version"] != 1):
        raise ValueError("Expected a hi-fns-rotation-scan v1 document.")
    label = _name(study["scan_id"], "Scan ID")
    total = _number(study["total_power_MW"], "Total power")
    co = _name(study["co_beamline_id"], "Co beamline")
    counter = _name(study["counter_beamline_id"], "Counter beamline")
    fractions = _vector(study["counter_fractions"], "Counter fractions").tolist()
    if (total <= 0 or co == counter or len(fractions) < 2 or not 0 <= fractions[0] < fractions[-1] <= 1
            or any(right <= left for left, right in zip(fractions, fractions[1:]))):
        raise ValueError("Use positive total power, distinct beamlines and strictly increasing fractions in [0, 1].")
    targets = _targets(study["targets"])
    scenarios = study["scenarios"]
    if not isinstance(scenarios, list) or not scenarios:
        raise ValueError("Supply at least one uncertainty scenario.")
    ids = [_name(item.get("id"), "Scenario ID") for item in scenarios if isinstance(item, dict)]
    if len(ids) != len(scenarios) or len(set(ids)) != len(ids):
        raise ValueError("Scenario IDs must be unique.")
    reference_files = study.get("reference_files", [])
    if not isinstance(reference_files, list):
        raise ValueError("reference_files must be an array of paths.")
    references = [load_reference(Path(base_dir) / _name(path, "Reference path")) for path in reference_files]
    reference_ids = set()
    for reference in references:
        f, key = reference["counter_fraction"], reference["id"]
        if (reference["scenario_id"] not in ids or not fractions[0] <= f <= fractions[-1]
                or not math.isclose(total, reference["total_power_MW"], rel_tol=1e-6) or key in reference_ids):
            raise ValueError(f"{key}: comparison has an unmatched scenario, power, fraction or duplicate ID.")
        reference_ids.add(key)
    fractions = sorted(set(fractions) | {reference["counter_fraction"] for reference in references})
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        results = [
            _scenario(spec, Path(base_dir), total, co, counter, fractions, targets,
                      [row for row in references if row["scenario_id"] == spec["id"]])
            for spec in scenarios
        ]
    feasible = _intersect([row["target_counter_fraction_range"] for row in results])
    envelope = [{
        "counter_fraction": f,
        "targets": {
            key: [min(row["points"][i]["target_values"][key] for row in results),
                  max(row["points"][i]["target_values"][key] for row in results)]
            for key in targets
        },
    } for i, f in enumerate(fractions)]
    envelope_at = {row["counter_fraction"]: row["targets"] for row in envelope}
    for result in results:
        for reference in result["references"]:
            limits = envelope_at[reference["counter_fraction"]]
            reference["targets_outside_native_envelope"] = [
                key for key, value in reference["target_values"].items()
                if value is not None and not limits[key][0] <= value <= limits[key][1]
            ]
    return {
        "format": "hi-fns-rotation-scan-result",
        "schema_version": 1,
        "scan_id": label,
        "scan_sha256": _digest(study),
        "total_power_MW": total,
        "co_beamline_id": co,
        "counter_beamline_id": counter,
        "targets": list(targets.values()),
        "robust_counter_fraction_range": feasible,
        "robust_counter_power_range_MW": None if feasible is None else [f * total for f in feasible],
        "target_envelopes": envelope,
        "scenarios": results,
    }


def scan_input_paths(study, base):
    """Resolve the case, cache and reference files named by a study."""
    if not isinstance(study, dict):
        return set()
    scenarios = study.get("scenarios")
    references = study.get("reference_files")
    source_paths = [path for spec in scenarios if isinstance(spec, dict)
                    for path in (spec.get("case"), spec.get("cache"))] if isinstance(scenarios, list) else []
    if isinstance(references, list):
        source_paths.extend(references)
    return {(base / path).resolve() for path in source_paths if isinstance(path, str)}


def main():
    from jsonschema.exceptions import ValidationError

    from rotation_case import read_case
    from rotation_scan_reference import read_cdf_reference
    from scientific_results_export import atomic_output

    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    scan = commands.add_parser("run", help="run a fixed-background power split scan")
    scan.add_argument("study", type=Path)
    reference = commands.add_parser("from-cdf", help="extract an independent settled TRANSP/MMM comparison")
    reference.add_argument("cdf", type=Path)
    reference.add_argument("mapping", type=Path)
    for command in (scan, reference):
        command.add_argument("output", type=Path)
    args = parser.parse_args()
    inputs = [value for key, value in vars(args).items() if key != "output" and isinstance(value, Path)]
    if args.output.resolve() in {path.resolve() for path in inputs}:
        parser.error("Use a separate output file.")
    try:
        if args.command == "run":
            study = read_case(args.study)
            if args.output.resolve() in scan_input_paths(study, args.study.parent):
                raise ValueError("Use a separate output file from the study's inputs.")
            result = run_scan(study, base_dir=args.study.parent)
        else:
            result = read_cdf_reference(args.cdf, read_case(args.mapping))
        payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
        with atomic_output(args.output) as target:
            target.write(payload.encode("utf-8"))
    except ValidationError as error:
        print(f"{error.json_path}: {error.message}", file=sys.stderr)
        return 2
    except (OSError, ValueError, ArithmeticError, ModuleNotFoundError, TypeError) as error:
        print(error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
