"""Prepare and assess matched TGYRO/TGLF + NEO rotation checks."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from jsonschema.exceptions import ValidationError

from rotation_case import read_case
from rotation_gacode import nodal_torque, normalized_flux, profiles, scalar, with_qmom
from rotation_mmm import load_mmm
from rotation_scan import (_digest, _fields, _name, _number, _passes, _value, _vector,
                           case_at_powers, run_scan, scan_input_paths)
from rotation_transport import solve_rotation
from scientific_results_export import atomic_output


def _check_format(document, format_):
    if (not isinstance(document, dict) or document.get("format") != format_
            or type(document.get("schema_version")) is not int or document["schema_version"] != 1):
        raise ValueError(f"Expected {format_} v1.")


def plan_checks(study, base_dir, scenario_id=None):
    """Select a few decision and stress-test points, preserving their R1 inputs."""
    scan = run_scan(study, base_dir=base_dir)
    scenario_id = scan["scenarios"][0]["id"] if scenario_id is None else scenario_id
    by_id = {row["id"]: row for row in scan["scenarios"]}
    if scenario_id not in by_id:
        raise ValueError(f"No scan scenario {scenario_id}.")
    row = by_id[scenario_id]
    spec = next(spec for spec in study["scenarios"] if spec["id"] == scenario_id)
    case = read_case(base_dir / spec["case"])
    cache = read_case(base_dir / spec["cache"])
    band = scan["robust_counter_fraction_range"]
    scenario_band = row["target_counter_fraction_range"]
    candidates = {}

    def add(fraction, reason):
        if fraction is not None:
            key = next((f for f in candidates if abs(f - fraction) <= 1e-12), fraction)
            candidates.setdefault(key, []).append(reason)

    bounds = band or scenario_band or [row["points"][0]["counter_fraction"], row["points"][-1]["counter_fraction"]]
    add(sum(bounds) / 2, "native_preferred_split" if band or scenario_band else "scan_midpoint")
    if band or scenario_band:
        add(bounds[0], "native_passing_range_lower")
        add(bounds[-1], "native_passing_range_upper")
    add(row["balanced_counter_fraction"], "zero_integrated_torque")
    strongest = max(row["points"], key=lambda point: max(map(abs, point["domega_dpsi_n_rad_s"]), default=0))
    if any(strongest["domega_dpsi_n_rad_s"]):
        add(strongest["counter_fraction"], "strongest_sampled_shear")
    disagreements = [ref for ref in row["references"] if ref["targets_met"] is not None
                     and (ref["targets_outside_native_envelope"] or ref["targets_met"] != ref["native_targets_met"])]
    if disagreements:
        discrepant = max(disagreements, key=lambda ref: (
            ref["targets_met"] != ref["native_targets_met"], len(ref["targets_outside_native_envelope"])
        ))
        add(discrepant["counter_fraction"], "external_profile_disagreement")

    co, counter = scan["co_beamline_id"], scan["counter_beamline_id"]
    total = scan["total_power_MW"]
    points = []
    for i, (fraction, reasons) in enumerate(candidates.items(), 1):
        key = f"p{i:02d}"
        powers = {co: total * (1 - fraction), counter: total * fraction}
        common, _ = case_at_powers(case, cache, powers, spec)
        points.append({
            "id": key,
            "counter_fraction": fraction,
            "reasons": reasons,
            "beam_power_MW": powers,
            "common_case_sha256": _digest(common),
            "common_case": common,
        })
    return {
        "format": "hi-fns-tgyro-check-plan",
        "schema_version": 1,
        "scan_id": scan["scan_id"],
        "scan_sha256": scan["scan_sha256"],
        "scenario_id": scenario_id,
        "native_common_counter_fraction_range": band,
        "native_scenario_counter_fraction_range": scenario_band,
        "total_power_MW": total,
        "targets": scan["targets"],
        "preferred_id": points[0]["id"],
        "points": points,
    }


def _point(plan, identifier):
    _check_format(plan, "hi-fns-tgyro-check-plan")
    point = next((row for row in plan["points"] if row["id"] == identifier), None)
    if point is None or _digest(point["common_case"]) != point["common_case_sha256"]:
        raise ValueError("Selected point or its common case digest is invalid.")
    return point


def _thermal_error(case, data, psi, ion_column):
    native = case["equilibrium"]["psi_n_edges"]
    centres = (np.array(native[:-1]) + native[1:]) / 2
    background = case["samples"][0]["background"]
    if data["ti"].shape[1] < ion_column:
        raise ValueError("GACODE ti does not contain the selected main-ion column.")
    return {
        key: float(np.max(np.abs(np.interp(centres, psi, values) / background[key] - 1)))
        for key, values in (
            ("electron_density_m3", scalar(data, "ne") * 1e19),
            ("electron_temperature_keV", scalar(data, "te")),
            ("ion_temperature_keV", data["ti"][:, ion_column - 1]),
            ("thermal_ion_mass_density_kg_m3", data["thermal_ion_mass_density_kg_m3"]),
        )
    }


def make_deck(plan, identifier, template, mapping):
    """Replace qmom with the common torque on an existing GACODE equilibrium."""
    point = _point(plan, identifier)
    case = point["common_case"]
    _check_format(mapping, "hi-fns-tgyro-deck-map")
    _fields(mapping, ("format", "schema_version", "equilibrium_id", "volume_m3", "volume_evidence",
                      "torque_sign_to_co_current", "omega_sign_to_co_current", "main_ion_column",
                      "relative_geometry_tolerance", "relative_background_tolerance", "edge_tolerance_rad_s"))
    if mapping["equilibrium_id"] != case["equilibrium"]["id"]:
        raise ValueError("GACODE template must use the common equilibrium.")
    _name(mapping["volume_evidence"], "EXPRO volume provenance")
    for key in ("torque_sign_to_co_current", "omega_sign_to_co_current"):
        if type(mapping[key]) is not int or mapping[key] not in (-1, 1):
            raise ValueError(f"{key} must be +1 or -1.")
    tolerances = {key: _number(mapping[key], key) for key in
                  ("relative_geometry_tolerance", "relative_background_tolerance", "edge_tolerance_rad_s")}
    if min(tolerances.values()) < 0:
        raise ValueError("Audit tolerances must be nonnegative.")
    ion_column = mapping["main_ion_column"]
    if type(ion_column) is not int or ion_column < 1:
        raise ValueError("Use a positive one-based main_ion_column.")
    data = profiles(template, ("polflux", "w0", "ne", "te", "ti", "ni"), species=True)
    psi = normalized_flux(data)
    volume = _vector(mapping["volume_m3"], "EXPRO cumulative volume")
    if len(volume) != len(psi) or volume[0] != 0 or np.any(np.diff(volume) <= 0):
        raise ValueError("EXPRO cumulative volume must start at zero and increase on the GACODE grid.")
    grid = case["equilibrium"]
    target_volume = np.r_[0, np.cumsum(grid["shell_volume_m3"])]
    volume_error = float(np.max(abs(np.interp(grid["psi_n_edges"], psi, volume) - target_volume)) / target_volume[-1])
    if volume_error > tolerances["relative_geometry_tolerance"]:
        raise ValueError(f"GACODE and HI-FNS cumulative volumes differ ({volume_error:.3g} of total).")
    thermal_errors = _thermal_error(case, data, psi, ion_column)
    if max(thermal_errors.values()) > tolerances["relative_background_tolerance"]:
        raise ValueError("GACODE template and common HI-FNS thermal profiles differ beyond tolerance.")
    edge = case["samples"][0]["edge_omega_rad_s"]
    deck_edge = mapping["omega_sign_to_co_current"] * scalar(data, "w0")[-1]
    if abs(deck_edge - edge) > tolerances["edge_tolerance_rad_s"]:
        raise ValueError("GACODE and HI-FNS must use the same outer rotation.")
    qmom, target_torque = nodal_torque(case, psi, volume, mapping["torque_sign_to_co_current"])
    if not np.isfinite(qmom).all():
        raise ValueError("Common torque could not be represented on this GACODE grid.")
    integrated = np.r_[0, np.cumsum((qmom[1:] + qmom[:-1]) * np.diff(volume) / 2)]
    if not np.allclose(integrated * mapping["torque_sign_to_co_current"], target_torque, rtol=2e-10,
                       atol=2e-10 * max(1.0, float(np.max(abs(target_torque))))):
        raise ValueError("Nodal qmom does not reproduce the common cumulative torque.")
    deck = with_qmom(template, qmom)
    return deck, {
        "format": "hi-fns-tgyro-deck-audit",
        "schema_version": 1,
        "plan_sha256": _digest(plan),
        "point_id": identifier,
        "deck_sha256": hashlib.sha256(deck.encode("utf-8")).hexdigest(),
        "mapping": mapping,
        "psi_n": psi.tolist(),
        "qmom_N_m2": qmom.tolist(),
        "cumulative_torque_Nm": target_torque.tolist(),
        "max_relative_volume_difference": volume_error,
        "max_relative_background_difference": thermal_errors,
    }


def _evaluation(psi, omega, targets):
    values = {row["id"]: _value(psi, omega, row) for row in targets}
    failed = any(values[row["id"]] is not None and not _passes(values[row["id"]], row) for row in targets)
    status = False if failed else None if None in values.values() else True
    return {"target_values": values, "targets_met": status}


def compare_point(plan, identifier, audit, output, evidence, *, mmm_cdf=None, mmm_map=None):
    point = _point(plan, identifier)
    case = point["common_case"]
    _check_format(audit, "hi-fns-tgyro-deck-audit")
    _check_format(evidence, "hi-fns-tgyro-run-evidence")
    _fields(evidence, ("format", "schema_version", "deck_sha256", "gacode_revision", "settings_provenance",
                       "turbulence_model", "neoclassical_model", "solved_psi_n_range", "final_residual",
                       "residual_tolerance"))
    if (audit["plan_sha256"] != _digest(plan) or audit["point_id"] != identifier
            or evidence["deck_sha256"] != audit["deck_sha256"]):
        raise ValueError("Run evidence and deck audit must match this plan point.")
    for name in ("gacode_revision", "settings_provenance"):
        _name(evidence[name], name)
    if evidence["turbulence_model"] != "TGLF" or evidence["neoclassical_model"] != "NEO":
        raise ValueError("Supply the TGYRO/TGLF + NEO run evidence.")
    bounds = _vector(evidence["solved_psi_n_range"], "Solved flux range")
    residual = _number(evidence["final_residual"], "Final residual")
    tolerance = _number(evidence["residual_tolerance"], "Residual tolerance")
    if bounds.shape != (2,) or not 0 <= bounds[0] < bounds[1] == 1 or not 0 <= residual <= tolerance:
        raise ValueError("Use a converged solve whose outer boundary matches the common case.")
    data = profiles(output, ("polflux", "qmom", "w0", "ne", "te", "ti", "ni"), species=True)
    psi = normalized_flux(data)
    qmom = scalar(data, "qmom")
    recorded = np.asarray(audit["qmom_N_m2"])
    if (psi.shape != recorded.shape or not np.allclose(psi, audit["psi_n"], rtol=1e-6, atol=1e-9)
            or not np.allclose(qmom, recorded, rtol=1e-6, atol=1e-8 * max(1.0, float(np.max(abs(recorded)))))):
        raise ValueError("TGYRO output changed the prepared flux grid or qmom source.")
    mapping = audit["mapping"]
    if max(_thermal_error(case, data, psi, mapping["main_ion_column"]).values()) > mapping["relative_background_tolerance"]:
        raise ValueError("TGYRO output changed the common thermal profiles beyond tolerance.")
    omega = mapping["omega_sign_to_co_current"] * scalar(data, "w0")
    if abs(omega[-1] - case["samples"][0]["edge_omega_rad_s"]) > mapping["edge_tolerance_rad_s"]:
        raise ValueError("TGYRO output changed the common outer rotation.")
    solved = psi >= bounds[0]
    psi, omega = psi[solved], omega[solved]
    if len(psi) < 2:
        raise ValueError("At least two TGYRO output points must be in the actual solved range.")
    targets = plan["targets"]
    native = solve_rotation(case)
    peers = {"native": _evaluation(np.asarray(native["psi_n_centres"]),
                                   native["samples"][0]["omega_rad_s"], targets)}
    if (mmm_cdf is None) != (mmm_map is None):
        raise ValueError("Supply both the held-background MMM CDF and its map.")
    mmm_audit = None
    if mmm_cdf is not None:
        mmm = load_mmm(case, mmm_cdf, mmm_map)
        peers["mmm"] = _evaluation(mmm["psi_n"], mmm["omega_rad_s"][0], targets)
        mmm_audit = mmm["audit"]
    peers["tgyro"] = _evaluation(psi, omega, targets)
    spread = {}
    for target in targets:
        key = target["id"]
        values = {name: row["target_values"][key] for name, row in peers.items()}
        finite = [value for value in values.values() if value is not None]
        spread[key] = {"values": values, "range": [min(finite), max(finite)] if finite else None}
    return {
        "format": "hi-fns-tgyro-comparison",
        "schema_version": 1,
        "plan_sha256": _digest(plan),
        "point_id": identifier,
        "counter_fraction": point["counter_fraction"],
        "models": peers,
        "targets": spread,
        "mmm_audit": mmm_audit,
        "tgyro_run": evidence,
        "scan_reference": {
            "format": "hi-fns-rotation-scan-reference",
            "schema_version": 1,
            "id": "TGYRO " + identifier,
            "scenario_id": plan["scenario_id"],
            "source": evidence["settings_provenance"] + " · GACODE " + evidence["gacode_revision"],
            "kind": "tgyro_tglf_neo",
            "beam_configuration_id": case["provenance"]["beam_configuration_id"],
            "total_power_MW": plan["total_power_MW"],
            "counter_fraction": point["counter_fraction"],
            "psi_n": psi.tolist(),
            "omega_rad_s": omega.tolist(),
        },
    }


def assess(plan, comparisons):
    """Identify whether the nominal split survives, among matched three-model runs."""
    _check_format(plan, "hi-fns-tgyro-check-plan")
    plan_id = _digest(plan)
    by_point = {}
    for report in comparisons:
        _check_format(report, "hi-fns-tgyro-comparison")
        key = report["point_id"]
        point = _point(plan, key)
        if (report["plan_sha256"] != plan_id or key in by_point
                or report["counter_fraction"] != point["counter_fraction"]):
            raise ValueError("Every comparison must match a different point in this plan.")
        by_point[key] = report
    checked = {}
    for key, report in by_point.items():
        statuses = [report["models"].get(model, {}).get("targets_met") for model in ("native", "mmm", "tgyro")]
        if all(status is not None for status in statuses):
            checked[key] = all(status is True for status in statuses)
    preferred = plan["preferred_id"]
    passing = sorted(
        ((report["counter_fraction"], key) for key, report in by_point.items() if checked.get(key)),
    )
    selected = None
    effect = None
    if preferred in checked:
        results = by_point[preferred]["models"]
        if not (results["native"]["targets_met"] and results["mmm"]["targets_met"]):
            effect = "preferred_already_rejected_by_baseline_models"
        else:
            effect = "confirms_preferred_split" if results["tgyro"]["targets_met"] else "rejects_preferred_split"
    if preferred not in checked:
        state = "await_preferred_three_model_comparison"
    elif checked[preferred]:
        state, selected = "preferred_split_confirmed", preferred
    elif passing:
        baseline = by_point[preferred]["counter_fraction"]
        state = "alternative_sampled_split"
        selected = min(passing, key=lambda row: abs(row[0] - baseline))[1]
    else:
        state = "no_passing_split_among_completed_comparisons"
    return {
        "format": "hi-fns-tgyro-assessment",
        "schema_version": 1,
        "plan_sha256": plan_id,
        "scan_id": plan["scan_id"],
        "scenario_id": plan["scenario_id"],
        "state": state,
        "preferred_id": preferred,
        "third_model_effect_at_preferred": effect,
        "selected_id": selected,
        "selected_counter_fraction": None if selected is None else by_point[selected]["counter_fraction"],
        "passing_tested_counter_fractions": [f for f, _ in passing],
        "completed_three_model_checks": checked,
        "incomplete_or_unrun_points": [row["id"] for row in plan["points"] if row["id"] not in checked],
        "native_common_counter_fraction_range": plan["native_common_counter_fraction_range"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    planner = commands.add_parser("plan")
    planner.add_argument("study", type=Path)
    planner.add_argument("--scenario")
    deck = commands.add_parser("deck")
    compare = commands.add_parser("compare")
    summary = commands.add_parser("assess")
    for command in (deck, compare, summary):
        command.add_argument("plan", type=Path)
    for command in (deck, compare):
        command.add_argument("point")
    deck.add_argument("template", type=Path)
    deck.add_argument("mapping", type=Path)
    compare.add_argument("audit", type=Path)
    compare.add_argument("gacode_output", type=Path)
    compare.add_argument("evidence", type=Path)
    compare.add_argument("--mmm-cdf", type=Path)
    compare.add_argument("--mmm-map", type=Path)
    summary.add_argument("comparisons", nargs="+", type=Path)
    for command in (planner, deck, compare, summary):
        command.add_argument("output", type=Path)
    args = parser.parse_args()
    inputs = [value for key, value in vars(args).items() if key != "output" and isinstance(value, Path)]
    inputs.extend(getattr(args, "comparisons", []))
    if args.output.resolve() in {path.resolve() for path in inputs}:
        parser.error("Use a separate output file.")
    try:
        audit = None
        if args.command == "plan":
            study = read_case(args.study)
            if args.output.resolve() in scan_input_paths(study, args.study.parent):
                raise ValueError("Use a separate output file from the study's inputs.")
            result = plan_checks(study, args.study.parent, args.scenario)
        else:
            plan = read_case(args.plan)
            if args.command == "deck":
                result, audit = make_deck(plan, args.point, args.template.read_text(), read_case(args.mapping))
            elif args.command == "compare":
                result = compare_point(plan, args.point, read_case(args.audit), args.gacode_output.read_text(),
                                       read_case(args.evidence), mmm_cdf=args.mmm_cdf,
                                       mmm_map=read_case(args.mmm_map) if args.mmm_map else None)
            else:
                result = assess(plan, [read_case(path) for path in args.comparisons])
        payload = result if audit is not None else json.dumps(result, indent=2, allow_nan=False) + "\n"
        with atomic_output(args.output) as target:
            target.write(payload.encode("utf-8"))
        if audit is not None:
            print(json.dumps(audit, indent=2, allow_nan=False))
    except ValidationError as error:
        print(f"{error.json_path}: {error.message}", file=sys.stderr)
        return 2
    except (OSError, ValueError, KeyError, TypeError, ArithmeticError, ModuleNotFoundError) as error:
        print(error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
