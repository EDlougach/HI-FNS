"""Compare full-orbit and NUBEAM thermal torque using common HI-FNS transport."""

import argparse
import copy
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from jsonschema.exceptions import ValidationError

from rotation_case import read_case, validate_case
from rotation_radial import overlap_weights, psi_edges
from rotation_transport import solve_rotation
from scientific_results_export import atomic_output


CHANNELS = ("collisional", "return_current", "thermalization")


def _fields(document, required, optional=()):
    if not isinstance(document, dict) or not set(required) <= document.keys() <= set(required) | set(optional):
        raise ValueError(f"Expected fields {', '.join(required)}. Optional fields: {', '.join(optional)}.")


def _number(value, name):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{name} must be finite.")
    return float(value)


def _reference_sample(reference):
    validate_case(reference)
    if len(reference["samples"]) != 1:
        raise ValueError("The full-orbit comparison requires a single steady reference sample.")
    return reference["samples"][0]


def orbit_request(reference):
    """Provide the external orbit modeller with case identifiers and profiles."""
    sample = _reference_sample(reference)
    digest = hashlib.sha256(
        json.dumps(reference, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    ).hexdigest()
    return {
        "format": "hi-fns-full-orbit-request",
        "schema_version": 1,
        "reference_sha256": digest,
        "case_id": reference["case_id"],
        "equilibrium_id": reference["equilibrium"]["id"],
        "beam_configuration_id": reference["provenance"].get("beam_configuration_id"),
        "time_s": sample["time_s"],
        "psi_n_edges": reference["equilibrium"]["psi_n_edges"],
        "background": sample["background"],
        "edge_omega_rad_s": sample["edge_omega_rad_s"],
        "beam_sources": [
            dict(beam, injected_power_MW=sample["beam_sources"][beam["id"]]["injected_power_MW"])
            for beam in reference["beam_components"]
        ],
    }


def _beam_audit(reference, sample, audit):
    if audit is None:
        return {}
    if (not isinstance(audit, dict) or audit.get("format") != "hi-fns-nubeam-import-report"
            or audit.get("schema_version") != 1
            or audit.get("equilibrium_id") != reference["equilibrium"]["id"]
            or audit.get("beam_configuration_id") != reference["provenance"].get("beam_configuration_id")
            or audit.get("target_psi_n_edges") != reference["equilibrium"]["psi_n_edges"]
            or audit.get("time_s") != [sample["time_s"]]):
        raise ValueError("NUBEAM audit does not match the reference case, grid and time.")
    output = {}
    shells = len(reference["equilibrium"]["psi_n_edges"]) - 1
    beams = audit.get("beams")
    if not isinstance(beams, dict):
        raise ValueError("NUBEAM audit is missing its beamline records.")
    for beam in reference["beam_components"]:
        key, line = beam["id"], beam["beamline_id"]
        record = beams.get(line)
        channels = record.get("remapped_channels_Nm") if isinstance(record, dict) else None
        if not isinstance(channels, dict) or set(channels) != {*CHANNELS, "total"}:
            raise ValueError(f"NUBEAM audit is missing channels for {line}.")
        values = {name: _vector(channel[0], shells) for name, channel in channels.items()
                  if isinstance(channel, list) and len(channel) == 1}
        if len(values) != len(channels) or not np.array_equal(
            values["total"], sample["beam_sources"][key]["thermal_torque_Nm"]
        ):
            raise ValueError(f"NUBEAM audit torque does not match reference source {key}.")
        output[key] = values
    return output


def _vector(values, size):
    if not isinstance(values, list) or len(values) != size:
        raise ValueError(f"Each torque channel must contain {size} shell-integrated values.")
    return np.array([_number(value, "Shell torque") for value in values])


def _statistics(replicates):
    rows = np.asarray(replicates)
    mean = rows.mean(axis=0)
    error = rows.std(axis=0, ddof=1) / math.sqrt(len(rows)) if len(rows) > 1 else None
    return {
        "mean": mean.tolist(),
        "standard_error": None if error is None else error.tolist(),
    }


def _cumulative(shell_torque):
    return np.r_[0.0, np.cumsum(shell_torque)]


def _substitute(reference, label, torque, provider):
    case = copy.deepcopy(reference)
    case["case_id"] += "." + label
    case["provenance"]["torque_source"] = f"{provider} full-orbit torque substitution ({label})."
    for key, shell_torque in torque.items():
        case["samples"][0]["beam_sources"][key]["thermal_torque_Nm"] = shell_torque.tolist()
    return case


def _replicate(rows, source, overlap, sign, separated):
    if not isinstance(rows, dict) or rows.keys() != source.keys():
        raise ValueError("Full-orbit beam source IDs must match the reference sample.")
    channels = {}
    losses = {}
    remap_error = {}
    for key, observed in rows.items():
        channel_names = CHANNELS if separated else CHANNELS[:2]
        _fields(observed, (*channel_names, "injected_power_MW", "prompt_loss_power_MW"))
        expected_power = source[key]["injected_power_MW"]
        actual_power = _number(observed["injected_power_MW"], "Injected power")
        if not math.isclose(actual_power, expected_power, rel_tol=1e-6, abs_tol=0.0):
            raise ValueError(f"Injected power differs from the reference for {key}.")
        loss = _number(observed["prompt_loss_power_MW"], "Prompt loss power")
        if not 0 <= loss <= actual_power:
            raise ValueError(f"Prompt loss power lies outside the injected power for {key}.")
        native = {name: sign * _vector(observed[name], overlap.shape[0]) for name in channel_names}
        channels[key] = {name: row @ overlap for name, row in native.items()}
        remap_error[key] = {
            name: math.fsum(channels[key][name]) - math.fsum(row) for name, row in native.items()
        }
        losses[key] = loss
    return channels, losses, remap_error


def _level_report(reference, level, provider, sign, separated, audited, reference_losses, reference_rotation):
    _fields(level, ("id", "max_orbit_step_s", "psi_n_edges", "replicates"))
    label = level["id"]
    step = _number(level["max_orbit_step_s"], "Max orbit step")
    if not isinstance(label, str) or not label or not all(
        char.isascii() and (char.isalnum() or char in "-_") for char in label
    ):
        raise ValueError("Orbit level ID must contain letters, numbers, underscores or hyphens.")
    if step <= 0 or not isinstance(level["replicates"], list) or not level["replicates"]:
        raise ValueError("An orbit level needs a positive timestep and at least one replicate.")
    native_edges = psi_edges(level["psi_n_edges"], "Orbit psi_n_edges")
    overlap = overlap_weights(native_edges, np.asarray(reference["equilibrium"]["psi_n_edges"]))
    sample = reference["samples"][0]
    sources = sample["beam_sources"]
    seeds = set()
    marker_counts, rotations, combined_rows = [], [], []
    channel_rows, torque_rows, loss_rows, errors = [], [], [], []
    for replicate in level["replicates"]:
        _fields(replicate, ("seed", "marker_count", "beam_sources"))
        seed, count = replicate["seed"], replicate["marker_count"]
        if type(seed) is not int or seed < 0 or seed in seeds or type(count) is not int or count < 1:
            raise ValueError("Each level needs unique nonnegative integer seeds and positive marker counts.")
        seeds.add(seed)
        marker_counts.append(count)
        channels, losses, remap_error = _replicate(replicate["beam_sources"], sources, overlap, sign, separated)
        torque = {key: sum(values.values()) for key, values in channels.items()}
        channel_rows.append(channels)
        loss_rows.append(losses)
        errors.append(remap_error)
        torque_rows.append(torque)
        combined_rows.append(sum(torque.values()))
        rotation = solve_rotation(_substitute(reference, label, torque, provider))
        rotations.append(rotation["samples"][0]["omega_rad_s"])

    mean_torque = {key: np.mean([row[key] for row in torque_rows], axis=0) for key in sources}
    beams = {}
    for key, source in sources.items():
        ref = np.asarray(source["thermal_torque_Nm"])
        rows = [row[key] for row in torque_rows]
        loss = _statistics([row[key] for row in loss_rows])
        expected_loss = reference_losses.get(key)
        beam = {
            "injected_power_MW": source["injected_power_MW"],
            "full_orbit_prompt_loss_power_MW": loss,
            "reference_prompt_loss_power_MW": expected_loss,
            "prompt_loss_power_delta_MW": None if expected_loss is None else loss["mean"] - expected_loss,
            "reference_cumulative_torque_Nm": _cumulative(ref).tolist(),
            "full_orbit_cumulative_torque_Nm": _statistics([_cumulative(row) for row in rows]),
            "shell_torque_delta_Nm": (mean_torque[key] - ref).tolist(),
            "full_orbit_total_torque_Nm": _statistics([math.fsum(row) for row in rows]),
            "reference_total_torque_Nm": math.fsum(ref),
            "channels_Nm": {},
        }
        for name in channel_rows[0][key]:
            stats = _statistics([row[key][name] for row in channel_rows])
            expected = audited.get(key, {}).get(name)
            if expected is not None and name == "collisional" and not separated:
                expected = expected + audited[key]["thermalization"]
            beam["channels_Nm"][name] = {
                "full_orbit_shell": stats,
                "reference_shell": None if expected is None else expected.tolist(),
                "shell_delta": None if expected is None else (stats["mean"] - expected).tolist(),
                "max_abs_remap_integral_error_Nm": max(abs(row[key][name]) for row in errors),
            }
        beams[key] = beam

    reference_total = sum(np.asarray(source["thermal_torque_Nm"]) for source in sources.values())
    combined_cumulative = _statistics([_cumulative(row) for row in combined_rows])
    rotation_stats = _statistics(rotations)
    report = {
        "id": label,
        "max_orbit_step_s": step,
        "native_psi_n_edges": native_edges.tolist(),
        "replicates": [{"seed": row["seed"], "marker_count": count}
                       for row, count in zip(level["replicates"], marker_counts)],
        "beams": beams,
        "reference_cumulative_torque_Nm": _cumulative(reference_total).tolist(),
        "full_orbit_cumulative_torque_Nm": combined_cumulative,
        "cumulative_torque_delta_Nm": (combined_cumulative["mean"] - _cumulative(reference_total)).tolist(),
        "reference_omega_rad_s": reference_rotation,
        "full_orbit_omega_rad_s": rotation_stats,
        "omega_delta_rad_s": (np.asarray(rotation_stats["mean"]) - reference_rotation).tolist(),
        "substituted_mean_case": _substitute(reference, label, mean_torque, provider),
    }
    return report


def compare_orbits(reference, export, *, nubeam_audit=None):
    """Return seed statistics and steady rotation with only the torque changed."""
    request = orbit_request(reference)
    _fields(export, ("format", "schema_version", "reference_sha256", "backend", "backend_version",
                     "orbit_mode", "sign_to_co_current", "thermalization_accounting", "setup",
                     "levels"), ("reference_prompt_loss_power_MW", "reference_prompt_loss_source"))
    if (export["format"] != "hi-fns-full-orbit-torque" or type(export["schema_version"]) is not int
            or export["schema_version"] != 1):
        raise ValueError("Expected a hi-fns-full-orbit-torque v1 export.")
    if export["reference_sha256"] != request["reference_sha256"]:
        raise ValueError("Full-orbit export is bound to a different reference case.")
    backend = export["backend"]
    if backend not in ("LOCUST", "ASCOT5") or export["orbit_mode"] != "full_orbit":
        raise ValueError("Supply a LOCUST or ASCOT5 full-orbit torque export.")
    if not isinstance(export["backend_version"], str) or not export["backend_version"].strip():
        raise ValueError("Full-orbit backend version is required.")
    setup = export["setup"]
    _fields(setup, ("equilibrium_input", "wall_model", "birth_source", "collision_model", "prompt_loss_definition"))
    if any(not isinstance(value, str) or not value.strip() for value in setup.values()):
        raise ValueError("Identify the external equilibrium, wall, births, collisions and prompt-loss definition.")
    sign = export["sign_to_co_current"]
    separated = export["thermalization_accounting"] == "separate"
    if (type(sign) is not int or sign not in (-1, 1)
            or export["thermalization_accounting"] not in ("separate", "included_in_collisional")):
        raise ValueError("Specify a signed torque convention and unambiguous thermalization accounting.")
    reference_sample = reference["samples"][0]
    sources = reference_sample["beam_sources"]
    audited = _beam_audit(reference, reference_sample, nubeam_audit)
    reference_losses = export.get("reference_prompt_loss_power_MW", {})
    loss_source = export.get("reference_prompt_loss_source")
    if not isinstance(reference_losses, dict) or not reference_losses.keys() <= sources.keys():
        raise ValueError("Reference loss power must use reference beam source IDs.")
    if reference_losses and (not isinstance(loss_source, str) or not loss_source.strip()):
        raise ValueError("Identify the reference prompt-loss source and use the same loss definition.")
    for key, value in reference_losses.items():
        if not 0 <= _number(value, "Reference prompt loss power") <= sources[key]["injected_power_MW"]:
            raise ValueError(f"Reference prompt loss power lies outside the injected power for {key}.")
    if not isinstance(export["levels"], list) or not export["levels"]:
        raise ValueError("Supply at least one orbit solver level.")
    reference_rotation = solve_rotation(reference)["samples"][0]["omega_rad_s"]
    with np.errstate(over="raise", invalid="raise"):
        levels = [
            _level_report(reference, level, backend, sign, separated, audited, reference_losses, reference_rotation)
            for level in export["levels"]
        ]
    if len({level["id"] for level in levels}) != len(levels):
        raise ValueError("Orbit level IDs must be unique.")
    baseline = levels[0]
    refinement = [{
        "baseline_id": baseline["id"],
        "level_id": level["id"],
        "max_abs_cumulative_torque_change_Nm": float(np.max(np.abs(
            np.asarray(level["full_orbit_cumulative_torque_Nm"]["mean"])
            - baseline["full_orbit_cumulative_torque_Nm"]["mean"]
        ))),
        "beams": {
            key: {
                "max_abs_cumulative_torque_change_Nm": float(np.max(np.abs(
                    np.asarray(beam["full_orbit_cumulative_torque_Nm"]["mean"])
                    - baseline["beams"][key]["full_orbit_cumulative_torque_Nm"]["mean"]
                ))),
                "prompt_loss_power_change_MW": (
                    beam["full_orbit_prompt_loss_power_MW"]["mean"]
                    - baseline["beams"][key]["full_orbit_prompt_loss_power_MW"]["mean"]
                ),
            }
            for key, beam in level["beams"].items()
        },
        "max_abs_omega_change_rad_s": float(np.max(np.abs(
            np.asarray(level["full_orbit_omega_rad_s"]["mean"]) - baseline["full_orbit_omega_rad_s"]["mean"]
        ))),
    } for level in levels[1:]]
    return {
        "format": "hi-fns-full-orbit-comparison",
        "schema_version": 1,
        "reference": request,
        "backend": backend,
        "backend_version": export["backend_version"],
        "setup": setup,
        "sign_to_co_current": sign,
        "thermalization_accounting": export["thermalization_accounting"],
        "reference_prompt_loss_source": loss_source,
        "reference_uncertainty": "The provided reference torque is held fixed.",
        "levels": levels,
        "refinement_from_first_level": refinement,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    request = commands.add_parser("prepare", help="write the full-orbit run handoff")
    compare = commands.add_parser("compare", help="compare a full-orbit torque export against the reference")
    for command in (request, compare):
        command.add_argument("reference", type=Path)
    compare.add_argument("orbit_export", type=Path)
    compare.add_argument("--nubeam-audit", type=Path)
    for command in (request, compare):
        command.add_argument("output", type=Path)
    args = parser.parse_args()
    inputs = (args.reference, getattr(args, "orbit_export", None), getattr(args, "nubeam_audit", None))
    if args.output.resolve() in {path.resolve() for path in inputs if path is not None}:
        parser.error("Use a separate output file.")
    try:
        reference = read_case(args.reference)
        if args.command == "prepare":
            result = orbit_request(reference)
        else:
            audit = read_case(args.nubeam_audit) if args.nubeam_audit is not None else None
            result = compare_orbits(reference, read_case(args.orbit_export), nubeam_audit=audit)
        payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
        with atomic_output(args.output) as target:
            target.write(payload.encode("utf-8"))
    except ValidationError as error:
        print(f"{error.json_path}: {error.message}", file=sys.stderr)
        return 2
    except (OSError, ValueError, ArithmeticError) as error:
        print(error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
