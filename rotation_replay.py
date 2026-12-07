"""Fit the native rotation closure and score held-out HI-FNS/TRANSP-MMM replays."""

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
from rotation_mmm import load_mmm
from rotation_transport import solve_rotation
from scientific_results_export import atomic_output


def _digest(document):
    encoded = json.dumps(document, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(encoded.encode()).hexdigest()


def _finite(value, name):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{name} must be finite.")
    return float(value)


def _identity(observations):
    machine = observations["machine"].strip().casefold()
    shot = observations["shot_id"].strip().removeprefix("#")
    if shot.isascii() and shot.isdecimal():
        shot = shot.lstrip("0") or "0"
    return [machine, shot]


def _diagnostic_points(points, coordinate):
    if not isinstance(points, list) or not points:
        raise ValueError("A diagnostic series needs at least one point.")
    previous = -math.inf
    for point in points:
        if (not isinstance(point, dict) or not {coordinate, "omega_rad_s"} <= point.keys()
                or point.keys() - {coordinate, "omega_rad_s", "sigma_rad_s"}):
            raise ValueError(f"Expected {coordinate}, omega_rad_s and optional sigma_rad_s.")
        value = _finite(point[coordinate], coordinate)
        if value <= previous:
            raise ValueError(f"Diagnostic {coordinate} must be strictly increasing.")
        if coordinate == "psi_n" and not 0 <= value <= 1:
            raise ValueError("Diagnostic psi_n must be between axis and LCFS.")
        _finite(point["omega_rad_s"], "omega_rad_s")
        if "sigma_rad_s" in point and _finite(point["sigma_rad_s"], "sigma_rad_s") <= 0:
            raise ValueError("Diagnostic uncertainty must be positive.")
        previous = value


def validate_observations(document, case):
    required = {"format", "schema_version", "case_id", "machine", "shot_id", "role", "source", "profiles"}
    if (not isinstance(document, dict) or not required <= document.keys() <= required | {"spinup_traces"}
            or document["format"] != "hi-fns-rotation-observations"
            or type(document["schema_version"]) is not int or document["schema_version"] != 1):
        raise ValueError("Expected the hi-fns-rotation-observations v1 fields.")
    if document["case_id"] != case["case_id"]:
        raise ValueError("Observations must identify the replay case.")
    for name in ("machine", "shot_id", "source"):
        if not isinstance(document[name], str) or not document[name].strip():
            raise ValueError(f"Observations require a nonempty {name}.")
    if document["role"] not in ("calibration", "held_out", "torque_cancellation"):
        raise ValueError("Observation role must be calibration, held_out or torque_cancellation.")
    profiles = document["profiles"]
    if not isinstance(profiles, list) or not profiles:
        raise ValueError("Supply at least one diagnostic rotation profile.")
    previous = -math.inf
    for profile in profiles:
        if not isinstance(profile, dict) or set(profile) != {"time_s", "points"}:
            raise ValueError("Each diagnostic profile requires time_s and points.")
        time = _finite(profile["time_s"], "profile time")
        if time <= previous:
            raise ValueError("Diagnostic profile times must be strictly increasing.")
        _diagnostic_points(profile["points"], "psi_n")
        previous = time
    traces = document.get("spinup_traces", [])
    if not isinstance(traces, list):
        raise ValueError("spinup_traces must be a list.")
    labels = set()
    for trace in traces:
        if not isinstance(trace, dict) or set(trace) != {"id", "psi_n", "points"}:
            raise ValueError("Each spin-up trace requires id, psi_n and points.")
        label = trace["id"]
        if not isinstance(label, str) or not label.strip() or label in labels:
            raise ValueError("Spin-up trace IDs must be unique nonempty strings.")
        labels.add(label)
        if not 0 <= _finite(trace["psi_n"], "trace psi_n") <= 1:
            raise ValueError("Spin-up trace psi_n must be between axis and LCFS.")
        _diagnostic_points(trace["points"], "time_s")
        if len(trace["points"]) < 2:
            raise ValueError("A spin-up trace needs at least two measurements.")


def _native_grid(result):
    return {
        "time_s": np.asarray([sample["time_s"] for sample in result["samples"]]),
        "psi_n": np.asarray(result["psi_n_centres"]),
        "omega_rad_s": np.asarray([sample["omega_rad_s"] for sample in result["samples"]]),
    }


def _sample(grid, time, radius):
    times, points = grid["time_s"], grid["psi_n"]
    time_tol = 8 * np.finfo(float).eps * max(1.0, abs(time))
    if time < times[0] - time_tol or time > times[-1] + time_tol or not points[0] <= radius <= points[-1]:
        return None
    values = grid["omega_rad_s"]
    right = int(np.searchsorted(times, time, side="left"))
    if right == 0:
        row = values[0]
    elif right == len(times):
        row = values[-1]
    else:
        fraction = (time - times[right - 1]) / (times[right] - times[right - 1])
        row = (1 - fraction) * values[right - 1] + fraction * values[right]
    return float(np.interp(radius, points, row))


def _with_scales(case, scales):
    candidate = copy.deepcopy(case)
    for name, scale in zip(("face_diffusivity_m2_s", "face_pinch_m_s"), scales):
        candidate["transport"][name] = [scale * value for value in case["transport"][name]]
    return candidate


def _profile_points(observations, grids, *, skip_initial):
    common = []
    skipped = {"initialization_time": 0, "outside_common_coverage": 0}
    start = max(grid["time_s"][0] for grid in grids)
    for profile in observations["profiles"]:
        time = profile["time_s"]
        group = []
        for point in profile["points"]:
            if skip_initial and time == start:
                skipped["initialization_time"] += 1
                group.append(None)
                continue
            predicted = [_sample(grid, time, point["psi_n"]) for grid in grids]
            if any(value is None for value in predicted):
                skipped["outside_common_coverage"] += 1
                group.append(None)
                continue
            group.append(dict(point, predicted=predicted))
        common.append((time, group))
    return common, skipped


def fit_native(case, observations, *, max_step_s=None):
    """Fit two positive scale factors on prescribed diffusivity and pinch shapes."""
    from scipy.optimize import least_squares

    validate_case(case)
    validate_observations(observations, case)
    if observations["role"] != "calibration" or len(case["samples"]) < 2:
        raise ValueError("Fit on a separately designated transient calibration shot.")
    grid = _native_grid(solve_rotation(case, max_step_s=max_step_s))
    profiles, _ = _profile_points(observations, [grid], skip_initial=True)
    picked = [(time, point) for time, points in profiles for point in points if point is not None]
    if len(picked) < 3 or len({time for time, _ in picked}) < 2:
        raise ValueError("Calibration requires at least three covered rotation points at two post-initial times.")
    measured = np.array([point["omega_rad_s"] for _, point in picked])
    weights = np.ones(len(picked))
    has_uncertainties = all("sigma_rad_s" in point for _, point in picked)
    if has_uncertainties:
        weights = 1.0 / np.array([point["sigma_rad_s"] for _, point in picked])

    def residual(log_scales):
        prediction = _native_grid(solve_rotation(_with_scales(case, np.exp(log_scales)), max_step_s=max_step_s))
        values = [_sample(prediction, time, point["psi_n"]) for time, point in picked]
        return (values - measured) * weights

    fit = least_squares(residual, np.zeros(2), bounds=(np.log(0.01), np.log(100.0)))
    if not fit.success:
        raise ValueError(f"Native rotation fit did not converge: {fit.message}")
    singular_values = np.linalg.svd(fit.jac, compute_uv=False)
    if singular_values[0] == 0 or singular_values[-1] <= 1e-6 * singular_values[0]:
        raise ValueError("Calibration data do not separately constrain diffusion and pinch scales.")
    return {
        "format": "hi-fns-rotation-calibration",
        "schema_version": 1,
        "fit_shot": _identity(observations),
        "fit_case_sha256": _digest(case),
        "observations_sha256": _digest(observations),
        "basis_transport": case["transport"],
        "basis_psi_n_edges": case["equilibrium"]["psi_n_edges"],
        "diffusivity_scale": float(np.exp(fit.x[0])),
        "pinch_scale": float(np.exp(fit.x[1])),
        "fit_points": len(picked),
        "uses_diagnostic_uncertainty": has_uncertainties,
        "fit_reached_bound": bool(np.any(fit.active_mask)),
        "jacobian_singular_values": singular_values.tolist(),
        "max_step_s": max_step_s,
    }


def _apply_calibration(case, observations, calibration):
    if (not isinstance(calibration, dict) or calibration.get("format") != "hi-fns-rotation-calibration"
            or calibration.get("schema_version") != 1):
        raise ValueError("Held-out comparison requires a frozen v1 calibration.")
    shot = calibration.get("fit_shot")
    if (not isinstance(shot, list) or len(shot) != 2 or not all(isinstance(value, str) and value for value in shot)):
        raise ValueError("Calibration must identify the machine and shot used to fit the scales.")
    if _identity({"machine": shot[0], "shot_id": shot[1]}) == _identity(observations):
        raise ValueError("A shot used for calibration cannot be scored as held out.")
    basis = calibration.get("basis_transport")
    if not isinstance(basis, dict):
        raise ValueError("Calibration must contain the frozen transport basis.")
    old_edges = np.asarray(calibration.get("basis_psi_n_edges"), dtype=float)
    new_edges = case["equilibrium"]["psi_n_edges"]
    if (old_edges.ndim != 1 or len(old_edges) < 2 or old_edges[0] != 0 or old_edges[-1] != 1
            or not np.all(np.diff(old_edges) > 0)):
        raise ValueError("Frozen basis must have strictly ordered axis-to-LCFS edges.")
    for name in ("face_diffusivity_m2_s", "face_pinch_m_s"):
        values = np.asarray(basis.get(name), dtype=float)
        if values.shape != old_edges.shape or not np.isfinite(values).all():
            raise ValueError("Frozen transport basis is inconsistent with its grid.")
        if not np.allclose(np.interp(new_edges, old_edges, values), case["transport"][name], rtol=1e-10, atol=1e-12):
            raise ValueError("Held-out case changes the frozen transport basis.")
    scales = [_finite(calibration.get(name), name) for name in ("diffusivity_scale", "pinch_scale")]
    if min(scales) <= 0:
        raise ValueError("Frozen transport scales must be positive.")
    return _with_scales(case, scales)


def _metrics(residuals, standardized=()):
    if not residuals:
        return {"count": 0, "bias": None, "rmse": None, "standardized_rmse": None, "sigma_count": 0}
    errors = np.asarray(residuals)
    return {
        "count": len(errors),
        "bias": float(np.mean(errors)),
        "rmse": float(np.sqrt(np.mean(errors**2))),
        "standardized_rmse": float(np.sqrt(np.mean(np.asarray(standardized)**2))) if standardized else None,
        "sigma_count": len(standardized),
    }


def _model_metrics(profile_rows, model_index):
    profiles, standardized, shear = [], [], []
    for _, points in profile_rows:
        for point in points:
            if point is not None:
                error = point["predicted"][model_index] - point["omega_rad_s"]
                profiles.append(error)
                if "sigma_rad_s" in point:
                    standardized.append(error / point["sigma_rad_s"])
        for left, right in zip(points, points[1:]):
            if left is not None and right is not None:
                obs_delta = right["omega_rad_s"] - left["omega_rad_s"]
                model_delta = right["predicted"][model_index] - left["predicted"][model_index]
                shear.append((model_delta - obs_delta) / (right["psi_n"] - left["psi_n"]))
    return {"omega_rad_s": _metrics(profiles, standardized), "domega_dpsi_n_rad_s": _metrics(shear)}


def _crossing(times, values, threshold, direction):
    if direction * (values[0] - threshold) >= 0:
        return times[0]
    for i, (left, right) in enumerate(zip(values, values[1:])):
        if direction * (right - threshold) >= 0:
            fraction = (threshold - left) / (right - left)
            return times[i] + fraction * (times[i + 1] - times[i])
    return None


def _spinup(traces, grids):
    reports = []
    for trace in traces:
        points = trace["points"]
        times = [point["time_s"] for point in points]
        observed = [point["omega_rad_s"] for point in points]
        models = [[_sample(grid, time, trace["psi_n"]) for time in times] for grid in grids]
        report = {"id": trace["id"], "psi_n": trace["psi_n"], "start_time_s": times[0]}
        if observed[-1] == observed[0] or any(value is None for model in models for value in model):
            reports.append(dict(report, status="flat_or_outside_common_coverage"))
            continue
        threshold = (observed[0] + observed[-1]) / 2
        direction = math.copysign(1, observed[-1] - observed[0])
        crossings = [_crossing(times, values, threshold, direction) for values in [observed, *models]]
        observed_time = crossings[0]
        reports.append(dict(
            report, status="scored", threshold_rad_s=threshold,
            observed_t50_elapsed_s=observed_time - times[0],
            native_t50_error_s=None if crossings[1] is None else crossings[1] - observed_time,
            mmm_t50_error_s=None if crossings[2] is None else crossings[2] - observed_time,
        ))
    return reports


def score_replay(case, observations, calibration, cdf, manifest, *, max_step_s=None):
    validate_case(case)
    validate_observations(observations, case)
    if observations["role"] not in ("held_out", "torque_cancellation"):
        raise ValueError("Score a held-out or separate torque-cancellation case.")
    native_case = _apply_calibration(case, observations, calibration)
    native = _native_grid(solve_rotation(native_case, max_step_s=max_step_s))
    mmm = load_mmm(case, cdf, manifest)
    grids = [native, mmm]
    profiles, skipped = _profile_points(observations, grids, skip_initial=len(case["samples"]) > 1)
    scores = {model: _model_metrics(profiles, i) for i, model in enumerate(("native", "mmm"))}
    if not scores["native"]["omega_rad_s"]["count"]:
        raise ValueError("No diagnostic rotation points are in both models' scored windows and radial domains.")
    return {
        "format": "hi-fns-rotation-replay-score",
        "schema_version": 1,
        "case_id": case["case_id"],
        "shot": _identity(observations),
        "role": observations["role"],
        "observation_source": observations["source"],
        "case_sha256": _digest(case),
        "observations_sha256": _digest(observations),
        "calibration_sha256": _digest(calibration),
        "common_input_audit": mmm["audit"],
        "skipped_points": skipped,
        "metrics": scores,
        "profile_rows": [{"time_s": time, "points": points} for time, points in profiles],
        "prediction_order": ["native", "mmm"],
        "spinup": _spinup(observations.get("spinup_traces", []), grids),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    fit = commands.add_parser("fit", help="freeze the native closure on a calibration shot")
    score = commands.add_parser("score", help="score both models against held-out diagnostics")
    for command in (fit, score):
        command.add_argument("case", type=Path)
        command.add_argument("observations", type=Path)
    score.add_argument("calibration", type=Path)
    score.add_argument("mmm_cdf", type=Path)
    score.add_argument("mmm_map", type=Path)
    for command in (fit, score):
        command.add_argument("output", type=Path)
        command.add_argument("--max-step-s", type=float)
    args = parser.parse_args()
    inputs = (value for name, value in vars(args).items() if name != "output" and isinstance(value, Path))
    if args.output.resolve() in {path.resolve() for path in inputs}:
        parser.error("Use a separate output file.")
    try:
        case, observations = read_case(args.case), read_case(args.observations)
        if args.command == "fit":
            result = fit_native(case, observations, max_step_s=args.max_step_s)
        else:
            result = score_replay(case, observations, read_case(args.calibration), args.mmm_cdf,
                                  read_case(args.mmm_map), max_step_s=args.max_step_s)
        payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
        with atomic_output(args.output) as target:
            target.write(payload.encode())
    except ValidationError as error:
        print(f"{error.json_path}: {error.message}", file=sys.stderr)
        return 2
    except (OSError, ValueError, ArithmeticError, ModuleNotFoundError, KeyError) as error:
        print(error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
