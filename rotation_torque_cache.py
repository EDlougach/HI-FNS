"""Fixed-background superposition of steady beamline torque profiles."""

import copy
import math

import numpy as np

from rotation_case import validate_case


def _steady_sample(case):
    validate_case(case)
    if len(case["samples"]) != 1:
        raise ValueError("A torque cache requires a single steady-state sample per case.")
    if not case["provenance"].get("beam_configuration_id"):
        raise ValueError("A torque cache requires a beam_configuration_id in case provenance.")
    if any(source.get("source_scope") != "beamline_total" for source in case["beam_components"]):
        raise ValueError("Torque caching expects one imported total per beamline.")
    return case["samples"][0]


def _signature(case, sample):
    layout = {beam["id"]: beam for beam in case["beam_components"]}
    return (
        case["equilibrium"], sample["background"], sample["edge_omega_rad_s"],
        case["provenance"]["beam_configuration_id"], layout,
    )


def make_cache(cases):
    """Build unit-power kernels from one independent steady anchor per line."""
    if not cases:
        raise ValueError("Supply at least one single-beam anchor.")
    base = copy.deepcopy(cases[0])
    unit_sample = _steady_sample(base)
    signature = _signature(base, unit_sample)
    anchors = {}
    for case in cases:
        sample = _steady_sample(case)
        if _signature(case, sample) != signature:
            raise ValueError(f"{case['case_id']}: anchor differs from the cache background or beam configuration.")
        sources = sample["beam_sources"]
        active = [key for key, source in sources.items() if source["injected_power_MW"] > 0]
        if len(active) != 1:
            raise ValueError(f"{case['case_id']}: expected exactly one powered beamline.")
        key = active[0]
        if key in anchors:
            raise ValueError(f"Duplicate single-beam anchor for {key}.")
        if any(any(source["thermal_torque_Nm"]) for name, source in sources.items() if name != key):
            raise ValueError(f"{case['case_id']}: an unpowered beamline still transfers torque.")
        power = sources[key]["injected_power_MW"]
        unit_sample["beam_sources"][key] = {
            "injected_power_MW": 1.0,
            "thermal_torque_Nm": [value / power for value in sources[key]["thermal_torque_Nm"]],
        }
        anchors[key] = dict(case_id=case["case_id"], injected_power_MW=power,
                            torque_source=case["provenance"]["torque_source"])
    if anchors.keys() != unit_sample["beam_sources"].keys():
        raise ValueError("Supply one single-beam anchor for every declared beamline.")
    base["provenance"]["torque_source"] = (
        "Fixed-background per-MW torque kernels from individual reference runs. See cache anchors."
    )
    validate_case(base)
    return {
        "format": "hi-fns-fixed-background-torque-cache",
        "schema_version": 1,
        "unit_case": base,
        "anchors": anchors,
    }


def scale_case(cache, target, *, power_overrides=None):
    """Construct a rotation case with cached torque at the target powers."""
    if (not isinstance(cache, dict) or set(cache) != {"format", "schema_version", "unit_case", "anchors"}
            or cache["format"] != "hi-fns-fixed-background-torque-cache"
            or type(cache["schema_version"]) is not int or cache["schema_version"] != 1):
        raise ValueError("Expected a hi-fns-fixed-background-torque-cache v1.")
    unit_case = cache["unit_case"]
    unit_sample = _steady_sample(unit_case)
    target_sample = _steady_sample(target)
    if _signature(unit_case, unit_sample) != _signature(target, target_sample):
        raise ValueError("Target differs from the cached background or beam configuration.")
    kernels = unit_sample["beam_sources"]
    if (not isinstance(cache["anchors"], dict) or cache["anchors"].keys() != kernels.keys()
            or any(source["injected_power_MW"] != 1.0 for source in kernels.values())):
        raise ValueError("Torque cache must have one unit-power kernel and anchor per beamline.")
    overrides = {} if power_overrides is None else power_overrides
    line_ids = {row["beamline_id"] for row in target["beam_components"]}
    if not overrides.keys() <= line_ids:
        raise ValueError("A power override names a beamline absent from the target.")
    result = copy.deepcopy(target)
    sources = result["samples"][0]["beam_sources"]
    for row in result["beam_components"]:
        key, line = row["id"], row["beamline_id"]
        power = overrides.get(line, sources[key]["injected_power_MW"])
        if type(power) not in (int, float) or not math.isfinite(power) or power < 0:
            raise ValueError(f"{line}: power override must be finite and nonnegative.")
        sources[key] = dict(injected_power_MW=power,
                            thermal_torque_Nm=[power * value for value in kernels[key]["thermal_torque_Nm"]])
    anchor_ids = []
    for key in kernels:
        anchor = cache["anchors"][key]
        if not isinstance(anchor, dict) or not isinstance(anchor.get("case_id"), str):
            raise ValueError(f"{key}: cache anchor must identify its source case.")
        anchor_ids.append(anchor["case_id"])
    result["case_id"] += ".scaled"
    result["provenance"]["torque_source"] = "Scaled steady torque kernels from " + ", ".join(anchor_ids) + "."
    validate_case(result)
    return result


def compare_superposition(cache, simultaneous):
    """Quantify superposition error with both beamlines operating."""
    predicted = scale_case(cache, simultaneous)
    observed = simultaneous["samples"][0]["beam_sources"]
    if sum(source["injected_power_MW"] > 0 for source in observed.values()) < 2:
        raise ValueError("The simultaneous comparison requires at least two powered beamlines.")
    predicted_sources = predicted["samples"][0]["beam_sources"]
    compared = {}
    observed_rows, predicted_rows = [], []
    for beam in simultaneous["beam_components"]:
        key = beam["id"]
        ref = np.asarray(observed[key]["thermal_torque_Nm"], dtype=float)
        calc = np.asarray(predicted_sources[key]["thermal_torque_Nm"], dtype=float)
        observed_rows.append(ref)
        predicted_rows.append(calc)
        difference = calc - ref
        compared[beam["beamline_id"]] = {
            "injected_power_MW": observed[key]["injected_power_MW"],
            "observed_integral_Nm": math.fsum(ref),
            "scaled_integral_Nm": math.fsum(calc),
            "shell_l1_error_Nm": math.fsum(abs(difference)),
        }
    ref = np.sum(observed_rows, axis=0)
    calc = np.sum(predicted_rows, axis=0)
    difference = calc - ref
    scale = math.fsum(abs(value) for row in observed_rows for value in row)
    absolute_error = math.fsum(abs(difference))
    return {
        "format": "hi-fns-torque-superposition-report",
        "schema_version": 1,
        "simultaneous_case_id": simultaneous["case_id"],
        "anchor_case_ids": [anchor["case_id"] for anchor in cache["anchors"].values()],
        "psi_n_edges": simultaneous["equilibrium"]["psi_n_edges"],
        "beams": compared,
        "observed_cumulative_torque_Nm": np.r_[0, np.cumsum(ref)].tolist(),
        "scaled_cumulative_torque_Nm": np.r_[0, np.cumsum(calc)].tolist(),
        "signed_net_error_Nm": math.fsum(difference),
        "shell_l1_error_Nm": absolute_error,
        "reference_per_beam_shell_l1_Nm": scale,
        "relative_shell_l1_error": absolute_error / scale if scale else None,
    }
