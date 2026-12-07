"""Load TRANSP/MMM predictions and check the common inputs of a rotation replay."""

import math

import numpy as np

from rotation_case import validate_case
from rotation_nubeam import import_nubeam
from rotation_radial import overlap_weights, psi_edges
from rotation_transp_cdf import interpolate_time, read_time, read_variable, time_weights


_BACKGROUND = {
    "NE": ("electron_density_m3", {"n/cm3": 1e6, "1/cm3": 1e6, "n/m3": 1.0, "1/m3": 1.0}),
    "TE": ("electron_temperature_keV", {"ev": 1e-3, "kev": 1.0}),
    "TI": ("ion_temperature_keV", {"ev": 1e-3, "kev": 1.0}),
}
_OMEGA_UNITS = {"rad/sec": 1.0, "rad/s": 1.0}


def _line_sources(case, sample):
    lines = {}
    for component in case["beam_components"]:
        line = component["beamline_id"]
        source = sample["beam_sources"][component["id"]]
        lines.setdefault(line, []).append(source)
    return {
        line: (
            math.fsum(source["injected_power_MW"] for source in sources),
            np.array([math.fsum(shell) for shell in zip(*(s["thermal_torque_Nm"] for s in sources))]),
        )
        for line, sources in lines.items()
    }


def _centres(values, edges):
    centres = np.asarray(values, dtype=float)
    if (centres.shape != edges[:-1].shape or not np.isfinite(centres).all()
            or np.any(centres <= edges[:-1]) or np.any(centres >= edges[1:])):
        raise ValueError("MMM psi_n_centres must position one native OMEGA point inside each mapped shell.")
    return centres


def _check_manifest(manifest, case):
    fields = {
        "format", "schema_version", "transport_model", "predictive_rotation_evidence",
        "lcfs_rotation_evidence", "nubeam_map", "psi_n_centres", "edge_omega_rad_s", "omega_sign_to_co_current",
        "background_relative_tolerance", "initial_omega_tolerance_rad_s",
    }
    if (not isinstance(manifest, dict) or set(manifest) != fields
            or manifest["format"] != "hi-fns-mmm-replay-map" or type(manifest["schema_version"]) is not int
            or manifest["schema_version"] != 1 or manifest["transport_model"] != "MMM"):
        raise ValueError("Expected the hi-fns-mmm-replay-map v1 fields for an MMM run.")
    for evidence in ("predictive_rotation_evidence", "lcfs_rotation_evidence"):
        if not isinstance(manifest[evidence], str) or not manifest[evidence].strip():
            raise ValueError(f"{evidence} must identify the matching run-deck settings.")
    sign = manifest["omega_sign_to_co_current"]
    if type(sign) is not int or sign not in (-1, 1):
        raise ValueError("omega_sign_to_co_current must be +1 or -1.")
    edge = np.asarray(manifest["edge_omega_rad_s"], dtype=float)
    expected = [sample["edge_omega_rad_s"] for sample in case["samples"]]
    if edge.shape != (len(expected),) or not np.array_equal(edge, expected):
        raise ValueError("The MMM LCFS rotation history must match the common case.")
    for key in ("background_relative_tolerance", "initial_omega_tolerance_rad_s"):
        tolerance = manifest[key]
        if type(tolerance) not in (float, int) or not math.isfinite(tolerance) or tolerance < 0:
            raise ValueError(f"{key} must be finite and nonnegative.")


def load_mmm(case, cdf_path, manifest):
    """Return OMEGA on its native points and an audit of shared replay inputs."""
    from netCDF4 import Dataset

    validate_case(case)
    _check_manifest(manifest, case)
    mapping = manifest["nubeam_map"]
    imported, torque_audit = import_nubeam(case, cdf_path, mapping)
    if case["provenance"].get("beam_configuration_id") != imported["provenance"]["beam_configuration_id"]:
        raise ValueError("MMM and HI-FNS must identify the same beam configuration.")
    max_torque_difference = 0.0
    for sample, peer in zip(case["samples"], imported["samples"]):
        expected = _line_sources(case, sample)
        actual = _line_sources(imported, peer)
        for key, (power, torque) in expected.items():
            peer_power, peer_torque = actual[key]
            if not math.isclose(peer_power, power, rel_tol=1e-8, abs_tol=1e-10) or not np.allclose(
                peer_torque, torque, rtol=1e-8, atol=1e-10
            ):
                raise ValueError(f"MMM CDF does not share the HI-FNS beam torque and power for {key} at {sample['time_s']} s.")
            max_torque_difference = max(max_torque_difference, float(np.max(abs(peer_torque - torque))))

    edges = psi_edges(mapping["source_psi_n_edges"], "MMM source_psi_n_edges")
    centres = _centres(manifest["psi_n_centres"], edges)
    weights = overlap_weights(edges, np.asarray(case["equilibrium"]["psi_n_edges"]))
    sample_times = np.asarray([sample["time_s"] for sample in case["samples"]], dtype=float)
    background_errors = {}
    with Dataset(cdf_path, "r") as dataset:
        times, time_axis, precision = read_time(dataset, "TIME3")
        radius, = [name for name in dataset["DVOL"].dimensions if name != time_axis]
        dims = (time_axis, radius)
        volume, _ = read_variable(dataset, "DVOL", {"cm3": 1e-6, "m3": 1.0}, dims)
        omega, _ = read_variable(dataset, "OMEGA", _OMEGA_UNITS, dims)
        aligned = time_weights(times, sample_times, precision, "linear")
        case_omega = manifest["omega_sign_to_co_current"] * interpolate_time(omega, aligned)
        weight_sum = interpolate_time(volume, aligned) @ weights
        if np.any(weight_sum <= 0):
            raise ValueError("MMM volume does not cover every rotation shell.")
        for variable, (field, units) in _BACKGROUND.items():
            values, _ = read_variable(dataset, variable, units, dims)
            projected = (interpolate_time(values * volume, aligned) @ weights) / weight_sum
            expected = np.asarray([sample["background"][field] for sample in case["samples"]])
            maximum = float(np.max(np.abs(projected - expected) / expected))
            if maximum > manifest["background_relative_tolerance"]:
                raise ValueError(f"MMM {variable} differs from the common background by {maximum:.3g} relative.")
            background_errors[field] = maximum

    initial_difference = None
    if len(case["samples"]) > 1:
        target_edges = np.asarray(case["equilibrium"]["psi_n_edges"])
        target_centres = target_edges[:-1] + np.diff(target_edges) / 2
        covered = (centres[0] <= target_centres) & (target_centres <= centres[-1])
        if not covered.any():
            raise ValueError("MMM does not cover any common initial-profile comparison points.")
        expected = np.asarray(case["initial_omega_rad_s"])[covered]
        fitted = np.interp(target_centres[covered], centres, case_omega[0])
        initial_difference = float(np.max(np.abs(fitted - expected)))
        if initial_difference > manifest["initial_omega_tolerance_rad_s"]:
            raise ValueError(f"MMM initial rotation differs from the common case by up to {initial_difference:.6g} rad/s.")

    # The supplied MMM and HI-FNS profiles use the common replay sampling window.
    return {
        "time_s": sample_times,
        "psi_n": centres,
        "omega_rad_s": case_omega,
        "audit": {
            "run_id": torque_audit["run_id"],
            "omega_sign_to_co_current": manifest["omega_sign_to_co_current"],
            "predictive_rotation_evidence": manifest["predictive_rotation_evidence"],
            "lcfs_rotation_evidence": manifest["lcfs_rotation_evidence"],
            "max_shell_torque_difference_Nm": max_torque_difference,
            "max_background_relative_difference": background_errors,
            "max_initial_omega_difference_rad_s": initial_difference,
        },
    }
