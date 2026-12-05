"""Version 1 fixed-boundary, single operating-point profile exchange."""

import argparse
from dataclasses import asdict
from importlib.metadata import version
from importlib.util import find_spec
import json
from pathlib import Path
import sys

import numpy as np
from hotjass.core import BeamParams, HotJassModel, PlasmaParams

from hotjass_results import from_hotjass
from operating_point_model import operating_point_model
from profile_equilibrium import STAGE2_PROVIDERS, resolve_equilibrium
from scientific_results_export import atomic_output, scientific_document

FORMAT = "hi-fns-profile-case"
RESULT_FORMAT = "hi-fns-profile-case-result"
SCHEMA_VERSION = 1
UNITS = {"rho": "1", "ne": "m^-3", "Te": "keV", "Ti": "keV"}
PROVIDERS = {"reduced_0.5D", "analytical_miller", "calculated_2d"} | STAGE2_PROVIDERS
GEOMETRY = {"major_radius", "minor_radius", "elongation", "triangularity",
            "plasma_current", "ip_sign", "toroidal_field", "bt_sign"}
PLASMA_REQUIRED = GEOMETRY | {"hydrogen_fraction", "deuterium_fraction", "tritium_fraction", "effective_charge"}
PROFILE_OWNED = {"central_density", "density_peaking", "temp_peaking", "temp_peaking_i", "n_e_min", "n_e_max"}
CONFINEMENT = {"fixed", "kaye_nstx_lmode", "kaye_nstx_hmode", "iter98y2"}
ENUMS = {
    "tau_Ee_mode": CONFINEMENT, "tau_Ei_mode": CONFINEMENT,
    "orbit_model": {"large_aspect", "st_meanshift", "st_pitch", "st_pphi"},
    "orbit_loss_deposition": {"cutoff", "consistent"},
    "cx_model": {"manual_fraction", "manual_n0", "penetration"},
    "rotation_model": {"off", "manual", "momentum_balance"},
    "species": {"H", "D", "T"},
    "shine_through_model": {"manual", "riviere", "janev_suzuki", "suzuki"},
}


class CaseError(ValueError):
    """Validation failure with a JSON field location."""

    def __init__(self, path, message, code="invalid_input"):
        super().__init__(message)
        self.path = path
        self.code = code


def object_fields(value, path, required, optional=()):
    if not isinstance(value, dict):
        raise CaseError(path, "Expected an object.")
    missing = required - value.keys()
    extra = value.keys() - required - set(optional)
    if missing or extra:
        raise CaseError(path, f"Missing fields: {sorted(missing)}. Unknown fields: {sorted(extra)}.")
    return value


def number(value, path):
    if type(value) not in (int, float):
        raise CaseError(path, "Expected a finite number.")
    try:
        if np.isfinite(float(value)):
            return float(value)
    except OverflowError:
        pass
    raise CaseError(path, "Expected a finite number.")


def bounded(value, path, low, high=None, *, strict=False):
    if value < low or (strict and value == low) or (high is not None and value > high):
        raise CaseError(path, f"Value outside allowed range (lower bound {low}, upper bound {high}).")


def parameters(cls, data, path, required, excluded=()):
    defaults = asdict(cls())
    object_fields(data, path, required, defaults.keys() - set(excluded))
    validated = {}
    for key, value in data.items():
        field = f"{path}.{key}"
        if key in ENUMS:
            if not isinstance(value, str) or value not in ENUMS[key]:
                raise CaseError(field, f"Expected one of {sorted(ENUMS[key])}.")
        elif type(defaults[key]) is bool:
            if type(value) is not bool:
                raise CaseError(field, "Expected a boolean.")
        elif key == "energy_fractions":
            if not isinstance(value, (list, tuple)) or len(value) != 3:
                raise CaseError(field, "Expected full-, half-, and third-energy power fractions.")
            value = tuple(number(x, field) for x in value)
            if min(value) < 0 or not np.isclose(sum(value), 1.0, rtol=0.0, atol=1e-10):
                raise CaseError(field, "Power fractions must be nonnegative and sum to one.")
        elif key != "tangent_R_m" or value is not None:
            value = number(value, field)
        validated[key] = value
    return cls(**validated)


def plasma_parameters(data):
    p = parameters(PlasmaParams, data, "plasma", PLASMA_REQUIRED, PROFILE_OWNED)
    for key in ("minor_radius", "elongation", "plasma_current", "toroidal_field", "tauE_e", "tauE_i",
                "tau_phi_over_tauEi", "q0"):
        bounded(getattr(p, key), f"plasma.{key}", 0, strict=True)
    bounded(p.major_radius, "plasma.major_radius", p.minor_radius, strict=True)
    if abs(p.triangularity) >= 1:
        raise CaseError("plasma.triangularity", "Absolute triangularity must be below one.")
    if p.ip_sign not in (-1, 1) or p.bt_sign not in (-1, 1):
        raise CaseError("plasma", "ip_sign and bt_sign must each be +1 or -1.")
    if not 1 <= p.effective_charge < 6:
        raise CaseError("plasma.effective_charge", "Expected 1 <= Zeff < 6 for the carbon impurity closure.")
    fractions = (p.hydrogen_fraction, p.deuterium_fraction, p.tritium_fraction)
    if min(fractions) < 0 or not np.isclose(sum(fractions), 1.0, rtol=0, atol=1e-10):
        raise CaseError("plasma", "Thermal H/D/T fractions must be nonnegative and sum to one.")
    for key in ("cx_loss_fraction", "f_alpha", "ecrh_f_e", "icrh_f_e", "icrh_f_i"):
        bounded(getattr(p, key), f"plasma.{key}", 0, 1)
    if p.p_icrh_MW > 0 and abs(p.icrh_f_e + p.icrh_f_i - 1.0) > 1e-4:
        raise CaseError("plasma", "Active ICRH electron and ion fractions must sum to one within 0.0001.")
    for key in ("p_ecrh_MW", "p_icrh_MW", "cx_n0_over_ne", "cx_n0_lcfs_over_ne", "delayed_loss_factor"):
        bounded(getattr(p, key), f"plasma.{key}", 0)
    return p


def beam_parameters(data):
    if not isinstance(data, list) or not data:
        raise CaseError("beams", "Supply at least one beamline. Use zero MW for a thermal-only case.")
    result = []
    for index, row in enumerate(data):
        path = f"beams[{index}]"
        beam = parameters(BeamParams, row, path, {"species", "power_MW", "beam_energy_keV"})
        for key in ("power_MW", "beam_width_m", "beam_height_m"):
            bounded(getattr(beam, key), f"{path}.{key}", 0)
        bounded(beam.beam_energy_keV, f"{path}.beam_energy_keV", 0, strict=True)
        for key in ("shine_through_fraction", "manual_shine_through_fraction"):
            bounded(getattr(beam, key), f"{path}.{key}", 0, 1)
        if beam.tangent_R_m is not None:
            bounded(beam.tangent_R_m, f"{path}.tangent_R_m", 0, strict=True)
        if abs(beam.vertical_angle_deg) >= 90:
            raise CaseError(f"{path}.vertical_angle_deg", "Absolute tilt must be below 90 degrees.")
        result.append(beam)
    return result


def profile_arrays(profiles):
    object_fields(profiles, "profiles", {"coordinate", "units", *UNITS})
    if profiles["coordinate"] != "sqrt_enclosed_volume_fraction":
        raise CaseError("profiles.coordinate", "Expected sqrt_enclosed_volume_fraction.")
    if profiles["units"] != UNITS:
        raise CaseError("profiles.units", f"Expected {UNITS}.")
    arrays = {}
    for key in UNITS:
        values = profiles[key]
        if not isinstance(values, list) or not 3 <= len(values) <= 4096:
            raise CaseError(f"profiles.{key}", "Expected an array of 3 to 4096 samples.")
        arrays[key] = np.array([number(x, f"profiles.{key}[{i}]") for i, x in enumerate(values)])
    rho = arrays["rho"]
    if rho[0] != 0 or rho[-1] != 1 or not np.all(np.diff(rho) > 1e-10):
        raise CaseError("profiles.rho", "Axis must span 0 to 1 with adjacent nodes more than 1e-10 apart.")
    for key in ("ne", "Te", "Ti"):
        samples = arrays[key]
        if samples.shape != rho.shape or np.any(samples[:-1] <= 0) or samples[-1] < 0:
            raise CaseError(f"profiles.{key}", "Expected one positive sample per radius, with zero allowed at the edge.")
    return arrays


def thermal_background(data):
    object_fields(data, "background", {"axis_order", "sample_location", "units", "r_m", "z_m",
                                       "ne", "Te", "Ti"}, {"valid"})
    if data["axis_order"] != ["Z", "R"] or data["sample_location"] != "nodes":
        raise CaseError("background", "Expected nodal maps in [Z,R] order.")
    units = {"R": "m", "Z": "m", **{key: UNITS[key] for key in ("ne", "Te", "Ti")}}
    if data["units"] != units:
        raise CaseError("background.units", f"Expected {units}.")
    try:
        from beamplasma.background import ThermalBackground
    except ImportError as error:
        raise CaseError("background", "Install BeamPlasma with the Stage 3 thermal-map API.",
                        "dependency_missing") from error
    try:
        def numeric(values, path, *, masked=False):
            if isinstance(values, list):
                return [numeric(item, path, masked=masked) for item in values]
            if values is None and masked:
                return np.nan
            return number(values, path)

        return ThermalBackground(
            *(numeric(data[key], f"background.{key}", masked=key in ("ne", "Te", "Ti"))
              for key in ("r_m", "z_m", "ne", "Te", "Ti")), valid=data.get("valid"))
    except (ValueError, TypeError) as error:
        if isinstance(error, CaseError):
            raise
        raise CaseError("background", str(error)) from error


def native_peaking(rho, values, field):
    """Recover the native exponent exactly to the exchange tolerance."""
    base = 1 - rho**2
    log_base = np.log1p(-rho[1:-1] ** 2)
    log_relative = np.log(values[1:-1]) - np.log(values[0])
    exponent = max(0.0, float(log_relative @ log_base / (log_base @ log_base)))
    if not np.allclose(values / values[0], base**exponent, rtol=1e-6, atol=1e-9):
        raise CaseError(field, "Power balance requires the native shape X(0)*(1-rho^2)^(2*p).",
                        "unsupported_profile_shape")
    return exponent / 2


def run_profile_case(case, *, base_dir=None):
    """Return a versioned result for a JSON-compatible input object."""
    case_id = case.get("case_id") if isinstance(case, dict) else None
    envelope = {"format": RESULT_FORMAT, "schema_version": SCHEMA_VERSION,
                "case_id": case_id if isinstance(case_id, str) else None}
    try:
        object_fields(case, "$", {"format", "schema_version", "case_id", "equilibrium",
                                  "thermal_mode", "plasma", "beams"},
                      {"equilibrium_input", "profiles", "background", "feedback", "kinetic_handoff"})
        if case["format"] != FORMAT or type(case["schema_version"]) is not int or case["schema_version"] != SCHEMA_VERSION:
            raise CaseError("$", "Expected hi-fns-profile-case schema version 1.")
        if not isinstance(case_id, str) or not case_id.strip():
            raise CaseError("case_id", "Expected a nonempty string.")
        provider, mode = case["equilibrium"], case["thermal_mode"]
        if not isinstance(provider, str) or provider not in PROVIDERS:
            raise CaseError("equilibrium", f"Expected one of {sorted(PROVIDERS)}.")
        if mode not in ("power_balance", "prescribed"):
            raise CaseError("thermal_mode", "Expected power_balance or prescribed.")
        plasma, beams = plasma_parameters(case["plasma"]), beam_parameters(case["beams"])
        use_background = "background" in case
        if use_background == ("profiles" in case):
            raise CaseError("$", "Supply exactly one of profiles or background.")
        if use_background and mode != "prescribed":
            raise CaseError("thermal_mode", "R-Z backgrounds require prescribed thermal mode.", "unsupported_mode")
        request_feedback = case.get("feedback", False)
        if type(request_feedback) is not bool:
            raise CaseError("feedback", "Expected a boolean.")
        orbit_markers = None
        if "kinetic_handoff" in case:
            handoff = object_fields(case["kinetic_handoff"], "kinetic_handoff", {"max_markers_per_component"})
            orbit_markers = handoff["max_markers_per_component"]
            if type(orbit_markers) is not int or not 1 <= orbit_markers <= 10000:
                raise CaseError("kinetic_handoff.max_markers_per_component", "Expected an integer from 1 to 10000.")
            request_feedback = True
        if request_feedback and provider == "reduced_0.5D":
            raise CaseError("feedback", "Equilibrium feedback requires a BeamPlasma provider.", "unsupported_mode")
        profiles = None if use_background else profile_arrays(case["profiles"])
        if profiles is not None:
            plasma.central_density = float(profiles["ne"][0])
        if mode == "power_balance":
            plasma.density_peaking, plasma.temp_peaking, plasma.temp_peaking_i = (
                native_peaking(profiles["rho"], profiles[key], f"profiles.{key}")
                for key in ("ne", "Te", "Ti")
            )
            if not plasma.profile_averaging and any((plasma.density_peaking, plasma.temp_peaking, plasma.temp_peaking_i)):
                raise CaseError("plasma.profile_averaging", "Enable profile averaging for nonflat profiles.")
        else:
            if provider == "reduced_0.5D":
                raise CaseError("equilibrium", "Prescribed thermal profiles require a BeamPlasma provider.",
                                "unsupported_mode")
            if plasma.alpha_heating and plasma.f_alpha > 0:
                raise CaseError("plasma.alpha_heating", "Disable alpha feedback for prescribed temperatures.")
            plasma.alpha_heating = False
            plasma.profile_averaging = True
            plasma.density_peaking = plasma.temp_peaking = plasma.temp_peaking_i = 0.0

        equilibrium = diagnostics = None
        if provider in STAGE2_PROVIDERS:
            try:
                equilibrium, diagnostics = resolve_equilibrium(provider, case.get("equilibrium_input"),
                                                              plasma, base_dir)
            except ImportError as error:
                raise CaseError("equilibrium", "Install BeamPlasma with the Stage 2 equilibrium API.",
                                "dependency_missing") from error
            except (ValueError, TypeError, OSError, OverflowError) as error:
                raise CaseError("equilibrium_input", str(error), "equilibrium_failed") from error
        elif "equilibrium_input" in case:
            raise CaseError("equilibrium_input", "This equilibrium mode does not take external inputs.")
        if orbit_markers is not None and find_spec("beamplasma.kinetic") is None:
            raise CaseError("kinetic_handoff", "Install BeamPlasma with the Stage 4 birth handoff API.",
                            "dependency_missing")
        model = operating_point_model(HotJassModel(plasma, beams), provider, equilibrium=equilibrium)
        feedback = None
        if use_background or request_feedback:
            step = getattr(model, "profile_step", None)
            if step is None:
                raise CaseError("feedback", "Install BeamPlasma with the Stage 3 feedback API.",
                                "dependency_missing")
            background = thermal_background(case["background"]) if use_background else None
            try:
                point, current, feedback = step(
                    profiles=tuple(profiles[key] for key in UNITS)
                    if mode == "prescribed" and profiles is not None else None, background=background,
                    **({"orbit_markers": orbit_markers} if orbit_markers is not None else {}))
            except ValueError as error:
                if background is None:
                    raise
                raise CaseError("background", str(error), "background_failed") from error
        elif mode == "prescribed":
            solve = getattr(model, "prescribed_profile_point", None)
            if solve is None:
                raise CaseError("thermal_mode", "Install BeamPlasma with the Stage 1 prescribed-profile API.",
                                "dependency_missing")
            point = solve(*(profiles[key] for key in UNITS))
        else:
            point = model.operating_point()

        if use_background:
            model.plasma.central_density = float(point.ne0_m3)
        effective = {"plasma": asdict(model.plasma), "beams": [asdict(beam) for beam in beams],
                     "beam_components": [dict(asdict(beam), beamline_index=i) for i, beam in model.beam_components()],
                     "thermal_mode": mode, "equilibrium": provider,
                     "temperature_amplitudes": "prescribed" if mode == "prescribed" else "solved"}
        input_name = "background" if use_background else "profiles"
        effective[input_name] = case[input_name]
        if orbit_markers is not None:
            effective["kinetic_handoff"] = handoff
        effective["plasma"]["central_density"] = point.ne0_m3
        if feedback is None:
            current = model.current_drive(point) if point.feasible else None
        snapshot = from_hotjass(model, point, current=current, run_id=case_id, device=case_id,
                                prescribed_thermal=mode == "prescribed",
                                provenance={"profile_case_schema_version": SCHEMA_VERSION,
                                            "thermal_mode": mode})
        result = {**envelope, "status": "ok" if point.feasible else "infeasible",
                  "versions": {name: version(name) for name in ("hotjass", "beamplasma")},
                  "effective_inputs": effective, "scientific": scientific_document(snapshot)}
        if feedback is not None:
            result["feedback"] = feedback
        if diagnostics is not None:
            effective["equilibrium_input"] = case["equilibrium_input"]
            result["equilibrium_diagnostics"] = diagnostics
        if not point.feasible:
            result["error"] = {"code": "infeasible", "message": point.infeasible_reason}
        return result
    except CaseError as error:
        return {**envelope, "status": "error",
                "error": {"code": error.code, "path": error.path, "message": str(error)}}
    except Exception as error:
        return {**envelope, "status": "error",
                "error": {"code": "calculation_failed", "message": str(error)}}


def read_case(path):
    def invalid_constant(value):
        raise ValueError(f"{value} is not valid JSON.")

    try:
        return run_profile_case(json.loads(path.read_text(encoding="utf-8"), parse_constant=invalid_constant),
                                base_dir=path.parent)
    except (OSError, ValueError) as error:
        return {"format": RESULT_FORMAT, "schema_version": SCHEMA_VERSION, "case_id": None,
                "status": "error", "error": {"code": "invalid_document", "message": str(error)}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.input.resolve() == args.output.resolve():
        parser.error("Use a separate output file.")
    result = read_case(args.input)
    try:
        payload = json.dumps(result, allow_nan=False, indent=2) + "\n"
        with atomic_output(args.output) as target:
            target.write(payload.encode("utf-8"))
    except (OSError, ValueError) as error:
        print(json.dumps({"status": "error", "error": {"code": "output_failed", "message": str(error)}}),
              file=sys.stderr)
        return 2
    return {"ok": 0, "error": 2, "infeasible": 3}[result["status"]]


if __name__ == "__main__":
    sys.exit(main())
