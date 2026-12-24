"""Strict input for the HI-FNS Rotation R0/R1 case contract."""

import json
import math
from pathlib import Path

from jsonschema import Draft202012Validator, validators


SCHEMA_PATH = Path(__file__).resolve().parent / "docs/rotation/rotation-case-v1.schema.json"


def _reject_constant(literal):
    raise ValueError(f"{literal} is not valid JSON")


def _finite_float(literal):
    value = float(literal)
    if value in (float("inf"), float("-inf")):
        raise ValueError(f"{literal} exceeds the finite float range")
    return value


def read_case(path):
    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=_reject_constant,
        parse_float=_finite_float,
        object_pairs_hook=_unique_keys,
    )


def _unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def _check_lengths(fields, length, path):
    for name, values in fields.items():
        if len(values) != length:
            raise ValueError(f"{path}.{name}: expected {length} values, got {len(values)}")


def _check_order(values, path):
    if any(right <= left for left, right in zip(values, values[1:])):
        raise ValueError(f"{path}: values must be strictly increasing")


def _finite_number(_checker, value):
    if not Draft202012Validator.TYPE_CHECKER.is_type(value, "number"):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


_CaseValidator = validators.extend(
    Draft202012Validator,
    type_checker=Draft202012Validator.TYPE_CHECKER.redefine("number", _finite_number),
)


def validate_case(case):
    """Check structure, shell layout, time order and beam component identity."""
    schema = read_case(SCHEMA_PATH)
    _CaseValidator(schema).validate(case)
    if type(case["schema_version"]) is not int:
        raise ValueError("$.schema_version: expected integer 1")

    grid = case["equilibrium"]
    edges = grid["psi_n_edges"]
    _check_order(edges, "$.equilibrium.psi_n_edges")
    if edges[0] != 0 or edges[-1] != 1:
        raise ValueError("$.equilibrium.psi_n_edges: expected endpoints 0 and 1")

    shell_count = len(edges) - 1
    shell_geometry = {name: grid[name] for name in ("shell_volume_m3", "shell_mean_R2_m2")}
    _check_lengths(shell_geometry, shell_count, "$.equilibrium")
    _check_lengths({"initial_omega_rad_s": case["initial_omega_rad_s"]}, shell_count, "$")
    face_geometry = {name: grid[name] for name in ("face_diffusion_geometry_m3", "face_advection_geometry_m4")}
    _check_lengths(face_geometry, len(edges), "$.equilibrium")
    for name, values in face_geometry.items():
        if values[0] != 0 or any(value <= 0 for value in values[1:]):
            raise ValueError(f"$.equilibrium.{name}: expected zero at the axis and positive elsewhere")
    _check_lengths(case["transport"], len(edges), "$.transport")

    component_ids = set()
    beamline_settings = {}
    beamline_scopes = {}
    for component in case["beam_components"]:
        identifier = component["id"]
        if identifier in component_ids:
            raise ValueError(f"$.beam_components: duplicate component ID {identifier}")
        component_ids.add(identifier)
        settings = (component["direction"], component["species"])
        beamline = component["beamline_id"]
        scope = component.get("source_scope", "energy_component")
        previous_scope = beamline_scopes.get(beamline)
        if previous_scope is not None and "beamline_total" in (scope, previous_scope):
            raise ValueError(f"{beamline}: a beamline total cannot be combined with other sources on that line")
        beamline_scopes[beamline] = scope
        if beamline_settings.setdefault(beamline, settings) != settings:
            raise ValueError("$.beam_components: direction and species must agree within each beamline")

    samples = case["samples"]
    _check_order([sample["time_s"] for sample in samples], "$.samples.time_s")
    for index, sample in enumerate(samples):
        path = f"$.samples[{index}]"
        _check_lengths(sample["background"], shell_count, f"{path}.background")
        key = "outward_face_convective_momentum_flux_Nm"
        if key in sample:
            convection = sample[key]
            _check_lengths({key: convection}, len(edges), path)
            if convection[0] != 0:
                raise ValueError(f"{path}.{key}: expected zero flux at the axis")
        sources = sample["beam_sources"]
        if sources.keys() != component_ids:
            missing = sorted(component_ids - sources.keys())
            extra = sorted(sources.keys() - component_ids)
            raise ValueError(f"{path}.beam_sources: missing {missing}, unexpected {extra}")
        torques = {key: source["thermal_torque_Nm"] for key, source in sources.items()}
        _check_lengths(torques, shell_count, f"{path}.beam_sources.thermal_torque_Nm")
