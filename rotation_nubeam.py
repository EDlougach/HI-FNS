"""Convert TRANSP/NUBEAM beamline torque to HI-FNS rotation cases."""

import copy

import numpy as np

from rotation_case import validate_case


_CHANNELS = {
    "collisional": "TQCOL",
    "return_current": "TQJB",
    "thermalization": "TQTH",
    "total": "TQTOT",
}
_TORQUE_UNITS = {"ntm/cm3": 1e6, "nm/cm3": 1e6, "ntm/m3": 1.0, "nm/m3": 1.0}
_VOLUME_UNITS = {"cm3": 1e-6, "m3": 1.0}
_POWER_UNITS = {"w": 1e-6, "watts": 1e-6, "watt": 1e-6, "mw": 1.0}
_TIME_UNITS = {"s": 1.0, "sec": 1.0, "second": 1.0, "seconds": 1.0}
_FIELDS = {
    "format", "schema_version", "run_id", "equilibrium_id", "beam_configuration_id",
    "sign_to_co_current", "source_psi_n_edges", "beam_numbers",
}


def _mapping(case, mapping):
    if (not isinstance(mapping, dict) or set(mapping) != _FIELDS
            or mapping["format"] != "hi-fns-nubeam-map" or type(mapping["schema_version"]) is not int
            or mapping["schema_version"] != 1):
        raise ValueError("Expected the hi-fns-nubeam-map v1 fields.")
    for name in ("run_id", "equilibrium_id", "beam_configuration_id"):
        if not isinstance(mapping[name], str) or not mapping[name].strip():
            raise ValueError(f"{name} must be a nonempty string.")
    if mapping["equilibrium_id"] != case["equilibrium"]["id"]:
        raise ValueError("NUBEAM map and rotation case must identify the same equilibrium.")
    sign = mapping["sign_to_co_current"]
    if type(sign) is not int or sign not in (-1, 1):
        raise ValueError("sign_to_co_current must be +1 or -1.")

    line_components = {}
    for component in case["beam_components"]:
        line_components.setdefault(component["beamline_id"], component)
    beams = mapping["beam_numbers"]
    if not isinstance(beams, dict) or beams.keys() != line_components.keys():
        raise ValueError("beam_numbers must map each template beamline exactly once.")
    if any(type(number) is not int or not 1 <= number <= 99 for number in beams.values()):
        raise ValueError("Each TRANSP beam number must be an integer from 1 to 99.")
    if len(set(beams.values())) != len(beams):
        raise ValueError("Duplicate TRANSP beam number.")
    return line_components


def _edges(values, name):
    if not isinstance(values, list) or not all(type(value) in (int, float) for value in values):
        raise ValueError(f"{name} must be an array of numbers.")
    array = np.asarray(values, dtype=float)
    if len(array) < 2 or array[0] != 0 or array[-1] != 1 or not np.all(np.diff(array) > 0):
        raise ValueError(f"{name} must strictly increase from 0 to 1.")
    return array


def _overlap_weights(source, target):
    lower = np.maximum(source[:-1, None], target[:-1])
    upper = np.minimum(source[1:, None], target[1:])
    return np.maximum(upper - lower, 0.0) / np.diff(source)[:, None]


def _read(dataset, name, accepted_units, dimensions=None):
    if name not in dataset.variables:
        raise ValueError(f"TRANSP CDF is missing {name}.")
    var = dataset.variables[name]
    unit = str(getattr(var, "units", "")).lower().translate(str.maketrans("", "", " -^*\t"))
    if unit not in accepted_units:
        raise ValueError(f"Unsupported units on {name}: {getattr(var, 'units', '')!r}.")
    raw = var[:]
    if np.ma.is_masked(raw) or np.asarray(raw).dtype.kind not in "iuf":
        raise ValueError(f"{name} must contain finite unmasked numbers.")
    data = np.asarray(raw, dtype=float) * accepted_units[unit]
    if not np.all(np.isfinite(data)):
        raise ValueError(f"{name} must contain finite unmasked numbers.")
    actual = var.dimensions
    if dimensions is not None:
        if len(actual) != len(dimensions) or set(actual) != set(dimensions):
            raise ValueError(f"{name} has dimensions {actual}. Expected {dimensions}.")
        data = np.transpose(data, axes=[actual.index(dim) for dim in dimensions])
    return data, actual


def _time(dataset, name):
    times, axes = _read(dataset, name, _TIME_UNITS)
    if len(axes) != 1 or not len(times) or not np.all(np.diff(times) > 0):
        raise ValueError(f"{name} must be a strictly increasing time vector.")
    dtype = dataset.variables[name].dtype
    precision = np.finfo(dtype).eps if np.issubdtype(dtype, np.floating) else np.finfo(float).eps
    return times, axes[0], precision


def _time_weights(times, targets, precision, interpolation):
    # TRANSP may store single-precision times. Snap within their precision,
    # with a local cap so two distinct samples can never be interchanged.
    targets = targets.copy()
    right = np.minimum(np.searchsorted(times, targets), len(times) - 1)
    left = np.maximum(right - 1, 0)
    nearest = np.where(abs(times[right] - targets) < abs(times[left] - targets), right, left)
    tolerance = 2 * precision * np.maximum(1e-6, abs(times[nearest]))
    if len(times) > 1:
        gaps = np.diff(times)
        local_gaps = np.minimum(np.r_[np.inf, gaps], np.r_[gaps, np.inf])
        tolerance = np.minimum(tolerance, local_gaps[nearest] / 4)
    snap = abs(times[nearest] - targets) <= tolerance
    targets[snap] = times[nearest[snap]]
    if np.any((targets < times[0]) | (targets > times[-1])):
        raise ValueError("Rotation sample time is outside the TRANSP output window.")
    left = np.searchsorted(times, targets, side="right") - 1
    right = np.minimum(left + 1, len(times) - 1)
    widths = times[right] - times[left]
    alpha = np.zeros(len(targets))
    if interpolation == "linear":
        np.divide(targets - times[left], widths, where=widths > 0, out=alpha)
    return left, right, alpha


def _interpolate(data, weights):
    left, right, alpha = weights
    if data.ndim == 2:
        alpha = alpha[:, None]
    return (1.0 - alpha) * data[left] + alpha * data[right]


def _thermal_torque(dataset, number, dimensions, volume_m3, sign):
    channels = {
        label: sign * _read(dataset, f"{prefix}{number:02d}", _TORQUE_UNITS, dimensions)[0] * volume_m3
        for label, prefix in _CHANNELS.items()
    }
    parts = [channels[key] for key in ("collisional", "return_current", "thermalization")]
    residual = channels["total"] - sum(parts)
    return channels, float(np.max(abs(residual)))


def import_nubeam(case, cdf_path, mapping):
    """Return a replay case and an SI channel/conservation report from a CDF."""
    from netCDF4 import Dataset

    validate_case(case)
    template_lines = _mapping(case, mapping)
    source_edges = _edges(mapping["source_psi_n_edges"], "source_psi_n_edges")
    target_edges = np.asarray(case["equilibrium"]["psi_n_edges"])
    overlap = _overlap_weights(source_edges, target_edges)
    sample_times = np.asarray([sample["time_s"] for sample in case["samples"]], dtype=float)
    result = copy.deepcopy(case)
    result["beam_components"] = []
    for sample in result["samples"]:
        sample["beam_sources"] = {}
    report = {
        "format": "hi-fns-nubeam-import-report",
        "schema_version": 1,
        "run_id": mapping["run_id"],
        "beam_configuration_id": mapping["beam_configuration_id"],
        "equilibrium_id": mapping["equilibrium_id"],
        "sign_to_co_current": mapping["sign_to_co_current"],
        "source_psi_n_edges": source_edges.tolist(),
        "target_psi_n_edges": target_edges.tolist(),
        "time_s": sample_times.tolist(),
        "beams": {},
    }
    with Dataset(cdf_path, "r") as dataset, np.errstate(over="raise", invalid="raise"):
        torque_times, profile_time, profile_precision = _time(dataset, "TIME3")
        power_times, power_time, power_precision = _time(dataset, "TIME")
        if "DVOL" not in dataset.variables:
            raise ValueError("TRANSP CDF is missing DVOL.")
        radial = [dim for dim in dataset.variables["DVOL"].dimensions if dim != profile_time]
        if len(radial) != 1:
            raise ValueError("DVOL must have a TIME3 and a radial shell dimension.")
        dimensions = (profile_time, radial[0])
        volume, _ = _read(dataset, "DVOL", _VOLUME_UNITS, dimensions)
        if volume.shape[1] != len(source_edges) - 1 or np.any(volume <= 0):
            raise ValueError("DVOL must supply a positive volume for each mapped native shell.")
        mode = case["torque_interpolation"]
        torque_weights = _time_weights(torque_times, sample_times, profile_precision, mode)
        power_weights = _time_weights(power_times, sample_times, power_precision, mode)
        report["source_total_volume_m3"] = _interpolate(volume, torque_weights).sum(axis=1).tolist()
        report["target_total_volume_m3"] = sum(case["equilibrium"]["shell_volume_m3"])
        for line, component in template_lines.items():
            number = mapping["beam_numbers"][line]
            channels, closure = _thermal_torque(dataset, number, dimensions, volume, mapping["sign_to_co_current"])
            power, _ = _read(dataset, f"PINJ{number:02d}", _POWER_UNITS, (power_time,))
            if np.any(power < 0):
                raise ValueError(f"PINJ{number:02d} contains negative injected power.")
            power = _interpolate(power, power_weights)
            native = {key: _interpolate(value, torque_weights) for key, value in channels.items()}
            remapped = {key: values @ overlap for key, values in native.items()}
            source_id = f"{line}.total"
            result["beam_components"].append(dict(
                id=source_id, beamline_id=line, species=component["species"], direction=component["direction"],
                source_scope="beamline_total",
            ))
            for sample, power_mw, torque in zip(result["samples"], power, remapped["total"]):
                sample["beam_sources"][source_id] = dict(injected_power_MW=float(power_mw),
                                                         thermal_torque_Nm=torque.tolist())
            report["beams"][line] = {
                "beam_number": number,
                "max_native_channel_closure_error_Nm": closure,
                "remapped_channels_Nm": {key: values.tolist() for key, values in remapped.items()},
                "remapped_total_minus_components_Nm": (
                    remapped["total"] - remapped["collisional"]
                    - remapped["return_current"] - remapped["thermalization"]
                ).tolist(),
                "remap_integral_residual_Nm": {
                    key: (values.sum(axis=1) - native[key].sum(axis=1)).tolist()
                    for key, values in remapped.items()
                },
            }

    provenance = result["provenance"]
    provenance["beam_configuration_id"] = mapping["beam_configuration_id"]
    provenance["torque_source"] = (
        f"TRANSP/NUBEAM run {mapping['run_id']}. Per-beamline TQTOTnn integrated with DVOL, "
        f"native sign factor {mapping['sign_to_co_current']:+d}, conservative psi_n overlap remap."
    )
    validate_case(result)
    return result, report


def main():
    import argparse
    import json
    from pathlib import Path
    import sys

    from jsonschema.exceptions import ValidationError

    from rotation_case import read_case
    from rotation_torque_cache import compare_superposition, make_cache, scale_case
    from scientific_results_export import atomic_output

    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    importer = commands.add_parser("import", help="convert a TRANSP CDF to a rotation case")
    importer.add_argument("template", type=Path)
    importer.add_argument("cdf", type=Path)
    importer.add_argument("mapping", type=Path)
    cache = commands.add_parser("cache", help="build a per-MW cache from single-beam cases")
    cache.add_argument("anchors", type=Path, nargs="+")
    scale = commands.add_parser("scale", help="scale the cache at fixed background and beam geometry")
    scale.add_argument("cache", type=Path)
    scale.add_argument("target", type=Path)
    scale.add_argument("--power", action="append", default=[], metavar="BEAMLINE=MW")
    compare = commands.add_parser("compare", help="compare cached predictions with simultaneous-beam torque")
    compare.add_argument("cache", type=Path)
    compare.add_argument("target", type=Path)
    for command in (importer, cache, scale, compare):
        command.add_argument("output", type=Path)
    args = parser.parse_args()
    inputs = []
    for name in ("template", "cdf", "mapping", "cache", "target"):
        if hasattr(args, name):
            inputs.append(getattr(args, name))
    inputs.extend(getattr(args, "anchors", []))
    if args.output.resolve() in {path.resolve() for path in inputs}:
        parser.error("Use a separate output file.")
    try:
        report = None
        if args.command == "import":
            result, report = import_nubeam(read_case(args.template), args.cdf, read_case(args.mapping))
        elif args.command == "cache":
            result = make_cache([read_case(path) for path in args.anchors])
        elif args.command == "scale":
            overrides = {}
            for entry in args.power:
                line, sep, value = entry.partition("=")
                if not sep or not line or line in overrides:
                    raise ValueError("Specify each --power once as BEAMLINE=MW.")
                overrides[line] = float(value)
            result = scale_case(read_case(args.cache), read_case(args.target), power_overrides=overrides)
        else:
            result = compare_superposition(read_case(args.cache), read_case(args.target))
        payload = json.dumps(result, indent=2, allow_nan=False)
        audit = json.dumps(report, indent=2, allow_nan=False) if report is not None else None
        with atomic_output(args.output) as target:
            target.write((payload + "\n").encode("utf-8"))
        if audit is not None:
            print(audit)
    except ValidationError as error:
        print(f"{error.json_path}: {error.message}", file=sys.stderr)
        return 2
    except (OSError, ValueError, ArithmeticError, ModuleNotFoundError) as error:
        print(error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
