"""Extract a steady comparison profile and its actual beam powers from TRANSP."""

import numpy as np

from rotation_transp_cdf import interpolate_time, read_time, read_variable, time_weights


def read_cdf_reference(path, mapping):
    from netCDF4 import Dataset

    fields = {
        "format", "schema_version", "id", "scenario_id", "source", "kind", "beam_configuration_id",
        "time_s", "psi_n", "omega_sign_to_co_current", "co_beam_number", "counter_beam_number",
    }
    if (not isinstance(mapping, dict) or set(mapping) != fields
            or mapping["format"] != "hi-fns-rotation-scan-reference-map"
            or type(mapping["schema_version"]) is not int or mapping["schema_version"] != 1):
        raise ValueError("Expected a v1 rotation scan TRANSP reference map.")
    if mapping["kind"] not in ("coupled_mmm", "prescribed_mmm"):
        raise ValueError("Identify whether the MMM CDF is a coupled or a prescribed-background run.")
    for key in ("id", "scenario_id", "source", "beam_configuration_id"):
        if not isinstance(mapping[key], str) or not mapping[key].strip():
            raise ValueError(f"{key} must be a nonempty string.")
    co, counter = mapping["co_beam_number"], mapping["counter_beam_number"]
    if co == counter or any(type(number) is not int or not 1 <= number <= 99 for number in (co, counter)):
        raise ValueError("Choose distinct TRANSP beam numbers between 1 and 99.")
    sign = mapping["omega_sign_to_co_current"]
    if type(sign) is not int or sign not in (-1, 1):
        raise ValueError("omega_sign_to_co_current must be +1 or -1.")
    psi = np.asarray(mapping["psi_n"], dtype=float)
    if (psi.ndim != 1 or not psi.size or not np.isfinite(psi).all() or not np.all(np.diff(psi) > 0)
            or not 0 <= psi[0] <= psi[-1] <= 1):
        raise ValueError("psi_n must strictly increase within the axis-to-LCFS range.")
    target = np.asarray([mapping["time_s"]], dtype=float)
    if target.shape != (1,) or not np.isfinite(target).all():
        raise ValueError("Select one finite time in the archived steady window.")
    with Dataset(path, "r") as data:
        profile_time, dim, precision = read_time(data, "TIME3")
        if "OMEGA" not in data.variables:
            raise ValueError("TRANSP CDF is missing OMEGA.")
        radial = [name for name in data["OMEGA"].dimensions if name != dim]
        if len(radial) != 1:
            raise ValueError("OMEGA must have a profile time axis and a radial axis.")
        omega, _ = read_variable(data, "OMEGA", {"rad/sec": 1.0, "rad/s": 1.0}, (dim, radial[0]))
        if len(psi) != omega.shape[1]:
            raise ValueError("Mapped psi_n values do not match the OMEGA radial grid.")
        profile = sign * interpolate_time(omega, time_weights(profile_time, target, precision, "linear"))[0]
        power_time, dim, precision = read_time(data, "TIME")
        weights = time_weights(power_time, target, precision, "linear")
        def power(name):
            values, _ = read_variable(data, name, {"watts": 1e-6, "w": 1e-6, "mw": 1.0}, (dim,))
            return float(interpolate_time(values, weights)[0])

        selected = (f"PINJ{co:02d}", f"PINJ{counter:02d}")
        powers = [power(name) for name in selected]
        for name, variable in data.variables.items():
            if (name.startswith("PINJ") and len(name) == 6 and name[4:].isdigit()
                    and name not in selected and variable.dimensions == (dim,)
                    and abs(power(name)) > 1e-8):
                raise ValueError(f"{name} has additional injection at the selected comparison time.")
    total = sum(powers)
    if min(powers) < 0 or total <= 0:
        raise ValueError("The chosen reference time must have nonnegative powers and some injected NBI.")
    keys = ("id", "scenario_id", "source", "kind", "beam_configuration_id")
    return {
        "format": "hi-fns-rotation-scan-reference",
        "schema_version": 1,
        **{key: mapping[key] for key in keys},
        "source": f"{mapping['source']} at {target[0]:.9g} s",
        "total_power_MW": total,
        "counter_fraction": powers[1] / total,
        "psi_n": psi.tolist(),
        "omega_rad_s": profile.tolist(),
    }
