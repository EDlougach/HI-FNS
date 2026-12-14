"""Read and update the axis-relative input.gacode profiles used by TGYRO."""

import re

import numpy as np

from rotation_radial import overlap_weights


_HEADER = re.compile(r"^\s*#\s*([A-Za-z][A-Za-z0-9_]*)\s*(?:\|.*)?$")


def _sections(lines):
    headers = [(match[1].lower(), i) for i, line in enumerate(lines) if (match := _HEADER.match(line))]
    spans = {}
    for (name, start), (_, stop) in zip(headers, headers[1:] + [("", len(lines))]):
        if name in spans:
            raise ValueError(f"Duplicate input.gacode section {name}.")
        spans[name] = (start, stop)
    return spans


def _data(lines, span):
    start, stop = span
    return [body.split() for line in lines[start + 1:stop] if (body := line.split("#", 1)[0].strip())]


def profiles(text, names, *, species=False):
    lines = text.splitlines()
    spans = _sections(lines)
    if "nexp" not in spans:
        raise ValueError("input.gacode is missing nexp.")
    count = _data(lines, spans["nexp"])
    if len(count) != 1 or len(count[0]) != 1 or int(count[0][0]) < 2:
        raise ValueError("Expected at least two GACODE radial points.")
    size = int(count[0][0])
    result = {}
    for name in names:
        if name not in spans:
            raise ValueError(f"input.gacode is missing {name}.")
        rows = _data(lines, spans[name])
        if len(rows) != size or any(len(row) < 2 or int(row[0]) != i for i, row in enumerate(rows, 1)):
            raise ValueError(f"input.gacode {name} rows do not match the ordered nexp grid.")
        values = np.asarray([[float(value.replace("D", "E").replace("d", "e")) for value in row[1:]]
                             for row in rows])
        if not np.isfinite(values).all():
            raise ValueError(f"Nonfinite values in input.gacode {name}.")
        result[name] = values
    if species:
        if not {"type", "mass"} <= spans.keys():
            raise ValueError("input.gacode must identify the ion population types and masses.")
        types = [item.strip("[]").lower() for row in _data(lines, spans["type"]) for item in row]
        masses = [float(item.replace("D", "E").replace("d", "e"))
                  for row in _data(lines, spans["mass"]) for item in row]
        if (len(types) != len(masses) or not np.isfinite(masses).all() or any(mass <= 0 for mass in masses)
                or "therm" not in types or result["ni"].shape[1] != len(types)):
            raise ValueError("Ion densities, population types and masses must agree in input.gacode.")
        thermal_mass = [mass * 1.66053906660e-8 if kind == "therm" else 0
                        for kind, mass in zip(types, masses)]
        result["thermal_ion_mass_density_kg_m3"] = result["ni"] @ thermal_mass
    return result


def scalar(data, name):
    values = data[name]
    if values.shape[1] != 1:
        raise ValueError(f"input.gacode {name} must be a scalar profile.")
    return values[:, 0]


def normalized_flux(data):
    flux = scalar(data, "polflux")
    if flux[-1] == 0 or abs(flux[0]) > 1e-10 * abs(flux[-1]):
        raise ValueError("Use an axis-relative GACODE polflux from the magnetic axis to the case boundary.")
    psi = (flux - flux[0]) / (flux[-1] - flux[0])
    if not np.all(np.diff(psi) > 0):
        raise ValueError("GACODE polflux must be strictly ordered from axis to boundary.")
    return psi


def nodal_torque(case, psi, volume, sign):
    """Match EXPRO trapezoidal torque integrals on each destination interval."""
    grid = case["equilibrium"]
    weights = overlap_weights(np.asarray(grid["psi_n_edges"]), psi)
    sample = case["samples"][0]
    source = np.sum([row["thermal_torque_Nm"] for row in sample["beam_sources"].values()], axis=0)
    shell_torque = source @ weights
    interval_volumes = np.diff(volume)
    mean_density = sign * shell_torque / interval_volumes
    # q[i] + q[i+1] = 2 mean_density[i]. The alternating null mode is chosen
    # to minimize the volume-weighted error against a local nodal average.
    offsets = np.zeros(len(psi))
    for i, density in enumerate(mean_density):
        offsets[i + 1] = 2 * density - offsets[i]
    alternate = np.where(np.arange(len(psi)) % 2, -1.0, 1.0)
    measure = np.r_[interval_volumes, 0.0] + np.r_[0.0, interval_volumes]
    local = (np.r_[mean_density * interval_volumes, 0.0]
             + np.r_[0.0, mean_density * interval_volumes]) / measure
    qmom = offsets + alternate * np.dot(measure * alternate, local - offsets) / measure.sum()
    return qmom, np.r_[0.0, np.cumsum(shell_torque)]


def with_qmom(text, qmom):
    lines = text.splitlines()
    spans = _sections(lines)
    start, stop = spans.get("qmom", (len(lines), len(lines)))
    block = ["# qmom | N/m^2"] + [f"{i:4d} {value: .15E}" for i, value in enumerate(qmom, 1)]
    if start < stop:
        block.extend(line for line in lines[start + 1:stop] if line.lstrip().startswith("#"))
    return "\n".join(lines[:start] + block + lines[stop:]) + "\n"
