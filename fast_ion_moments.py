"""Reconstructed NBI moments for a solved hotjass v0.9.0 ScientificResult."""

from dataclasses import dataclass, replace
from types import MappingProxyType
from typing import Literal, Mapping

import numpy as np

from hotjass import physics
from scientific_results import Grid, NumericalMetadata, Quantity, ScientificResult


AngularModel = Literal["isotropic", "birth_pitch_scattering", "parallel_only"]
_ANGULAR = {
    "isotropic": "M2 = 1/3 at every energy.",
    "birth_pitch_scattering": "M2 = 1/3 + (mean birth pitch squared − 1/3) × G^beta. "
                              "Scattering uses the composition-dependent NBCD critical energy. "
                              "Birth pitch spread and pitch-selective survival are unavailable.",
    "parallel_only": "M2 = 1 at every energy.",
}
_JOULES_PER_KEV = 1e3 * physics.E_CHARGE
_NATIVE = {
    "density": "fast_ion.density_balance", "density_profile": "fast_ion.density_profile",
    "mean_energy": "fast_ion.mean_energy", "stored_energy": "energy.fast_stored",
    "pressure_fast_reduced": "pressure.fast_reduced", "pressure_total": "pressure.total_reduced",
    "pressure_total_parallel_limit": "pressure.total_parallel_fast_ion_limit",
    "beta_total": "pressure.toroidal_beta", "beta_total_parallel_limit": "pressure.toroidal_beta_parallel_fast_ion_limit",
}
_UNITS = {
    "effective_lifetime": "s", "density": "m^-3", "energy_density": "J m^-3",
    "pressure_parallel": "Pa", "pressure_perpendicular": "Pa", "pressure_kinetic": "Pa",
    "energy_pressure_residual": "J m^-3", "mean_energy": "keV",
    "population": "1", "stored_energy": "J", "pressure_parallel_integral": "Pa m^3",
    "pressure_perpendicular_integral": "Pa m^3", "pressure_kinetic_integral": "Pa m^3",
    "integrated_energy_pressure_residual": "J",
}
_BASE = ("density", "energy_density", "pressure_parallel", "pressure_perpendicular")
_RESIDENCE_SOURCE = "Solved component birth rate density × thermalization time × surviving residence quadrature"


@dataclass(frozen=True)
class FastIonMomentSettings:
    angular_model: AngularModel = "isotropic"
    energy_points: int = 64

    def __post_init__(self):
        if self.angular_model not in _ANGULAR:
            raise ValueError(f"Unknown fast-ion angular model: {self.angular_model!r}")
        if type(self.energy_points) is not int or not 2 <= self.energy_points <= 512:
            raise ValueError("No-loss energy quadrature requires 2 to 512 points.")


@dataclass(frozen=True)
class FastIonMomentResult:
    snapshot: ScientificResult
    settings: FastIonMomentSettings
    grids: Mapping[str, Grid]
    quantities: Mapping[str, Quantity]
    assumptions: Mapping[str, str]
    numerical: NumericalMetadata


def _values(result, key, shape):
    quantity = result.quantities.get(key)
    if quantity is None or quantity.values is None:
        return np.full(shape, np.nan)
    values = np.asarray(quantity.values, dtype=float)
    if values.shape != shape:
        raise ValueError(f"{key} must have shape {shape}, got {values.shape}.")
    if quantity.sample_status is not None:
        values = np.where(np.asarray(quantity.sample_status) == "available", values, np.nan)
    return np.where(np.isfinite(values), values, np.nan)


def _input_reasons(result, keys):
    reasons = []
    for key in keys:
        q = result.quantities.get(key)
        if q is None:
            reasons.append(f"{key} was not reported.")
        elif q.availability != "available" and q.reason:
            reasons.append(f"{key}: {q.reason}")
    return " ".join(reasons)


def _speed(temperature, energy, species, time):
    # Invert x = log(1 + u^3/c) / log(1 + 1/c), where x = t/tau_th.
    critical = max(physics.critical_energy_keV(temperature, species), 1e-6)
    c = (critical / energy) ** 1.5
    return np.cbrt(c * np.expm1(time * np.log1p(1 / c)))


def _pitch_second_moment(speed, birth_pitch, temperature, density, fuel, energy, species, zeff, hdt):
    if (not np.all(np.isfinite((birth_pitch, fuel, zeff, *hdt)))
            or abs(birth_pitch) > 1 or fuel < 0 or zeff < 1):
        return None
    ne = max(density, 1e10)
    ab = physics.beam_mass_number(species)
    ne1, nc1 = physics.compute_charge_neutrality(1.0, zeff)
    zh = fuel / ne * np.dot(hdt, (1.0, 0.5, 1 / 3)) + nc1 / ne1 * physics.Z_IMPURITY**2 / 12
    if zh <= 0:
        return None
    c = (14.8 * ab * max(temperature, 0.01) * zh ** (2 / 3) / energy) ** 1.5
    beta = zeff / max(ab * zh, 1e-6)
    u3 = speed**3
    memory = (u3 * (1 + c) / (u3 + c)) ** beta
    return 1 / 3 + (birth_pitch**2 - 1 / 3) * memory


def _residence(result, settings, rho, flat):
    """Return component moments, retaining missing samples on the native grid."""
    shape = (len(result.beam_components), len(rho))
    moments = {key: np.full(shape, np.nan) for key in ("effective_lifetime", *_BASE)}
    if result.feasible is not True:
        return moments, "none"
    birth = _values(result, "component.birth_rate_density", shape)
    energy = _values(result, "component.injection_energy", (shape[0],))
    thermal = ("plasma.electron_density", "plasma.electron_temperature", "plasma.thermal_fuel_density")
    if flat:
        density, temperature, fuel = (
            np.full(len(rho), _values(result, key, ())) for key in
            ("plasma.electron_density_axis", "plasma.electron_temperature_balance", "plasma.thermal_fuel_density_balance")
        )
    else:
        profiles = result.grids.get("plasma_rho")
        if profiles is None or not np.array_equal(profiles.coordinates[0].values, rho):
            return moments, "incompatible radial grids"
        density, temperature, fuel = (_values(result, f"{key}_profile", (len(rho),)) for key in thermal)

    angular = settings.angular_model
    if angular == "birth_pitch_scattering":
        birth_pitch = _values(result, "component.birth_pitch", shape)
        zeff = float(_values(result, "plasma.effective_charge", ()))
        hdt = _values(result, "species.thermal_fraction", (3,))

    delayed = result.models.get("delayed_orbit") == "pitch_scattering"
    if delayed:
        grid = result.grids.get("delayed_speed")
        count = grid.shape[-1] if grid is not None else 0
        if count >= 2:
            speeds = np.asarray(grid.coordinates[0].values, dtype=float)
            if speeds.shape != (*shape, count):
                raise ValueError("Delayed speed coordinates are not aligned with the deposition grid.")
            survival = _values(result, "component.delayed_survival", (*shape, count))
            weights = np.full(count, 1 / (count - 1))
            weights[[0, -1]] *= 0.5
        method = "Native uniform-time delayed survival trapezoid"
    else:
        nodes, weights = np.polynomial.legendre.leggauss(settings.energy_points)
        time, weights = (nodes + 1) / 2, weights / 2
        method = "Gauss–Legendre in normalized slowing-down time; analytic no-loss lifetime"

    for j, part in enumerate(result.beam_components):
        eb = energy[j]
        for k, (ne, te) in enumerate(zip(density, temperature)):
            rate = birth[j, k]
            if rate == 0:
                for key in _BASE:
                    moments[key][j, k] = 0.0
            if (not np.all(np.isfinite((ne, te, eb))) or ne < 0 or te < 0 or eb <= 0
                    or part.species not in ("H", "D", "T")):
                continue
            # The profiled backend cuts off the thermalization time at cold/empty nodes.
            if not flat and (ne == 0 or te <= 1e-4):
                moments["effective_lifetime"][j, k] = 0.0
                if rate >= 0:
                    for key in _BASE:
                        moments[key][j, k] = 0.0
                continue
            tau = physics.thermalization_time(ne, te, eb, part.species)
            if delayed:
                if count < 2:
                    continue
                u, prob = speeds[j, k], survival[j, k]
                if (not np.all(np.isfinite(u)) or not np.all(np.isfinite(prob))
                        or np.any(np.diff(u) < 0) or np.any(u < 0) or np.any(u > 1 + 1e-12)
                        or np.any((prob < 0) | (prob > 1))):
                    continue
                residence_weights = weights * prob
                lifetime = tau * np.sum(residence_weights)
            else:
                u, residence_weights = _speed(te, eb, part.species, time), weights
                lifetime = tau
            moments["effective_lifetime"][j, k] = lifetime
            if not rate > 0:
                continue
            per_sample_energy = rate * tau * (eb * _JOULES_PER_KEV) * (u*u) * residence_weights
            w = np.sum(per_sample_energy)
            moments["density"][j, k] = rate * lifetime
            moments["energy_density"][j, k] = w
            m2 = 1 / 3 if angular == "isotropic" else 1.0
            if angular == "birth_pitch_scattering" and w != 0:
                m2 = _pitch_second_moment(u, birth_pitch[j, k], te, ne, fuel[k], eb, part.species, zeff, hdt)
            if m2 is not None:
                moments["pressure_parallel"][j, k] = 2 * np.sum(m2 * per_sample_energy)
                moments["pressure_perpendicular"][j, k] = np.sum((1 - m2) * per_sample_energy)

    return moments, method


def _ratio(num, den):
    num, den = np.broadcast_arrays(num, den)
    return np.divide(num, den, out=np.full(num.shape, np.nan), where=np.isfinite(den) & (den > 0))


def _with_pressure(base):
    par, perp = base["pressure_parallel"], base["pressure_perpendicular"]
    return {**base, "pressure_kinetic": (par + 2*perp) / 3,
            "energy_pressure_residual": base["energy_density"] - perp - par / 2}


def _integrated(base, weights, volume):
    # Ignore nodal endpoints whose volume weight is exactly zero.
    support = weights > 0
    integral = {key: vals[..., support] @ weights[support] for key, vals in base.items()}
    avg = _with_pressure({key: vals / volume for key, vals in integral.items()})
    return {**avg, "population": integral["density"], "stored_energy": integral["energy_density"],
            "pressure_parallel_integral": integral["pressure_parallel"],
            "pressure_perpendicular_integral": integral["pressure_perpendicular"],
            "pressure_kinetic_integral": (integral["pressure_parallel"] + 2 * integral["pressure_perpendicular"]) / 3,
            "integrated_energy_pressure_residual": (integral["energy_density"] - integral["pressure_perpendicular"]
                                                    - integral["pressure_parallel"] / 2)}


def _quantity(key, unit, value, source, dims=(), grids=(), *, reason=None, unavailable="unavailable",
              undefined=None, provenance="approximate"):
    arr = np.asarray(value, dtype=float)
    finite = np.isfinite(arr)
    if arr.size == 0 or not np.any(finite):
        status = "not_applicable" if undefined is not None and np.all(undefined) else unavailable
        return Quantity(key, unit, None, source, "unavailable", dims, grids, availability=status, reason=reason)
    if not arr.ndim:
        return Quantity(key, unit, float(arr), source, provenance, dims, grids)
    def tuples(a):
        return tuple(tuples(row) if isinstance(row, list) else row for row in a)
    if np.all(finite):
        return Quantity(key, unit, tuples(arr.tolist()), source, provenance, dims, grids)
    unknown = unavailable if undefined is None else np.where(undefined, "not_applicable", unavailable)
    status = np.where(finite, "available", unknown)
    return Quantity(key, unit, tuples(np.where(finite, arr, None).tolist()), source, provenance, dims, grids,
                    availability="partial", reason=reason, sample_status=tuples(status.tolist()))


def _add_moments(catalog, prefix, moments, dims, grids, reason, angular_reason, unavailable):
    moments = {**moments, "mean_energy": _ratio(moments["energy_density"], moments["density"] * _JOULES_PER_KEV)}
    for name, value in moments.items():
        key = f"{prefix}.{name}"
        undefined = moments["density"] == 0 if name == "mean_energy" else None
        provenance = _RESIDENCE_SOURCE
        missing = reason
        if "pressure" in name:
            provenance += "; energy and angular moments evaluated with the same survival weights"
            missing += angular_reason
        if name == "mean_energy":
            provenance = "Reconstructed energy density / population density"
            missing += " Mean energy is undefined at zero population."
            if np.size(undefined) and np.all(undefined):
                missing = "Mean energy is undefined at zero population."
        catalog[key] = _quantity(key, _UNITS[name], value, provenance, dims, grids, reason=missing,
                                 unavailable=unavailable, undefined=undefined)


def _compare(catalog, reconstructed, native, key):
    a, b = catalog.get(reconstructed), catalog.get(native)
    if a is None or b is None:
        return
    av, bv = np.asarray(a.values, dtype=float), np.asarray(b.values, dtype=float)
    diff = av - bv
    note = "Both the native and reconstructed values are required."
    for suffix, value, unit in (("signed", diff, a.unit), ("absolute", np.abs(diff), a.unit),
                                ("relative", _ratio(diff, np.abs(bv)), "1")):
        name = f"difference.{key}.{suffix}"
        undefined = np.isfinite(diff) & (bv == 0) if suffix == "relative" else None
        catalog[name] = _quantity(
            name, unit, value, f"{reconstructed} compared with {native}; relative differences use |native|",
            reason=("Relative difference is undefined at a zero native reference." if undefined else note),
            undefined=undefined, provenance="derived",
        )


def calculate_fast_ion_moments(
    result: ScientificResult, settings: FastIonMomentSettings = FastIonMomentSettings(),
) -> FastIonMomentResult:
    """Compare native diagnostics and local NBI moments without invoking the solver."""
    if (result.backend, result.backend_version) != ("hotjass", "0.9.0"):
        raise ValueError("The reduced residence diagnostic requires a hotjass v0.9.0 snapshot.")
    flat = result.models.get("plasma") == "flat_0D"
    grid = result.grids.get("deposition_rho")
    rho = np.asarray(grid.coordinates[0].values if grid is not None else (), dtype=float)
    have_grid = rho.size > 1 and np.all(np.isfinite(rho)) and np.all(np.diff(rho) > 0)
    volume = float(_values(result, "geometry.volume", ()))
    weight = next((measure.weights for measure in grid.measures if measure.id == "plasma_volume"), None) if grid else None
    weights = np.asarray(weight, dtype=float)
    have_weights = (have_grid and weights.shape == rho.shape and np.all(np.isfinite(weights))
                    and np.all(weights >= 0) and np.any(weights > 0) and np.isfinite(volume) and volume > 0)

    catalog = {f"native.{key}": replace(result.quantities[id_], id=f"native.{key}")
               for key, id_ in _NATIVE.items() if id_ in result.quantities}
    unavailable = "infeasible" if result.feasible is False else "not_computed"
    reason = (result.infeasible_reason or "A feasible snapshot is required.") if result.feasible is not True else (
        _input_reasons(result, ("component.birth_rate_density", "component.injection_energy"))
        or "A valid local birth rate, thermal background and residence measure are required.")
    delayed = result.models.get("delayed_orbit") == "pitch_scattering"
    if delayed and result.feasible is True:
        reason += " Delayed-loss reconstruction requires the native speed and survival samples."
    angular_reason = (" Birth-pitch scattering requires the supported mean birth pitch and local fuel composition."
                      if settings.angular_model == "birth_pitch_scattering" else "")
    method = "No usable deposition grid"
    if have_grid:
        raw, method = _residence(result, settings, rho, flat)
        if method == "incompatible radial grids":
            reason = "The plasma and deposition radial nodes differ; no radial interpolation is applied."
    else:
        raw = {key: np.full((len(result.beam_components), 0), np.nan) for key in ("effective_lifetime", *_BASE)}
        if result.feasible is True:
            reason += " The native deposition grid is unavailable."

    component = {key: raw[key] for key in _BASE}
    total = {key: np.sum(value, axis=0) for key, value in component.items()}
    lines = tuple([j for j, beam in enumerate(result.beam_components) if beam.beamline_id == line.id]
                  for line in result.beamlines)
    beamline = {key: np.asarray([np.sum(value[indices], axis=0) for indices in lines]).reshape(len(lines), value.shape[-1])
                if lines else np.empty((0, value.shape[-1])) for key, value in component.items()}
    for scope, base, dims in (("component", component, ("component",)),
                              ("beamline", beamline, ("beamline",)), ("total", total, ())):
        prefix = f"reconstructed.{scope}"
        radial = _with_pressure(base)
        if scope == "component":
            radial["effective_lifetime"] = raw["effective_lifetime"]
        axes = (*dims, "deposition_rho") if have_grid else dims
        _add_moments(catalog, f"{prefix}.profile", radial, axes, axes, reason, angular_reason, unavailable)
        if have_weights:
            integrated = _integrated(base, weights, volume)
            why = reason
        else:
            empty_weights = np.zeros(base["density"].shape[-1])
            integrated = {key: np.full(np.shape(value), np.nan)
                          for key, value in _integrated(base, empty_weights, 1).items()}
            why = reason + " Native volume weights are required for integration." if result.feasible is True else reason
        # An empty component list is structural zero only for a feasible point.
        if not result.beam_components and scope == "total" and result.feasible is True:
            if "power.confined_birth" in result.quantities and result.quantities["power.confined_birth"].values == 0:
                integrated = {key: np.asarray(0.0) for key in integrated}
        _add_moments(catalog, prefix, integrated, dims, dims, why, angular_reason, unavailable)

    bt = float(_values(result, "plasma.toroidal_field", ()))
    magnetic_pressure = bt**2 / (2 * physics.MU0) if np.isfinite(bt) and bt != 0 else np.nan
    beta_pairs = (("native.beta_fast_reduced", "native.pressure_fast_reduced"),
                  *((f"reconstructed.total.beta_{axis}", f"reconstructed.total.pressure_{axis}")
                    for axis in ("parallel", "perpendicular", "kinetic")),
                  *((f"reconstructed.{scope}.beta_{axis}", f"reconstructed.{scope}.pressure_{axis}")
                    for scope in ("beamline", "component") for axis in ("parallel", "perpendicular", "kinetic")))
    for name, pressure in beta_pairs:
        q = catalog.get(pressure)
        if q is not None:
            catalog[name] = _quantity(name, "1", _ratio(np.asarray(q.values, dtype=float), magnetic_pressure),
                                      f"{pressure} / (B0² / 2 μ0)", reason=q.reason or "Nonzero B0 is required.",
                                      dims=q.dimensions, grids=q.grid_ids,
                                      unavailable=q.availability if q.values is None else "not_computed" if np.isfinite(magnetic_pressure) else "not_applicable",
                                      provenance="derived")
    for name in ("density", "mean_energy", "stored_energy", "pressure_perpendicular", "pressure_kinetic",
                 "beta_perpendicular", "beta_kinetic"):
        native = ("pressure_fast_reduced" if name.startswith("pressure") else
                  "beta_fast_reduced" if name.startswith("beta") else name)
        _compare(catalog, f"reconstructed.total.{name}", f"native.{native}", name)

    assumptions = {
        "population": "Power-based post-prompt, post-CX solver births. No extra CX attenuation or fusion burn.",
        "background": ("Flat solved electron and fuel backgrounds on the deposition grid; radial shape is a diagnostic."
                       if flat else "Solved profiles on coincident plasma and deposition nodes."),
        "angular_model": _ANGULAR[settings.angular_model],
        "pressure": "Gyrotropic moments. Perpendicular pressure is one transverse component.",
        "energy": "Local slowing-down residence from birth to zero energy; no orbit redistribution or separate fast-alpha population.",
    }
    diagnostics = NumericalMetadata(
        method, settings=MappingProxyType({"no_loss_energy_points": None if delayed else settings.energy_points,
                                          "delayed_time_samples": (result.grids["delayed_speed"].shape[-1]
                                                                   if delayed and "delayed_speed" in result.grids
                                                                   else None),
                                          "radial_nodes": len(rho),
                                          "volume_quadrature": "native deposition nodal weights"}),
        residual_quantity_ids=("reconstructed.total.profile.energy_pressure_residual",
                               "reconstructed.total.integrated_energy_pressure_residual"))
    return FastIonMomentResult(result, settings, result.grids, MappingProxyType(catalog),
                               MappingProxyType(assumptions), diagnostics)
