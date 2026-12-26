"""Adapt an existing hotjass v0.9.0 solve to scientific results, without solving."""

from collections.abc import Mapping
from dataclasses import asdict, replace
from types import MappingProxyType

import numpy as np

from hotjass import __version__, physics
from rotation_kinetic import KineticRotationSettings
from operating_point_rotation import (MomentumBalanceSettings, rotation_radius, rotation_velocity,
                                      cumulative_torque, manual_rotation_profile, theta_averaged_velocity,
                                      toroidal_mach)
from scientific_results import (BeamComponent, Beamline, Coordinate, Grid, IntegrationMeasure,
                                NumericalMetadata, Quantity, ScanResult, ScientificResult)


IP_FRAME = "positive along prescribed plasma current"
TOROIDAL_FRAME = "positive counter-clockwise viewed from above"
ELLIPTICAL_RHO = "sqrt(((R-R0)/a)^2 + (Z/(kappa*a))^2), axis 0 to boundary 1"
FUEL = ("H", "D", "T")

# (backend field, scientific identifier, unit)
OP_SCALARS = (
    ("ne0_m3", "plasma.electron_density_axis", "m^-3"),
    ("Te_keV", "plasma.electron_temperature_balance", "keV"),
    ("Ti_keV", "plasma.ion_temperature_balance", "keV"),
    ("Te0_keV", "plasma.electron_temperature_axis", "keV"),
    ("Ti0_keV", "plasma.ion_temperature_axis", "keV"),
    ("nb0_m3", "fast_ion.density_balance", "m^-3"),
    ("nH0_m3", "plasma.hydrogen_density_balance", "m^-3"),
    ("nD0_m3", "plasma.deuterium_density_balance", "m^-3"),
    ("nT0_m3", "plasma.tritium_density_balance", "m^-3"),
    ("n_thermal_m3", "plasma.thermal_fuel_density_balance", "m^-3"),
    ("n_thermal_fraction", "plasma.thermal_fuel_fraction", "1"),
    ("P_NB_total_w", "power.nbi_injected", "W"),
    ("P_capt_w", "power.nbi_captured", "W"),
    ("P_shine_w", "power.shine_through", "W"),
    ("P_orbit_loss_w", "power.prompt_orbit_loss", "W"),
    ("P_cx_loss_w", "power.charge_exchange_loss", "W"),
    ("P_useful_w", "power.confined_birth", "W"),
    ("P_delayed_loss_w", "power.delayed_orbit_loss", "W"),
    ("P_e_w", "power.nbi_electron_heat", "W"),
    ("P_i_w", "power.nbi_ion_heat", "W"),
    ("P_aux_e_w", "power.auxiliary_electron_heat", "W"),
    ("P_aux_i_w", "power.auxiliary_ion_heat", "W"),
    ("P_ei_w", "power.electron_to_ion_exchange", "W"),
    ("P_alpha_w", "power.alpha_heat", "W"),
    ("pf_thermal_w", "fusion.dt_thermal_power", "W"),
    ("pf_beam_w", "fusion.dt_beam_target_power", "W"),
    ("pf_bb_dt_w", "fusion.dt_beam_beam_power", "W"),
    ("pf_dt_w", "fusion.dt_power", "W"),
    ("pf_dd_thermal_w", "fusion.dd_thermal_power", "W"),
    ("pf_dd_beam_w", "fusion.dd_beam_target_power", "W"),
    ("pf_bb_dd_w", "fusion.dd_beam_beam_power", "W"),
    ("pf_dd_w", "fusion.dd_power", "W"),
    ("pf_total_w", "fusion.total_power", "W"),
    ("neutron_rate_thermal_s", "neutron.thermal_rate", "s^-1"),
    ("neutron_rate_beam_s", "neutron.beam_target_rate", "s^-1"),
    ("neutron_rate_bb_s", "neutron.beam_beam_rate", "s^-1"),
    ("neutron_rate_s", "neutron.total_rate", "s^-1"),
    ("v_phi_m_s", "rotation.velocity", "m s^-1"),
    ("torque_total_Nm", "rotation.torque", "N m"),
    ("pressure_pa", "pressure.total_reduced", "Pa"),
    ("beta_t", "pressure.toroidal_beta", "1"),
    ("pressure_anisotropic_pa", "pressure.total_parallel_fast_ion_limit", "Pa"),
    ("beta_t_anisotropic", "pressure.toroidal_beta_parallel_fast_ion_limit", "1"),
    ("avg_fast_energy_keV", "fast_ion.mean_energy", "keV"),
    ("R_fast_thermal", "energy.fast_to_thermal_ratio", "1"),
    ("tau_E_s", "confinement.electron_energy_time", "s"),
    ("tau_Ei_s", "confinement.ion_energy_time", "s"),
)

# Fields explicitly returned by the v0.9.0 infeasible branch.
PARTIAL_OP = frozenset("""
    ne0_m3 Te_keV nb0_m3 P_NB_total_w P_capt_w P_shine_w P_orbit_loss_w P_cx_loss_w P_useful_w
    P_e_w P_i_w P_aux_e_w P_aux_i_w P_ei_w P_alpha_w tau_E_s tau_Ei_s
""".split())

COMPONENT_FIELDS = (
    ("f_capture", "capture_fraction", "1", "captured / injected beam power"),
    ("f_orbit_loss", "prompt_loss_fraction", "1", "prompt loss / captured power"),
    ("f_cx_loss", "cx_loss_fraction", "1", "CX loss / post-prompt power"),
    ("cx_f_particle", "cx_particle_loss_fraction", "1", "CX particle loss / post-prompt particles"),
    ("cx_gamma", "cx_gamma", "1", "CX figure of merit"),
    ("cx_escape_probability", "cx_escape_probability", "1", "informational escape probability"),
    ("cx_n0_m3", "cx_background_neutral_density", "m^-3", "effective background density used for CX"),
    ("f_delayed_loss", "delayed_loss_fraction", "1", "delayed loss / confined birth power"),
    ("f_delayed_loss_N", "delayed_particle_loss_fraction", "1", "delayed loss / confined births"),
    ("Le", "gross_electron_heat_fraction", "1", "gross electron heat / confined birth power"),
    ("Li", "gross_ion_heat_fraction", "1", "gross ion heat / confined birth power"),
)

PROFILE_FIELDS = (
    ("ne_profile_m3", "plasma.electron_density_profile", "m^-3"),
    ("Te_profile_keV", "plasma.electron_temperature_profile", "keV"),
    ("Ti_profile_keV", "plasma.ion_temperature_profile", "keV"),
    ("n_fuel_profile_m3", "plasma.thermal_fuel_density_profile", "m^-3"),
    ("nb_profile_m3", "fast_ion.density_profile", "m^-3"),
    ("pf_thermal_profile_wm3", "fusion.thermal_power_density", "W m^-3"),
    ("pf_beam_profile_wm3", "fusion.beam_target_power_density", "W m^-3"),
)

DEPOSITION_FIELDS = (
    ("beam_birth_profiles_m3s", "birth_rate_density", "m^-3 s^-1", "confined post-CX births before delayed loss"),
    ("beam_pitch_profiles", "birth_pitch", "1", "birth-weighted signed parallel speed / speed"),
    ("beam_tau_ratio_profiles", "delayed_lifetime_ratio", "1", "effective lifetime / thermalization time"),
    ("beam_dl_eps_e_profiles", "delayed_electron_energy_fraction", "1", "lost electron heat / component birth energy"),
    ("beam_dl_eps_i_profiles", "delayed_ion_energy_fraction", "1", "lost ion heat / component birth energy"),
    ("beam_dl_lost_N_profiles", "delayed_particle_loss_profile", "1", "lost particles / local confined births"),
)

CURRENT_FIELDS = (
    ("I_nb_A", "current.nbi", "A", ()),
    ("I_bs_A", "current.bootstrap", "A", ()),
    ("I_p_A", "current.prescribed_total", "A", ()),
    ("I_ind_A", "current.inductive_remainder", "A", ()),
    ("f_ni", "current.non_inductive_fraction", "1", ()),
    ("f_bs", "current.bootstrap_fraction", "1", ()),
    ("eta_cd", "current.nbi_efficiency", "10^20 A W^-1 m^-2", ()),
    ("n_line_m3", "current.line_average_density", "m^-3", ()),
    ("q0", "current.assumed_q0", "1", ()),
    ("q_edge", "current.estimated_q95", "1", ()),
    ("q_cyl", "current.cylindrical_edge_q", "1", ()),
    ("nu_j", "current.assumed_profile_exponent", "1", ()),
    ("I_nb_per_beam_A", "component.nbi_current", "A", ("component",)),
    ("eta_cd_per_beam", "component.nbi_efficiency", "10^20 A W^-1 m^-2", ("component",)),
    ("j_nb_per_beam", "component.nbi_current_density", "A m^-2", ("component", "current_rho")),
    ("j_fast_per_beam", "component.unshielded_current_density", "A m^-2", ("component", "current_rho")),
    ("j_nb", "current.nbi_density", "A m^-2", ("current_rho",)),
    ("j_bs", "current.bootstrap_density", "A m^-2", ("current_rho",)),
    ("shielding", "current.electron_shielding", "1", ("current_rho",)),
    ("q", "current.assumed_q_profile", "1", ("current_rho",)),
    ("nu_star_e", "current.electron_collisionality", "1", ("current_rho",)),
    ("beta_scatter", "current.first_component_scattering_beta", "1", ("current_rho",)),
)

CURRENT_EFFICIENCY = "signed NBCD x R0 x line-average electron density / injected NBI power"

SCAN_UNITS = {
    **dict.fromkeys(("n_e", "n_e_valid_min", "n_e_valid_max", "n_D", "n_T", "n_b"), "m^-3"),
    **dict.fromkeys(("Te", "Ti", "Te0", "Ti0", "E_fast"), "keV"),
    **dict.fromkeys(("P_e", "P_i", "Pi_e", "P_shine-through", "P_alpha", "P_aux_e", "P_aux_i",
                     "Pf_tot", "Pf_th", "Pf_b", "Pf_bb", "Pf_DT", "Pf_DD", "P_orbit", "P_cx",
                     "P_useful", "P_lost", "P_delayed", "P_lost_total"), "MW"),
    **dict.fromkeys(("tau_S", "tauE_e", "tauE_i", "tau_IE"), "s"),
    "Q": "1", "R": "1", "Pr_th": "Pa", "Pr_fast": "Pa", "beta_T": "%",
}


def _freeze(value):
    if isinstance(value, Mapping):
        return MappingProxyType({key: _freeze(item) for key, item in value.items()})
    if isinstance(value, (tuple, list)):
        return tuple(_freeze(item) for item in value)
    return value


def _tuple_data(value):
    """Turn numerical arrays (including optional null samples) into immutable values."""
    if isinstance(value, list):
        return tuple(_tuple_data(item) for item in value)
    return value


def _axis(id_, values, unit, definition, location="nodes", *, source=""):
    coordinate = Coordinate(id_, unit, (id_,), tuple(values), definition, source)
    return Grid(id_, (id_,), (len(values),), (coordinate,), location)


def _radial_axis(id_, rho, volume, area, source, surfaces=None):
    rho = np.asarray(rho, dtype=float)
    definition = ELLIPTICAL_RHO if surfaces is None else "sqrt(enclosed equilibrium volume / total volume)"
    grid = _axis(id_, rho.tolist(), "1", definition, source=source)
    dr = np.diff(rho)
    trapezoid = (np.r_[dr, 0.0] + np.r_[0.0, dr]) / 2.0
    measures = tuple(
        IntegrationMeasure(name, unit, grid.dimensions, tuple((2.0 * extent * rho).tolist()),
                           tuple((2.0 * extent * rho * trapezoid).tolist()), definition, "nodal trapezoid")
        for name, unit, extent, definition in (
            ("plasma_volume", "m^3", volume, "dV/dρ = 2 V ρ"),
            ("poloidal_area", "m^2", area, "effective dA/dρ = (dV/dρ)/(2 π R0)"),
        )
    )
    if surfaces is not None:
        enclosed = surfaces.enclosed_poloidal_area
        da = np.diff(enclosed(rho))
        area_weights = (np.r_[da, 0.0] + np.r_[0.0, da]) / 2.0
        measures = (measures[0], IntegrationMeasure(
            "poloidal_area", "m^2", grid.dimensions, tuple(enclosed.derivative()(rho)),
            tuple(area_weights), "poloidal area enclosed by equilibrium contours", "shell trapezoid",
        ))
    return replace(grid, measures=measures)


class _ResultData:
    def __init__(self):
        self.grids = {}
        self.quantities = {}

    def add(self, id_, units, values, source, *, grid_ids=(), dimensions=None, provenance="direct",
            availability=None, reason=None, sample_status=None, **metadata):
        linked_grids = tuple(grid for grid in grid_ids if grid in self.grids)
        if dimensions is None:
            dimensions = tuple(dim for key in linked_grids for dim in self.grids[key].dimensions)
        if values is not None:
            shape = tuple(n for key in grid_ids for n in self.grids[key].shape)
            arr = np.asarray(values, dtype=float)
            if arr.shape != shape:
                raise ValueError(f"{id_}: expected shape {shape}, got {arr.shape}")
            finite = np.isfinite(arr)
            status = np.where(finite, "available", "non_finite")
            if sample_status is not None:
                mask = np.asarray(sample_status)
                if mask.shape != shape:
                    raise ValueError(f"{id_}: sample status must have shape {shape}")
                status = np.where(mask == "available", status, mask)
            if not np.all(status == "available"):
                sample_status = _tuple_data(status.tolist()) if arr.ndim else None
                if availability is None:
                    unique = set(status.flat)
                    uniform = next(iter(unique)) if len(unique) == 1 else None
                    if "available" in unique:
                        availability = "partial"
                    elif uniform in ("non_finite", "not_applicable", "infeasible"):
                        availability = uniform
                    else:
                        availability = "unavailable"
                reason = reason or "Some or all source values are non-finite or lack valid support."
                values = _tuple_data(np.where(status == "available", arr, None).tolist())
            else:
                values = _tuple_data(arr.tolist())
                sample_status = None
        else:
            availability = availability or "unavailable"
            reason = reason or "The backend did not report this value."
        self.quantities[id_] = Quantity(
            id_, units, values, source, provenance, dimensions, linked_grids,
            availability=availability or "available", reason=reason, sample_status=sample_status, **metadata,
        )

    def derived(self, id_, units, values, source, **metadata):
        self.add(id_, units, values, source, provenance="derived", **metadata)


def _optional(values):
    return values if len(values) else None


def _divide(top, bottom):
    if top is None or bottom is None:
        return None
    top, bottom = np.broadcast_arrays(np.asarray(top, dtype=float), np.asarray(bottom, dtype=float))
    return np.divide(top, bottom, out=np.full(top.shape, np.nan), where=bottom > 0)


def thermal_fit_applicability(op, cfg, reaction):
    """Assess the thermal fusion fit on the solved temperature support."""
    if not op.feasible:
        return "not_assessed", None
    if cfg.mix_D <= 0.0 or reaction == "dt" and cfg.mix_T <= 0.0:
        return "not_applicable", "The required thermal fuel species is absent."
    if op.Ti_profile_keV:
        t = np.asarray(op.Ti_profile_keV)[np.asarray(op.n_fuel_profile_m3) > 0.0]
    else:
        t = np.asarray([op.Ti0_keV], dtype=float)
    t = t[np.isfinite(t)]
    if np.any((t < 0.2) | (t > 100.0)):
        return "outside_range", "Thermal Bosch–Hale fit range is 0.2–100 keV in local ion temperature."
    if t.size and (op.Ti_profile_keV or not cfg.profile_averaging):
        return "within_range", None
    return "not_assessed", None


def _operating_point(data, op, cfg, delayed, thermal_flags):
    active = {
        "P_orbit_loss_w": cfg.enable_orbit_loss,
        "P_delayed_loss_w": delayed,
        "P_ei_w": cfg.enable_equipartition,
        "P_alpha_w": cfg.enable_alpha_heating,
        "v_phi_m_s": cfg.rotation_model != "off",
        "torque_total_Nm": cfg.rotation_model == "momentum_balance",
        "pf_bb_dt_w": cfg.enable_beam_beam,
        "pf_bb_dd_w": cfg.enable_beam_beam,
        "neutron_rate_bb_s": cfg.enable_beam_beam,
    }
    species = {
        "nH0_m3": ("H",), "nD0_m3": ("D",), "nT0_m3": ("T",),
    }
    normalization = {
        "P_useful_w": "captured power less prompt orbit and CX losses, upstream of delayed loss",
        "P_e_w": "net NBI electron heating after delayed orbit loss",
        "P_i_w": "net NBI ion heating after delayed orbit loss",
        "P_ei_w": "positive for electron to ion energy transfer",
        "n_thermal_fraction": "thermal fuel density / (thermal fuel density + fast-ion density)",
        "nb0_m3": "fast-ion density in the volume-averaged balance",
        "R_fast_thermal": "reduced fast-ion energy density / reduced thermal energy density",
        "avg_fast_energy_keV": "component means weighted by useful beam power",
        "pressure_pa": "thermal plus reduced fast-ion contribution at the configured pitch assumption",
        "pressure_anisotropic_pa": "total reduced pressure in the purely parallel fast-ion limit",
        "beta_t": "total reduced pressure / magnetic pressure at R0",
        "beta_t_anisotropic": "purely parallel fast-ion limit total pressure / magnetic pressure at R0",
    }
    if cfg.rotation_model == "manual":
        normalization["v_phi_m_s"] = "Prescribed thermal fuel mass mean, weighted by n_fuel m_ion dV"
    for field, id_, units in OP_SCALARS:
        missing = not op.feasible and field not in PARTIAL_OP
        flag, explanation = thermal_flags.get(field, ("not_assessed", None))
        data.add(id_, units, None if missing else getattr(op, field), f"OperatingPoint.{field}",
                 availability="infeasible" if missing else None,
                 reason=op.infeasible_reason if missing else None,
                 reference_frame=IP_FRAME if field in ("v_phi_m_s", "torque_total_Nm") else "",
                 normalization=normalization.get(field, ""), entities=species.get(field, ()),
                 model_active=active.get(field), applicability=flag, applicability_reason=explanation)

    for field, name, units, definition in COMPONENT_FIELDS:
        values = _optional(getattr(op, field))
        late = field in ("f_delayed_loss", "f_delayed_loss_N")
        mismatch = late and not op.feasible
        mode_active = delayed if late else (cfg.enable_orbit_loss if field == "f_orbit_loss" else None)
        if field in ("cx_gamma", "cx_escape_probability", "cx_n0_m3"):
            mode_active = cfg.cx_model != "manual_fraction"
            if not mode_active:
                definition += "; placeholder in manual CX mode"
        if field == "cx_f_particle" and cfg.cx_model == "manual_fraction":
            definition += "; equal to the manual power-loss fraction"
        data.add(f"component.{name}", units, values, f"OperatingPoint.{field}", grid_ids=("component",),
                 normalization=definition, model_active=mode_active,
                 availability=("infeasible" if mismatch else "not_applicable" if late and not delayed else None),
                 reason=(op.infeasible_reason if mismatch else "Delayed loss is disabled." if late and not delayed
                         else None))


def _profiles(data, op, cfg, delayed, thermal_flag):
    absent = {"availability": "infeasible", "reason": op.infeasible_reason} if not op.feasible else {}
    for field, id_, units in PROFILE_FIELDS:
        values = _optional(getattr(op, field))
        missing = absent
        if values is None and op.feasible:
            missing = {
                "availability": "not_computed",
                "reason": ("Flat 0-D does not store a plasma profile." if not cfg.profile_averaging
                           else "The solver did not return this plasma profile."),
            }
        flag, explanation = thermal_flag if field == "pf_thermal_profile_wm3" else ("not_assessed", None)
        data.add(id_, units, values, f"OperatingPoint.{field}", grid_ids=("plasma_rho",),
                 dimensions=("plasma_rho",), applicability=flag, applicability_reason=explanation, **missing)

    for field, name, units, definition in DEPOSITION_FIELDS:
        values = _optional(getattr(op, field))
        late = name.startswith("delayed")
        missing = absent
        if values is None and op.feasible:
            missing = ({"availability": "not_applicable", "reason": "Delayed loss is disabled."}
                       if late and not delayed else
                       {"availability": "not_computed", "reason": "The solver did not return this deposition array."})
        pitch = name == "birth_pitch"
        status = None
        if pitch and values is not None:
            births = np.asarray(op.beam_birth_profiles_m3s)
            status = np.where(np.isfinite(births) & (births > 0.0), "available", "no_birth_support")
        data.add(f"component.{name}", units, values, f"OperatingPoint.{field}", normalization=definition,
                 grid_ids=("component", "deposition_rho"), dimensions=("component", "deposition_rho"),
                 reference_frame=IP_FRAME if pitch else "", model_active=delayed if late else None,
                 sample_status=status, **missing)

    speed = _optional(op.beam_survival_u)
    probability = _optional(op.beam_survival_P)
    if (speed is None) != (probability is None):
        raise ValueError("Delayed-loss speed coordinates and survival values must be paired")
    dimensions = ("component", "deposition_rho", "slowing_down_sample")
    speed_status = None
    if speed is not None:
        speed = np.asarray(speed, dtype=float)
        shape = speed.shape
        expected = (data.grids["component"].shape[0], data.grids["deposition_rho"].shape[0])
        if len(shape) != 3 or shape[:2] != expected or np.shape(probability) != shape:
            raise ValueError("Delayed-loss arrays must align with component, deposition radius and speed sample")
        finite = np.isfinite(speed)
        speed_status = np.where(finite, "available", "non_finite_coordinate")
        data.grids["delayed_speed"] = Grid(
            "delayed_speed", dimensions, shape,
            (Coordinate("u", "1", dimensions, _tuple_data(np.where(finite, speed, None).tolist()),
                        "v / component birth speed, sampled on each slowing-down path",
                        source="OperatingPoint.beam_survival_u"),),
            "samples", parent_grid_ids=("component", "deposition_rho"),
        )
    missing = (absent if not op.feasible else
               {"availability": "not_computed" if delayed else "not_applicable",
                "reason": "No delayed survival arrays were returned." if delayed else "Delayed loss is disabled."})
    data.add("component.delayed_survival", "1", probability, "OperatingPoint.beam_survival_P",
             grid_ids=("delayed_speed",), dimensions=dimensions, model_active=delayed, sample_status=speed_status,
             normalization="survival against delayed orbit loss, conditional on a confined birth",
             **(missing if probability is None else {}))


def _sum_groups(values, groups):
    return np.stack([np.sum(values[mask], axis=0) for mask in groups]) if groups else np.empty((0, *values.shape[1:]))


def _beam_balance(data, op, components, delayed, by_line):
    power = np.asarray([beam.power_MW * 1.0e6 for _, beam in components])
    energies = np.asarray([beam.beam_energy_keV for _, beam in components])
    joules = energies * (1.0e3 * physics.E_CHARGE)
    data.add("component.injection_energy", "keV", energies, "HotJassModel.beam_components",
             grid_ids=("component",))
    data.add("component.nbi_injected", "W", power, "HotJassModel.beam_components", grid_ids=("component",))
    for field, name, unit in (
        ("beam_width_m", "aperture_width", "m"), ("beam_height_m", "aperture_height", "m"),
        ("tangent_R_m", "tangency_R", "m"), ("tangent_Z_m", "tangency_Z", "m"),
        ("vertical_angle_deg", "vertical_tilt", "deg"),
    ):
        values = [getattr(beam, field) for _, beam in components]
        if field == "tangent_R_m":
            values = [data.quantities["geometry.major_radius"].values if value is None else value for value in values]
        data.add(f"component.{name}", unit, values, f"Effective beam component {field}",
                 grid_ids=("component",), reference_frame="positive rises along the beam" if unit == "deg" else "")

    captured = power * np.asarray(op.f_capture)
    prompt = captured * np.asarray(op.f_orbit_loss)
    post_prompt = captured * (1.0 - np.asarray(op.f_orbit_loss))
    cx = post_prompt * np.asarray(op.f_cx_loss)
    birth = post_prompt * (1.0 - np.asarray(op.f_cx_loss))
    loss = None if not op.feasible or delayed and not op.f_delayed_loss else (
        birth * np.asarray(op.f_delayed_loss) if delayed else np.zeros_like(birth))
    net_heat = None if loss is None else birth - loss
    stages = {
        "nbi_injected": power, "nbi_captured": captured, "shine_through": power - captured,
        "prompt_orbit_loss": prompt, "charge_exchange_loss": cx, "confined_birth": birth,
        "delayed_orbit_loss": loss, "nbi_net_heat": net_heat,
    }
    source = "Effective component powers and OperatingPoint stage fractions"
    species = np.asarray([beam.species.upper() for _, beam in components])
    by_species = tuple(species == name for name in FUEL)
    for name, values in stages.items():
        if name != "nbi_injected":
            data.derived(f"component.{name}", "W", values, source, grid_ids=("component",))
        for axis, groups in (("beamline", by_line), ("species", by_species)):
            data.derived(f"{axis}.{name}", "W", None if values is None else _sum_groups(values, groups), source,
                         grid_ids=(axis,))
    for name, numerator, denominator in (
        ("capture_fraction", captured, power), ("shine_through_fraction", power - captured, power),
        ("prompt_loss_fraction", prompt, captured), ("cx_loss_fraction", cx, post_prompt),
        ("delayed_loss_fraction", loss, birth),
    ):
        divisor = _sum_groups(denominator, by_line)
        fractions = None if numerator is None else _divide(_sum_groups(numerator, by_line), divisor)
        status = None if fractions is None else np.where(divisor > 0, "available", "not_applicable")
        data.derived(f"beamline.{name}", "1", fractions, source, grid_ids=("beamline",), sample_status=status,
                     reason="A fraction with zero upstream power is undefined." if status is not None
                     and np.any(divisor <= 0) else None,
                     normalization=data.quantities[f"component.{name}"].normalization
                     if f"component.{name}" in data.quantities else "shine-through / injected power")

    birth_rate = _divide(birth, joules)
    data.derived("beam.confined_birth_rate", "s^-1", birth_rate.sum(), "Sum of component confined birth rates",
                 normalization="prior to delayed orbit loss")
    lost_rate = None if not op.feasible or delayed and not op.f_delayed_loss_N else (
        birth_rate * np.asarray(op.f_delayed_loss_N) if delayed else np.zeros_like(birth_rate))
    survivors = None if lost_rate is None else birth_rate - lost_rate
    for name, rates, source in (
        ("confined_birth_rate", birth_rate, "Confined birth power / injection energy"),
        ("delayed_particle_loss_rate", lost_rate, "Confined birth rate × delayed particle-loss fraction"),
        ("birth_rate_surviving_delayed_loss", survivors, "Confined birth rate less delayed particle loss"),
    ):
        for axis, groups in (("component", None), ("beamline", by_line), ("species", by_species)):
            values = rates if rates is None or groups is None else _sum_groups(rates, groups)
            data.derived(f"{axis}.{name}", "s^-1", values, source, grid_ids=(axis,),
                         reason="The solve did not return this delayed particle balance." if rates is None else None)

    births = None if not op.beam_birth_profiles_m3s else np.asarray(op.beam_birth_profiles_m3s)
    power_density = None if births is None else births * joules[:, None]
    for axis, groups in (("component", None), ("beamline", by_line), ("species", by_species)):
        for name, units, values in (("birth_power_density", "W m^-3", power_density),
                                    ("birth_rate_density", "m^-3 s^-1", births)):
            if axis == "component" and name == "birth_rate_density":
                continue
            if values is not None and groups is not None:
                values = _sum_groups(values, groups)
            data.derived(f"{axis}.{name}", units, values, "Native birth profiles and component energies",
                         grid_ids=(axis, "deposition_rho"), dimensions=(axis, "deposition_rho"),
                         normalization="confined births before delayed loss")

    if births is not None:
        weight = np.asarray(data.grids["deposition_rho"].measures[0].weights)
        integrated = power_density @ weight
        pitch = np.asarray(op.beam_pitch_profiles)
        weighted_pitch = np.where(births > 0, pitch, 0) * births
        line_pitch = _divide(_sum_groups(weighted_pitch, by_line), _sum_groups(births, by_line))
    else:
        integrated = line_pitch = None
    data.derived("beamline.birth_pitch", "1", line_pitch, "Birth-rate-weighted effective component pitch",
                 grid_ids=("beamline", "deposition_rho"), dimensions=("beamline", "deposition_rho"),
                 reference_frame=IP_FRAME, normalization="weighted by local confined birth rate",
                 sample_status=None if births is None else np.where(
                     _sum_groups(births, by_line) > 0.0, "available", "no_birth_support"))
    data.derived("component.birth_profile_integral", "W", integrated, "Quadrature of native birth power density",
                 grid_ids=("component",))
    data.derived("component.birth_profile_residual", "W", None if integrated is None else integrated - birth,
                 "Native birth profile integral minus useful component power", grid_ids=("component",))

    for channel, gross, eps in (("electron", op.Le, op.beam_dl_eps_e_profiles),
                                ("ion", op.Li, op.beam_dl_eps_i_profiles)):
        gross = np.asarray(gross)
        if not op.feasible or delayed and (births is None or not len(eps)):
            net = None
        elif delayed:
            den = births @ weight
            lost = np.divide((births * np.asarray(eps)) @ weight, den, out=np.zeros_like(den), where=den > 0)
            net = birth * (gross - np.minimum(lost, gross))
        else:
            net = birth * gross
        for axis, values in (("component", net), ("beamline", None if net is None else _sum_groups(net, by_line))):
            data.derived(f"{axis}.nbi_{channel}_heat", "W", values,
                         "Useful power x (gross split minus capped birth-weighted delayed loss)",
                         grid_ids=(axis,))


def _plasma_and_balance(data, op, cfg, plasma, volume, thermal_flag, surfaces=None, *, prescribed=False):
    geo = cfg.geometry
    area = volume / (2.0 * np.pi * geo.major_radius)
    for name, units, value in (
        ("major_radius", "m", geo.major_radius), ("minor_radius", "m", geo.minor_radius),
        ("elongation", "1", geo.elongation), ("triangularity", "1", geo.triangularity),
        ("volume", "m^3", volume), ("effective_charge", "1", cfg.Zeff),
    ):
        data.add(f"geometry.{name}" if name != "effective_charge" else "plasma.effective_charge",
                 units, value, "Solved TokamakConfig and TokamakGeometry")
    data.derived("geometry.aspect_ratio", "1", geo.aspect_ratio(), "Reduced R0/a")
    if surfaces is None:
        data.derived("geometry.poloidal_area", "m^2", area, "V / (2 π R0)")
    else:
        data.derived("geometry.poloidal_area", "m^2", float(surfaces.enclosed_poloidal_area(1)),
                     "Area enclosed by the last closed flux surface")
    data.derived("geometry.centrepost_radius", "m",
                 cfg.centrepost_radius_m if cfg.centrepost_radius_m > 0 else geo.major_radius - geo.minor_radius,
                 "Prescribed centre post or automatic R0 − a")
    for name, units, value in (("toroidal_field", "T", cfg.Bt0 * cfg.bt_sign),
                               ("plasma_current", "A", cfg.Ip_MA * 1.0e6 * cfg.ip_sign)):
        data.derived(f"plasma.{name}", units, value, "Solved magnitude and toroidal direction",
                     reference_frame=TOROIDAL_FRAME)
    data.add("plasma.assumed_q0_input", "1", cfg.q0, "Solved TokamakConfig.q0")
    data.add("confinement.enhancement", "1", cfg.tauE_enhancement, "Solved TokamakConfig.tauE_enhancement",
             normalization="h = H − 1")
    data.derived("confinement.enhancement_multiplier", "1", 1.0 + max(cfg.tauE_enhancement, -0.99),
                 "hotjass solve: H = 1 + max(h, −0.99)",
                 model_active=any(mode in ("kaye_nstx_lmode", "kaye_nstx_hmode", "iter98y2")
                                  for mode in (cfg.tau_Ee_mode, cfg.tau_Ei_mode)))
    for grid_id in ("plasma_rho", "deposition_rho", "current_rho"):
        grid = data.grids.get(grid_id)
        if grid is None:
            continue
        rho_squared = np.square(grid.coordinates[0].values)
        data.derived(f"geometry.enclosed_volume.{grid_id}", "m^3", volume * rho_squared, "V × ρ²",
                     grid_ids=(grid_id,))
        enclosed_area = (area * rho_squared if surfaces is None else
                         surfaces.enclosed_poloidal_area(grid.coordinates[0].values))
        data.derived(f"geometry.enclosed_poloidal_area.{grid_id}", "m^2", enclosed_area,
                     "A × ρ²" if surfaces is None else "Area enclosed by each equilibrium contour",
                     grid_ids=(grid_id,))

    mix = np.asarray((cfg.mix_H, cfg.mix_D, cfg.mix_T))
    data.add("species.thermal_fraction", "1", mix, "Solved TokamakConfig.mix_H/mix_D/mix_T",
             grid_ids=("species",))
    densities = np.asarray((op.nH0_m3, op.nD0_m3, op.nT0_m3)) if op.feasible else None
    data.derived("species.thermal_inventory", "1", None if densities is None else densities * volume,
                 "Balance species densities × plasma volume", grid_ids=("species",),
                 normalization="particle count")
    radial_fuel = _optional(op.n_fuel_profile_m3)
    data.derived("species.thermal_density_profile", "m^-3",
                 None if radial_fuel is None else np.outer(mix, radial_fuel),
                 "Effective thermal mix × native thermal fuel density",
                 grid_ids=("species", "plasma_rho"), dimensions=("species", "plasma_rho"))

    n_balance = op.ne0_m3 / (1 + 2 * max(cfg.density_peaking, 0)) if cfg.profile_averaging else op.ne0_m3
    density_formula = "Solver density peaking convention"
    if prescribed and op.feasible:
        n_balance = physics.profile_volume_average(np.asarray(op.ne_profile_m3), np.asarray(op.rho_profile))
        density_formula = "Volume average of prescribed electron density"
    data.derived("plasma.electron_density_balance", "m^-3", n_balance, density_formula)
    data.derived("plasma.greenwald_density", "m^-3", cfg.Ip_MA * 1e20 / (np.pi * geo.minor_radius ** 2),
                 "Ip in MA / (πa²) × 10^20")
    ecrh = max(plasma.p_ecrh_MW, 0) * 1e6
    icrh = max(plasma.p_icrh_MW, 0) * 1e6
    for name, power, fe, fi in (("ecrh", ecrh, plasma.ecrh_f_e, 1 - plasma.ecrh_f_e),
                                ("icrh", icrh, plasma.icrh_f_e, plasma.icrh_f_i)):
        for kind, value in (("injected", power), ("electron_heat", power * fe), ("ion_heat", power * fi)):
            data.derived(f"power.{name}_{kind}", "W", value, "Solved auxiliary heating inputs")

    ev_conversion = 1e3 * physics.E_CHARGE
    e_energy = 1.5 * n_balance * op.Te_keV * ev_conversion * volume if op.Te_keV is not None else None
    i_energy = 1.5 * op.n_thermal_m3 * op.Ti_keV * ev_conversion * volume if op.feasible else None
    e_formula = "3/2 × balance ne × Te × V"
    i_formula = "3/2 × balance thermal fuel density × Ti × V"
    if prescribed and op.feasible:
        rho = np.asarray(op.rho_profile)
        e_energy = 1.5 * ev_conversion * volume * physics.profile_volume_average(
            np.asarray(op.ne_profile_m3) * op.Te_profile_keV, rho)
        i_energy = 1.5 * ev_conversion * volume * physics.profile_volume_average(
            np.asarray(op.n_fuel_profile_m3) * op.Ti_profile_keV, rho)
        e_formula = "3/2 × volume integral of prescribed ne × Te"
        i_formula = "3/2 × volume integral of thermal fuel density × prescribed Ti"
    e_loss = _divide(e_energy, op.tau_E_s)
    i_loss = _divide(i_energy, op.tau_Ei_s)
    fast_u = op.nb0_m3 * op.avg_fast_energy_keV * ev_conversion if op.feasible else None
    for id_, units, value, formula in (
        ("energy.electron_balance", "J", e_energy, e_formula),
        ("energy.ion_balance", "J", i_energy, i_formula),
        ("energy.fast_stored", "J", None if fast_u is None else fast_u * volume,
         "Balance nb × useful-power-weighted mean fast energy × V"),
        ("pressure.fast_reduced", "Pa", None if fast_u is None else (1 - cfg.fast_ion_mean_pitch2) * fast_u,
         "Reduced pressure assumption: (1 − mean pitch²) × fast-ion energy density"),
        ("power.electron_transport_loss", "W", e_loss, "Electron balance energy / solved electron confinement time"),
        ("power.ion_transport_loss", "W", i_loss, "Ion balance energy / solved ion confinement time"),
        ("balance.injected_power_residual", "W",
         op.P_NB_total_w - op.P_shine_w - op.P_orbit_loss_w - op.P_cx_loss_w - op.P_useful_w,
         "Injection minus shine-through, prompt loss, CX loss and useful birth power"),
        ("balance.confined_birth_power_residual", "W",
         op.P_useful_w - op.P_e_w - op.P_i_w - op.P_delayed_loss_w if op.feasible else None,
         "Useful birth power minus electron heat, ion heat and delayed loss"),
        ("balance.stationary_thermal_power_residual", "W",
         op.P_e_w + op.P_i_w + op.P_aux_e_w + op.P_aux_i_w + op.P_alpha_w - e_loss - i_loss
         if e_loss is not None and i_loss is not None else None,
         "Total heating minus e/i transport losses; e/i exchange cancels"),
    ):
        data.derived(id_, units, value, formula)

    flag, explanation = thermal_flag
    data.derived("fusion.nbi_gain", "1",
                 op.pf_total_w / op.P_NB_total_w if op.feasible and op.P_NB_total_w > 0 else None,
                 "OperatingPoint.pf_total_w / P_NB_total_w",
                 reason="Fusion gain requires a feasible point and nonzero injected NBI power."
                 if not op.feasible or op.P_NB_total_w <= 0 else None,
                 normalization="total fusion power / injected NBI power",
                 applicability=flag, applicability_reason=explanation)


def _current_results(data, op, current, cfg, by_line, area, surfaces=None):
    reason = op.infeasible_reason if not op.feasible else "No CurrentDrive was supplied for this solved snapshot."
    availability = "infeasible" if not op.feasible else "not_computed"
    component_power = np.asarray(data.quantities["component.nbi_injected"].values)
    for field, id_, units, axes in CURRENT_FIELDS:
        values = getattr(current, field) if current is not None else None
        if axes and values is not None:
            values = _optional(values)
        norm = ""
        status = None
        field_reason = reason if current is None else None
        if field in ("eta_cd", "eta_cd_per_beam"):
            norm = CURRENT_EFFICIENCY
            denominator = component_power if axes else component_power.sum()
            if current is not None and values is not None:
                status = np.where(denominator > 0, "available", "not_applicable")
                if np.any(denominator <= 0):
                    field_reason = "Current drive efficiency requires nonzero injected power."
        elif field in ("f_ni", "f_bs"):
            norm = "signed current / prescribed Ip"
        elif field == "n_line_m3":
            norm = "trapezoid integral of electron density over normalized radius"
        elif field == "shielding":
            norm = "Multiplier applied to signed unshielded fast-ion current, including where both currents are zero"
        elif field == "q0":
            norm = ("Axis q parameter supplied to the current model after its minimum floor; see effective_axis_q"
                    if surfaces is None else "Near-axis limit of the equilibrium safety factor")
        elif field == "q":
            norm = ("Prescribed-current model with cylindrical peaking and an estimated toroidal edge correction"
                    if surfaces is None else "Magnitude of equilibrium field-line safety factor")
        elif field == "nu_star_e":
            norm = "Electron collisionality evaluated with the assumed q profile and reduced geometry"
        elif field == "I_bs_A":
            norm = "authoritative integral on the internal edge-clustered quadrature grid"
        elif field == "j_bs":
            norm = "native output samples; their integral can differ from the authoritative bootstrap current"
        data.add(id_, units, values, f"CurrentDrive.{field}", grid_ids=axes, dimensions=axes,
                 availability=availability if current is None else None, reason=field_reason, sample_status=status,
                 normalization=norm, reference_frame=IP_FRAME if field.startswith(("I_", "j_", "eta_", "f_")) else "",
                 entities=("component.1",) if field == "beta_scatter" and data.grids["component"].shape[0] else (),
                 numerical=NumericalMetadata("edge-clustered trapezoid", settings=_freeze({"points": 4001}))
                 if field == "I_bs_A" and current is not None else None)
    if current is not None:
        rho = np.asarray(current.rho)
        assumed = (current.I_p_A * (1 + current.nu_j) * (1 - rho ** 2) ** current.nu_j / area
                   if surfaces is None else surfaces.current_density(rho))
        currents = _sum_groups(np.asarray(current.I_nb_per_beam_A), by_line)
        profiles = _sum_groups(np.asarray(current.j_nb_per_beam), by_line)
        weight = np.asarray(data.grids["current_rho"].measures[1].weights)
        unshielded_lines = _sum_groups(np.asarray(current.j_fast_per_beam).reshape(-1, rho.size), by_line)
        unshielded_total = np.sum(unshielded_lines, axis=0)
        profile_integrals = (
            ("bootstrap", float(np.asarray(current.j_bs) @ weight), current.I_bs_A),
            ("assumed_total", float(assumed @ weight), current.I_p_A),
        )
    else:
        profile_integrals = (("bootstrap", None, None), ("assumed_total", None, None))

    for name, integral, scalar in profile_integrals:
        prefix = f"current.{name}_profile"
        source = "Native samples integrated using the current_rho poloidal area weights"
        data.derived(f"{prefix}_integral", "A", integral, source, reference_frame=IP_FRAME,
                     availability=availability if current is None else None, reason=reason if current is None else None)
        residual = None if integral is None else integral - scalar
        comparison = ("authoritative edge-clustered bootstrap integral" if name == "bootstrap"
                      else "prescribed plasma current")
        data.derived(f"{prefix}_residual", "A", residual, f"Native profile integral minus {comparison}",
                     reference_frame=IP_FRAME, availability=availability if current is None else None,
                     reason=reason if current is None else None)
        relative = None if residual is None or scalar == 0 else residual / abs(scalar)
        data.derived(f"{prefix}_relative_residual", "1", relative,
                     f"Signed profile residual divided by the magnitude of the {comparison}",
                     availability=(availability if current is None else "not_applicable" if scalar == 0 else None),
                     reason=(reason if current is None else "The reference current is zero." if scalar == 0 else None))
    if current is not None:
        power = np.asarray(data.quantities["beamline.nbi_injected"].values)
        efficiency = _divide(currents * cfg.geometry.major_radius * current.n_line_m3 * 1e-20, power)
    for id_, units, axes, calculate, formula in (
        ("current.assumed_total_density", "A m^-2", ("current_rho",), lambda: assumed,
         "Prescribed Ip × (1+νj) × (1−ρ²)^νj / effective poloidal area" if surfaces is None else
         "Area derivative of equilibrium current enclosed by each contour"),
        ("current.non_inductive_density", "A m^-2", ("current_rho",),
         lambda: np.asarray(current.j_nb) + current.j_bs, "NBCD + bootstrap"),
        ("current.non_inductive", "A", (), lambda: current.I_nb_A + current.I_bs_A, "NBCD + bootstrap"),
        ("current.unshielded_density", "A m^-2", ("current_rho",), lambda: unshielded_total,
         "Sum of signed fast-ion current profiles before electron shielding"),
        ("current.unshielded_current", "A", (), lambda: unshielded_total @ weight,
         "Native-grid integral of total unshielded fast-ion current density"),
        ("beamline.unshielded_current_density", "A m^-2", ("beamline", "current_rho"), lambda: unshielded_lines,
         "Sum of signed unshielded component current profiles by beamline"),
        ("beamline.unshielded_current", "A", ("beamline",), lambda: unshielded_lines @ weight,
         "Native-grid integrals of unshielded fast-ion current density by beamline"),
        ("current.effective_axis_q", "1", (), lambda: current.q[0],
         "Returned q at rho=0 after clamping the assumed current-profile exponent"),
        ("balance.current_residual", "A", (), lambda: current.I_p_A - current.I_nb_A - current.I_bs_A - current.I_ind_A,
         "Prescribed current minus NBCD, bootstrap and inductive remainder"),
        ("beamline.nbi_current", "A", ("beamline",), lambda: currents, "Sum of signed component currents"),
        ("beamline.nbi_current_density", "A m^-2", ("beamline", "current_rho"), lambda: profiles,
         "Sum of signed component current profiles"),
        ("beamline.nbi_efficiency", "10^20 A W^-1 m^-2", ("beamline",), lambda: efficiency, CURRENT_EFFICIENCY),
        ("plasma.greenwald_fraction", "1", (),
         lambda: _divide(current.n_line_m3, data.quantities["plasma.greenwald_density"].values),
         "Current diagnostic line-average density / Greenwald density"),
    ):
        efficiency_status = id_ == "beamline.nbi_efficiency" and current is not None
        field_reason = "Current drive efficiency requires nonzero injected power." if efficiency_status and np.any(
            power <= 0) else reason if current is None else None
        data.derived(id_, units, calculate() if current is not None else None, formula, grid_ids=axes, dimensions=axes,
                     reference_frame=IP_FRAME if units.startswith("A") or id_.endswith("efficiency") else "",
                     availability=availability if current is None else None, reason=field_reason,
                     sample_status=np.where(power > 0, "available", "not_applicable") if efficiency_status else None)


def _scan_result(scan):
    if scan is None:
        return None
    requested = scan["n_e_requested"] if "n_e_requested" in scan else scan["n_e"]
    grid = _axis("scan_density", np.asarray(requested).tolist(), "m^-3", "requested central electron density",
                 source="HotJassModel.density_scan.n_e_requested")
    feasible = tuple(bool(value) for value in scan["valid_mask"]) if "valid_mask" in scan else None
    if feasible is not None and len(feasible) != grid.shape[0]:
        raise ValueError("Scan feasibility mask must match the requested densities")
    data = _ResultData()
    data.grids[grid.id] = grid
    for field, values in scan.items():
        if field in ("n_e_requested", "valid_mask"):
            continue
        axes = (grid.id,)
        status = None
        if field in ("n_e_valid_min", "n_e_valid_max"):
            axes = ()
            values = np.asarray(values).item()
        elif field != "n_e" and feasible is not None:
            status = np.where(feasible, "available", "infeasible")
        derived = field in ("P_delayed", "P_lost_total")
        approximate = field in ("tau_S", "tau_IE", "Pi_e", "R", "Pr_th", "Pr_fast")
        data.add(f"scan.{field}", SCAN_UNITS.get(field, "unknown"), values,
                 f"{'HI-FNS scan power balance' if derived else 'HotJassModel.density_scan'}.{field}",
                 grid_ids=axes, sample_status=status,
                 normalization={"Q": "total fusion / injected NBI", "Pi_e": "diagnostic signed ion-to-electron exchange",
                                "tau_S": "capture-weighted diagnostic thermalization time"}.get(field, ""),
                 provenance="derived" if derived else "approximate" if approximate else "direct")
    return ScanResult(grid, feasible, MappingProxyType(data.quantities))


def _unavailable(data):
    radial = ("plasma_rho",)
    component_radial = ("component", "plasma_rho")
    for id_, units, dims, reason in (
        ("geometry.equilibrium_field", "T", ("R", "Z", "vector"),
         "The reduced solver uses prescribed geometry and no equilibrium mesh."),
        ("beam.neutral_ray_history", "unknown", ("component", "ray", "path"),
         "Per-ray interaction histories are not retained."),
        ("beam.attenuation_path", "1", ("component", "path"),
         "Chord attenuation previews are separate diagnostics."),
        ("beam.neutral_density_profile", "m^-3", component_radial,
         "The reduced model does not return beam-neutral densities."),
        ("beam.prompt_loss_profile", "m^-3 s^-1", component_radial,
         "Prompt loss is returned as an aggregate and survival weights."),
        ("beam.charge_exchange_source_profile", "m^-3 s^-1", component_radial,
         "The reduced result does not store a CX source profile."),
        ("plasma.background_neutral_density_profile", "m^-3", radial,
         "Neutral penetration profiles are separate diagnostics."),
        ("component.fast_ion_density_profile", "m^-3", component_radial,
         "The stored fast-ion density profile sums all components."),
        ("species.fast_ion_density_profile", "m^-3", ("species", "plasma_rho"),
         "The stored fast-ion density profile sums all species."),
        ("component.fast_ion_energy_density_profile", "J m^-3", component_radial,
         "Local component energy moments are not stored."),
        ("component.slowing_down_spectrum", "m^-3 keV^-1", ("component", "energy"),
         "The solver does not return the application’s slowing-down preview."),
        ("fast_ion.phase_space_distribution", "unknown", (),
         "The reduced solver does not return a phase-space distribution."),
        ("pressure.fast_parallel_profile", "Pa", radial, "A resolved fast-ion pressure tensor is not returned."),
        ("pressure.fast_perpendicular_profile", "Pa", radial, "A resolved fast-ion pressure tensor is not returned."),
        ("power.nbi_electron_heat_density", "W m^-3", radial, "Native radial electron heating is not stored."),
        ("power.nbi_ion_heat_density", "W m^-3", radial, "Native radial ion heating is not stored."),
        ("power.auxiliary_heat_density", "W m^-3", radial, "Auxiliary heating is prescribed as integrated powers."),
        ("power.alpha_heat_density", "W m^-3", radial, "Alpha heating is returned as an integrated power."),
        ("power.alpha_electron_heat", "W", (), "The solver returns only the total alpha heat."),
        ("power.alpha_ion_heat", "W", (), "The solver returns only the total alpha heat."),
        ("fusion.reaction_power_density", "W m^-3", ("reaction", "plasma_rho"),
         "Stored thermal and beam-target profiles combine D–T and D–D."),
        ("fusion.beam_beam_power_density", "W m^-3", radial, "Beam–beam fusion is an integrated estimate."),
        ("component.fusion_power_density", "W m^-3", component_radial,
         "Radial fusion powers are not retained by component."),
        ("neutron.source_density", "m^-3 s^-1", radial, "The solver returns integrated neutron rates."),
        ("neutron.energy_spectrum", "unknown", ("energy",), "No resolved neutron spectrum is calculated."),
        ("neutron.wall_load", "m^-2 s^-1", ("wall",), "No neutron transport is calculated by this backend."),
        ("current.bootstrap_fine_grid_density", "A m^-2", ("bootstrap_quadrature_rho",),
         "The internal bootstrap quadrature samples are not returned."),
        ("current.inductive_density", "A m^-2", ("current_rho",), "Only the integrated inductive remainder is diagnosed."),
    ):
        data.add(id_, units, None, "hotjass v0.9.0", provenance="unavailable", dimensions=dims, reason=reason)


def _kinetic_results(data, settings, solution, error):
    source = f"Sorokina & Ilgisonis (2012), HI-FNS narrow-orbit geometry {settings.geometry_mode}"
    if settings.source_mode == "analytic":
        data.add("rotation.kinetic.peaked_fraction", "1", settings.peaked_fraction, "Section 5 source share")
    else:
        source += ", HI-FNS Maxwellian extension with source mode " + settings.source_mode
    data.add("rotation.edge_electric_field", "V m^-1", settings.edge_er_V_m,
             "Kinetic radial field at the midplane edge", reference_frame="positive outward")
    if solution is None:
        data.derived("rotation.profile.midplane_toroidal_velocity", "m s^-1", None, source,
                     dimensions=("rotation_midplane_x",), reason=error)
        return
    grid = "rotation_midplane_x"
    sound = "Bulk Ti and Te" if settings.source_mode == "analytic" else "Source Ti and local Te"
    data.grids[grid] = _axis(grid, solution["x"], "1", "(R−R₀)/a at Z = 0, negative inboard", source=source)
    for name, key, units, frame in (
        ("midplane_toroidal_velocity", "vphi_m_s", "m s^-1", IP_FRAME),
        ("midplane_vertical_velocity", "vz_m_s", "m s^-1", "positive upward"),
        ("exb_toroidal_velocity", "exb_phi_m_s", "m s^-1", IP_FRAME),
        ("exb_vertical_velocity", "exb_z_m_s", "m s^-1", "positive upward"),
        ("trapped_pitch_fraction", "trapped_fraction", "1", "local isotropic source"),
        ("toroidal_mach_number", "mach", "1", IP_FRAME),
    ):
        mask = {}
        if key in ("vphi_m_s", "vz_m_s", "mach") and not all(solution["velocity_supported"]):
            mask = dict(sample_status=np.where(solution["velocity_supported"], "available", "not_applicable"),
                        reason="Zero source density or Ti, or a local response parameter ≥ 1.")
        data.derived("rotation.profile." + name, units, solution[key], source, grid_ids=(grid,),
                     reference_frame=frame, normalization=sound if key == "mach" else "", **mask)
    data.derived("rotation.profile.source_density_ratio", "1", solution["source_density"], source,
                 grid_ids=(grid,), normalization="Initial n₀ / nA, not the relaxed density")
    for key, units, meaning in (
        ("radial_field_V_m", "V m^-1", "Prescribed midplane Eᵣ, positive outward"),
        ("source_radius", "1", "Source coordinate " + solution["source_coordinate"]),
        ("safety_factor", "1", "Magnitude of field-line safety factor"),
        ("poloidal_field_T", "T", "Midplane poloidal field magnitude"),
        ("flux_factor", "1", "Poloidal flux correction H"),
        ("source_ti_keV", "keV", "Initial Maxwellian ion temperature"),
        ("local_thermal_speed_m_s", "m s^-1", "Local source thermal speed"),
        ("gradient_parameter", "1", "Absolute pressure-gradient drive divided by local vT"),
        ("density_parameter", "1", "Absolute density drive divided by local vT"),
        ("temperature_parameter", "1", "Absolute temperature drive divided by local vT"),
        ("field_parameter", "1", "Absolute field drive divided by local vT"),
    ):
        values = solution[key]
        data.derived("rotation.profile." + key, units, values, source, grid_ids=(grid,), normalization=meaning,
                     sample_status=np.where(np.isfinite(np.asarray(values, float)), "available", "not_applicable"))
    for key, values in solution["flux"].items():
        component, term = key.split("_")
        meaning = {"plus": "positive ions", "minus": "equal-mass negative partners",
                   "field": "half-sum", "gradient": "half-difference",
                   "density": "density-gradient part", "temperature": "temperature-gradient part",
                   "sum": "total particle flux", "difference": "current divided by e"}[term]
        data.derived("rotation.profile.flux_" + key, "1", values, source, grid_ids=(grid,),
                     reference_frame=IP_FRAME if component == "phi" else "positive upward",
                     normalization=meaning + ", normalized by nA vT(axis)",
                     sample_status=np.where(np.isfinite(np.asarray(values, float)), "available", "not_applicable"))
    surface = solution.get("surface_average")
    if surface is not None:
        grid = "rotation_kinetic_volume_radius"
        data.grids[grid] = _axis(grid, surface["rho_volume"], "1", "√(V / Vedge)", source=source)
        for key, name, units, frame in (
            ("prescribed_m_s", "surface_toroidal_velocity", "m s^-1", IP_FRAME),
            ("zero_field_m_s", "surface_velocity_zero_field", "m s^-1", IP_FRAME),
            ("pressure_field_m_s", "surface_velocity_pressure_balance", "m s^-1", IP_FRAME),
            ("parra_m_s", "surface_velocity_parra", "m s^-1", IP_FRAME),
            ("parra_field_m_s", "surface_velocity_parra_field", "m s^-1", IP_FRAME),
            ("prescribed_V_m", "surface_prescribed_field", "V m^-1", "positive outward"),
            ("pressure_V_m", "pressure_balance_field", "V m^-1", "positive outward"),
            ("parra_V_m", "parra_balance_field", "V m^-1", "positive outward"),
        ):
            if key in surface:
                values = surface[key]
                basis = source
                if key.startswith("parra"):
                    basis += ", Parra hollow branch on the solved Ti profile"
                data.derived("rotation.profile." + name, units, values, basis, grid_ids=(grid,),
                             reference_frame=frame,
                             sample_status=np.where(np.isfinite(np.asarray(values, float)), "available", "not_applicable"))
    for key, units, meaning in (
        ("q_axis", "1", "Kinetic axis safety factor"),
        ("plasma_current_A", "A", "Kinetic Ampère-loop current magnitude"),
        ("elongation", "1", "Kinetic elongation"),
        ("triangularity", "1", "Kinetic edge triangularity"),
        ("thermal_speed_m_s", "m s^-1", "On-axis source sqrt(2 Ti / mean fuel mass)"),
        ("response_parameter", "1", "Axis limit of |Eᵣ/(r/a)| q₀ R₀ / (κ a |B₀| vT)"),
        ("orbit_parameter", "1", "q₀ ρL / (κ a) at the thermal speed"),
    ):
        data.derived("rotation.kinetic." + key, units, solution[key], source, normalization=meaning)


def _rotation_results(data, model, point, settings, solution, error, *, parra):
    if isinstance(settings, KineticRotationSettings):
        _kinetic_results(data, settings, solution, error)
        return
    combined = parra and settings is not None
    parra = parra and not combined
    source = "Native 1D + Parra fixed-background superposition" if combined else "Parra et al. (2012), hollow intrinsic rotation scaling" if parra else "HI-FNS Native 1D local confined-birth torque"
    balance = isinstance(settings, MomentumBalanceSettings)
    reduced = balance and not hasattr(model, "equilibrium")
    if balance:
        source = "1D momentum balance with signed local confined-birth torque"
        if settings.extensions.slip_length_m:
            edge = solution["samples"][0]["edge_omega_rad_s"] if solution else None
            data.derived("rotation.edge_angular_velocity", "rad s^-1", edge, "Edge stress with finite slip",
                         reference_frame=IP_FRAME, reason=error or None)
        else:
            data.add("rotation.edge_angular_velocity", "rad s^-1", settings.edge_omega_rad_s,
                     "Prescribed edge rotation", reference_frame=IP_FRAME)
        info = solution["momentum_balance"] if solution else {}
        if settings.diffusivity_m2_s is None:
            data.add("rotation.confinement_ratio", "1", settings.tau_phi_over_tauEi, "Prescribed τφ / τE,i")
            data.derived("rotation.confinement_time", "s", info.get("tau_phi_s"), "Confinement ratio × solved τE,i",
                         reason=error or None)
            data.derived("rotation.momentum_diffusivity", "m^2 s^-1", info.get("diffusivity_m2_s"),
                         "Mean diffusivity inferred from the requested excess momentum",
                         reason=(error or "Zero drive leaves diffusivity undetermined.") if info.get("diffusivity_m2_s") is None else None)
        else:
            data.add("rotation.momentum_diffusivity", "m^2 s^-1", settings.diffusivity_m2_s, "Prescribed volume-mean χφ")
        if info:
            for key, field, unit in (
                ("effective_time", "effective_time_s", "s"),
                ("unit_diffusivity_time", "unit_diffusivity_time_s", "s"),
                ("thermal_inertia", "inertia_kg_m2", "kg m^2"),
                ("excess_angular_momentum", "excess_angular_momentum_kg_m2_s", "kg m^2 s^-1"),
            ):
                if key == "unit_diffusivity_time" and settings.extensions.active:
                    continue
                data.derived(f"rotation.{key}", unit, info[field], source,
                             reason="No resolvable net drive." if info[field] is None else None)
    elif settings is not None:
        if settings.edge_er_V_m is None:
            data.add("rotation.edge_angular_velocity", "rad s^-1", settings.edge_omega_rad_s, "Native 1D input",
                     reference_frame=IP_FRAME)
        else:
            data.add("rotation.edge_electric_field", "V m^-1", settings.edge_er_V_m, "Native 1D boundary input",
                     reference_frame="positive outward")
            edge = solution["samples"][0]["edge_omega_rad_s"] if solution is not None else None
            data.derived("rotation.edge_angular_velocity", "rad s^-1", edge, "Outboard edge main-ion force balance",
                         reference_frame=IP_FRAME, reason=error if edge is None else None)
        for key, unit, value in (
            ("momentum_diffusivity", "m^2 s^-1", settings.diffusivity_m2_s),
            ("momentum_pinch", "m s^-1", settings.pinch_m_s),
            ("poloidal_velocity", "m s^-1", settings.poloidal_velocity_m_s),
        ):
            data.add(f"rotation.{key}", unit, value, "Native 1D input")
    if solution is None:
        key, unit = ("velocity", "m s^-1") if parra else ("torque", "N m")
        data.add(f"rotation.{key}", unit, None, source, reason=error)
        return
    sample = solution["samples"][0]
    data.add("rotation.torque", "N m", 0.0 if parra else sample["total_thermal_torque_Nm"], source, reference_frame=IP_FRAME)
    psi = np.asarray(solution["psi_n_centres"])
    omega = np.asarray(sample["omega_rad_s"])
    profile_psi = np.r_[psi, 1]
    profile_omega = np.r_[omega, sample["edge_omega_rad_s"]]
    shear_psi = (psi[1:] + psi[:-1]) / 2
    coord = "Volume fraction ρ²" if reduced else "Normalized poloidal flux"
    grid = "rotation_volume_fraction" if reduced else "rotation_psi_n"
    shear_grid = "rotation_shear_volume_fraction" if reduced else "rotation_shear_psi_n"
    face_grid = grid + "_edges"
    for name, coords, definition in (
        (grid, profile_psi, coord + " at rotation profile samples"),
        (shear_grid, shear_psi, coord + " midway between shell centres"),
    ):
        data.grids[name] = _axis(name, coords, "1", definition, source=source)
    data.add("rotation.profile.angular_velocity", "rad s^-1", profile_omega, source,
             grid_ids=(grid,), reference_frame=IP_FRAME)
    velocity = rotation_velocity(model, profile_psi, profile_omega)
    data.derived("rotation.profile.theta_averaged_toroidal_velocity", "m s^-1", velocity, source,
                 grid_ids=(grid,), reference_frame=IP_FRAME,
                 normalization="Constant R0 times Ω" if reduced else "Uniform geometric poloidal angle about the magnetic axis")
    mach = toroidal_mach(model.plasma, point, velocity, rotation_radius(model, profile_psi))
    mach_source = "Toroidal velocity divided by the isothermal main-ion sound speed"
    data.derived("rotation.profile.toroidal_mach_number", "1", mach, mach_source,
                 grid_ids=(grid,), reference_frame=IP_FRAME)
    finite_mach = mach[np.isfinite(mach)]
    data.derived("rotation.peak_absolute_toroidal_mach_number", "1",
                 np.abs(finite_mach).max() if finite_mach.size else None, mach_source)
    data.derived("rotation.profile.omega_gradient", "rad s^-1", np.diff(omega) / np.diff(psi), source,
                 grid_ids=(shear_grid,))
    field = solution.get("radial_electric_field")
    if field is not None:
        for name in ("pressure", "toroidal_flow", "poloidal_flow", "total"):
            data.derived(f"rotation.profile.electric_field_{name}", "V m^-1", field[f"{name}_V_m"],
                         "Main-ion force balance at the outboard midplane",
                         grid_ids=(grid,), reference_frame="positive outward")
        data.derived("rotation.beam_torque_power", "W", field["beam_torque_power_W"],
                     "Sum of shell beam torque times angular velocity")
    if combined:
        mean_radius = theta_averaged_velocity(model.equilibrium, profile_psi, np.ones_like(profile_psi))
        for name in ("beam_response", "intrinsic"):
            data.derived(f"rotation.profile.{name}_toroidal_velocity", "m s^-1",
                         mean_radius * sample[f"{name}_omega_rad_s"], source,
                         grid_ids=(grid,), reference_frame=IP_FRAME,
                         normalization="Constant R0 times Ω" if reduced else "Uniform geometric poloidal angle about the magnetic axis")
    if parra:
        data.derived("rotation.velocity_axis", "m s^-1", float(model.equilibrium.axis[0] * omega[0]),
                     source, reference_frame=IP_FRAME)
        return
    data.grids[face_grid] = _axis(face_grid, solution["psi_n_edges"], "1",
                                               coord + " at rotation shell faces", source=source)
    if balance:
        data.derived("rotation.profile.outward_momentum_flux", "N m", sample["outward_face_momentum_flux_Nm"],
                     source, grid_ids=(face_grid,), reference_frame=IP_FRAME)
        if settings.extensions.active:
            for name, field, unit in (
                ("diffusive_flux", "outward_face_diffusive_momentum_flux_Nm", "N m"),
                ("convective_flux", "outward_face_convective_momentum_flux_Nm", "N m"),
                ("pinch_flux", "outward_face_pinch_momentum_flux_Nm", "N m"),
                ("enclosed_cx_braking", "enclosed_cx_braking_Nm", "N m"),
                ("enclosed_exit_torque", "enclosed_exit_torque_Nm", "N m"),
                ("outward_particle_rate", "outward_face_particle_rate_s", "s^-1"),
                ("face_diffusivity", "face_diffusivity_m2_s", "m^2 s^-1"),
                ("face_pinch", "face_pinch_m_s", "m s^-1"),
            ):
                data.derived(f"rotation.profile.{name}", unit, sample[field], source,
                             grid_ids=(face_grid,), reference_frame=IP_FRAME if unit == "N m" else "")
            shell_grid = grid + "_shells"
            data.grids[shell_grid] = _axis(shell_grid, psi, "1", coord + " at shell centres", source=source)
            data.derived("rotation.profile.shell_residual", "N m", solution["steady_shell_budget_residual_Nm"],
                         "NBI minus CX, exit losses and outward flux difference", grid_ids=(shell_grid,))
            for name in ("max_residual", "global_residual"):
                data.derived("rotation." + name, "N m", info[name + "_Nm"], source)
            for key, value in info["particle_rates"].items():
                data.derived("rotation.particles." + key[:-2], "s" if key.endswith("time_s") else "s^-1",
                             value, "Reduced steady thermal particle balance")
    for direction, values in cumulative_torque(solution).items():
        data.derived(f"rotation.profile.cumulative_torque_{direction}", "N m", values, source,
                     grid_ids=(face_grid,), reference_frame=IP_FRAME)


def _manual_rotation_results(data, plasma, op, volume, area, surfaces):
    source = "Prescribed mean times local Ti divided by thermal fuel mass-weighted Ti"
    try:
        profile = manual_rotation_profile(plasma, op)
    except ValueError as exc:
        data.derived("rotation.profile.toroidal_velocity", "m s^-1", None, source,
                     dimensions=("plasma_rho",), reason=str(exc), reference_frame=IP_FRAME)
        return
    grid = "plasma_rho"
    if grid not in data.grids:
        grid = "rotation_rho"
        data.grids[grid] = _radial_axis(grid, profile.rho, volume, area, "Flat 0D balance", surfaces)
    data.derived("rotation.mass_weighted_ion_temperature", "keV", profile.mean_ti_keV,
                 "Thermal fuel mass-weighted ion temperature for manual rotation")
    data.derived("rotation.velocity_axis", "m s^-1", profile.velocity_m_s[0], source,
                 reference_frame=IP_FRAME)
    data.derived("rotation.profile.toroidal_velocity", "m s^-1", profile.velocity_m_s, source,
                 grid_ids=(grid,), reference_frame=IP_FRAME, normalization="Thermal fuel mass mean = rotation.velocity")
    data.derived("rotation.profile.toroidal_mach_number", "1", profile.mach,
                 "Local toroidal velocity divided by the local isothermal main-ion sound speed",
                 grid_ids=(grid,), reference_frame=IP_FRAME)


def from_hotjass(model, op, *, current=None, scan=None, run_id=None, device=None, provenance=None,
                 prescribed_thermal=False, rotation_settings=None, rotation_profile=None, rotation_error="", parra_rotation=False):
    """Adapt a solved HotJassModel snapshot and OperatingPoint.

    Supply CurrentDrive and a scalar scan only if already evaluated for the
    same snapshot. The adapter checks array alignment. It cannot infer solve
    identity from CurrentDrive, so the caller owns that association.

    Example: from_hotjass(solved_model, point, current=cached_current, scan=scalar_scan).
    Quantities use stable identifiers, for example "power.confined_birth".
    The original hotjass field is recorded on each direct quantity.
    """
    surfaces = getattr(model, "current_surfaces", None)
    provider = getattr(model, "provider", None)
    cfg = model._tokamak_config()
    geo = cfg.geometry
    volume = geo.volume()
    area = volume / (2.0 * np.pi * geo.major_radius)
    delayed = bool(cfg.enable_orbit_loss and cfg.delayed_loss_factor > 0)
    components = tuple(model.beam_components())
    lines = tuple(Beamline(f"beamline.{i + 1}", i, beam.species.upper()) for i, beam in enumerate(model.beams))
    parts = tuple(
        BeamComponent(f"component.{j + 1}", lines[i].id, j, beam.species.upper(),
                      next((k for k in (1, 2, 3) if model.beams[i].beam_energy_keV / k == beam.beam_energy_keV),
                           None))
        for j, (i, beam) in enumerate(components)
    )
    component_lines = np.asarray([i for i, _ in components])
    by_line = tuple(component_lines == line.source_index for line in lines)
    data = _ResultData()
    for name, ids in (("beamline", [line.id for line in lines]), ("component", [part.id for part in parts]),
                      ("species", list(FUEL))):
        data.grids[name] = _axis(name, ids, "1", f"ordered {name} identifiers", "categorical")
    for name, rho, source in (
        ("plasma_rho", op.rho_profile, "OperatingPoint.rho_profile"),
        ("deposition_rho", op.deposition_rho, "OperatingPoint.deposition_rho"),
        ("current_rho", current.rho if current is not None else (), "CurrentDrive.rho"),
    ):
        if len(rho):
            data.grids[name] = _radial_axis(name, rho, volume, area, source, surfaces)
    if current is not None:
        expected = op.rho_profile if len(op.rho_profile) else op.deposition_rho
        if (not op.feasible or not len(expected) or not np.array_equal(current.rho, expected)
                or current.I_p_A != cfg.Ip_MA * 1e6
                or (surfaces is None and current.q0 != max(cfg.q0, 0.05))):
            raise ValueError("CurrentDrive does not align with this operating point, prescribed current and q0")

    dt_flag, dd_flag = (thermal_fit_applicability(op, cfg, reaction) for reaction in ("dt", "dd"))
    thermal_flag = next((flag for flag in (dt_flag, dd_flag) if flag[0] == "outside_range"),
                        ("not_assessed", None))
    fields = {
        "pf_thermal_w": dt_flag, "pf_dt_w": dt_flag if dt_flag[0] == "outside_range" else ("not_assessed", None),
        "pf_dd_thermal_w": dd_flag, "pf_dd_w": dd_flag if dd_flag[0] == "outside_range" else ("not_assessed", None),
        "pf_total_w": thermal_flag, "neutron_rate_thermal_s": thermal_flag, "neutron_rate_s": thermal_flag,
    }
    _operating_point(data, op, cfg, delayed, fields)
    if rotation_settings is not None or parra_rotation:
        data.quantities.pop("rotation.velocity", None)
        _rotation_results(data, model, op, rotation_settings, rotation_profile, rotation_error, parra=parra_rotation)
    elif op.feasible and cfg.rotation_model in ("manual", "momentum_balance"):
        data.derived("rotation.toroidal_mach_number", "1",
                     toroidal_mach(model.plasma, op, op.v_phi_m_s),
                     "Bulk toroidal velocity divided by the isothermal main-ion sound speed",
                     reference_frame=IP_FRAME)
        if cfg.rotation_model == "manual":
            _manual_rotation_results(data, model.plasma, op, volume, area, surfaces)
    _profiles(data, op, cfg, delayed, thermal_flag)
    _plasma_and_balance(data, op, cfg, model.plasma, volume, thermal_flag, surfaces,
                        prescribed=prescribed_thermal)
    _beam_balance(data, op, components, delayed, by_line)
    _current_results(data, op, current, cfg, by_line, area, surfaces)
    _unavailable(data)
    scan_result = _scan_result(scan)
    return ScientificResult(
        backend="hotjass" if provider is None else "beamplasma",
        backend_version=__version__ if provider is None else model.backend_version,
        fidelity=provider or "reduced_0.5D",
        run_kind="operating_point" if scan_result is None else "operating_point_with_density_scan",
        coupling=("prescribed_profiles_prescribed_geometry" if prescribed_thermal else
                  "stationary_power_balance_prescribed_geometry"), feasible=bool(op.feasible),
        infeasible_reason=op.infeasible_reason, applicability=thermal_flag[0], applicability_reason=thermal_flag[1],
        effective_inputs=_freeze({
            "plasma": asdict(model.plasma), "tokamak": asdict(cfg), "operating_density_m3": op.ne0_m3,
            **({"balance_1d": asdict(rotation_settings)} if isinstance(rotation_settings, MomentumBalanceSettings)
               else {"kinetic_rotation": asdict(rotation_settings)} if isinstance(rotation_settings, KineticRotationSettings)
               else {"native_rotation": asdict(rotation_settings)} if rotation_settings is not None else {}),
            "beamlines": [asdict(beam) for beam in model.beams],
            "beam_components": [asdict(beam) for _, beam in components],
        }),
        models=_freeze({
            "geometry": provider or "prescribed_elliptical_geometry",
            **({"slowing_down_contract": "hotjass_0.9.0"} if provider else {}),
            **({"scan_geometry": "reduced_0.5D"} if scan_result is not None and provider else {}),
            "plasma": ("prescribed_1D" if prescribed_thermal else
                       "profile_corrected_0D" if cfg.profile_averaging else "flat_0D"),
            "electron_confinement": cfg.tau_Ee_mode, "ion_confinement": cfg.tau_Ei_mode,
            "stopping_by_component": {part.id: beam.shine_through_model for part, (_, beam) in zip(parts, components)},
            "prompt_orbit": cfg.orbit_model if cfg.enable_orbit_loss else "off",
            "orbit_loss_deposition": cfg.orbit_loss_deposition, "delayed_orbit": "pitch_scattering" if delayed else "off",
            "charge_exchange": cfg.cx_model,
            "rotation": ("kinetic" if isinstance(rotation_settings, KineticRotationSettings) else
                         rotation_settings.mode if isinstance(rotation_settings, MomentumBalanceSettings) else
                         "native_1d_parra" if parra_rotation and rotation_settings is not None else
                         "parra_intrinsic" if parra_rotation else
                         "native_1d" if rotation_settings is not None else cfg.rotation_model),
            "alpha_feedback": cfg.enable_alpha_heating, "electron_ion_exchange": cfg.enable_equipartition,
            "beam_beam_fusion": cfg.enable_beam_beam, "fusion_cm_energy_correction": cfg.cm_energy_correction,
            "fast_ion": "local_slowing_down",
            "current": (None if current is None else "cordey_sauter_equilibrium" if provider else
                        "cordey_sauter_assumed_current"),
        }),
        numerical=NumericalMetadata(
            ("hotjass stationary balance with reduced geometry" if provider is None else
             "BeamPlasma prescribed thermal profiles with reduced loss models" if prescribed_thermal else
             "BeamPlasma stationary balance with prescribed equilibrium and reduced loss models"),
            settings=_freeze({"profile_points": len(op.rho_profile), "deposition_points": len(op.deposition_rho)}),
            residual_quantity_ids=tuple(key for key in data.quantities if key.startswith("balance.")),
        ),
        grids=MappingProxyType(data.grids), quantities=MappingProxyType(data.quantities),
        beamlines=lines, beam_components=parts, scan=scan_result, run_id=run_id, device=device,
        provenance=_freeze(dict(provenance or {})),
    )
