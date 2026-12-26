"""Build rotation profiles from a solved desktop operating point."""

import copy
from dataclasses import dataclass

import numpy as np
from scipy.constants import elementary_charge
from scipy.interpolate import PchipInterpolator
from hotjass import physics

from rotation_kinetic import KineticProfiles, KineticRotationSettings, collisionless_midplane
from rotation_extensions import BalanceExtensions, BalanceInputs
from rotation_transport import solve_momentum_balance, solve_rotation


@dataclass(frozen=True)
class NativeRotationSettings:
    diffusivity_m2_s: float = 1.0
    pinch_m_s: float = 0.0
    edge_omega_rad_s: float = 0.0
    edge_er_V_m: float | None = None
    poloidal_velocity_m_s: float = 0.0


@dataclass(frozen=True)
class MomentumBalanceSettings:
    """Choose one closure for the volume-mean momentum diffusivity."""
    tau_phi_over_tauEi: float | None = 1.0
    diffusivity_m2_s: float | None = None
    edge_omega_rad_s: float = 0.0
    extensions: BalanceExtensions = BalanceExtensions()

    def __post_init__(self):
        if isinstance(self.extensions, dict):
            object.__setattr__(self, "extensions", BalanceExtensions(**self.extensions))
        if not isinstance(self.extensions, BalanceExtensions):
            raise ValueError("Invalid momentum transport settings.")
        if self.extensions.slip_length_m and self.edge_omega_rad_s:
            raise ValueError("Slip determines the edge rotation. Set prescribed rotation to zero.")
        if (self.tau_phi_over_tauEi is None) == (self.diffusivity_m2_s is None):
            raise ValueError("Select either a confinement ratio or an explicit momentum diffusivity.")
        for value in (self.tau_phi_over_tauEi, self.diffusivity_m2_s, self.edge_omega_rad_s):
            if value is not None and (type(value) not in (int, float) or not np.isfinite(value)):
                raise ValueError("Momentum balance inputs must be finite numbers.")
        if self.edge_omega_rad_s is None or any(v is not None and v <= 0 for v in
                                                (self.tau_phi_over_tauEi, self.diffusivity_m2_s)):
            raise ValueError("Specify an edge rotation and a positive confinement ratio or diffusivity.")

    @property
    def mode(self):
        return "balance_1d_tau" if self.diffusivity_m2_s is None else "balance_1d_chi"


def reduced_rotation_geometry(major_radius, minor_radius, elongation, volume, rho):
    """Self-similar ellipses at constant lever arm R0, x = V/Vtot = rho²."""
    x = np.square(rho)
    # <|grad x|²> = 2 x (1 + kappa^-2) / a². By coarea, the
    # diffusive face metric is Vtot R0² times this surface average.
    factor = volume * major_radius**2
    diffusion = factor * 2 * x * (1 + elongation**-2) / minor_radius**2
    theta = np.arange(128) * (2 * np.pi / 128)
    gradient = np.hypot(np.cos(theta), np.sin(theta) / elongation).mean()
    return {
        "id": "reduced_0.5D",
        "psi_n_edges": x.tolist(),
        "shell_volume_m3": (volume * np.diff(x)).tolist(),
        "shell_mean_R2_m2": [major_radius**2] * (len(x) - 1),
        "face_diffusion_geometry_m3": diffusion.tolist(),
        "face_advection_geometry_m4": (factor * 2 * np.sqrt(x) * gradient / minor_radius).tolist(),
    }


def rotation_radius(model, psi):
    rho = np.sqrt(psi)
    return model.volume_radius(rho) if hasattr(model, "equilibrium") else rho


def rotation_velocity(model, psi, omega):
    if hasattr(model, "equilibrium"):
        return theta_averaged_velocity(model.equilibrium, psi, omega)
    return model.plasma.major_radius * np.asarray(omega)


def _signed_flux_span(equilibrium):
    mid_r, mid_z = (axis[0] for axis in equilibrium.surface(0.5))
    span = float(equilibrium.psi(mid_r, mid_z) - equilibrium.psi(*equilibrium.axis)) / 0.25
    if not np.isfinite(span) or span == 0:
        raise ValueError("Normalized poloidal flux is unavailable for rotation.")
    return span


def _outboard_radius(equilibrium, rho):
    radius, height = equilibrium.surface(rho)
    offset = height - equilibrium.axis[1]
    left = np.flatnonzero((offset[:-1] <= 0) & (offset[1:] > 0) |
                          (offset[:-1] > 0) & (offset[1:] <= 0))
    if not len(left):
        raise ValueError("No outboard midplane crossing for radial force balance.")
    crossing = radius[left] - offset[left] * np.diff(radius)[left] / np.diff(offset)[left]
    return crossing.max()


def _force_balance_terms(model, point, psi, poloidal_velocity):
    """Main-ion normal force balance at the outboard magnetic midplane."""
    equilibrium = model.equilibrium
    rho = np.sqrt(psi)
    radius = np.asarray([_outboard_radius(equilibrium, r) for r in rho])
    br, bt, bz = equilibrium.field_at_rho(radius, np.full_like(radius, equilibrium.axis[1]), rho)
    span = _signed_flux_span(equilibrium)
    bp = np.hypot(br, bz)
    grad_psi = radius * bp / abs(span)
    # Ω is positive along Ip. The outward normal follows the increasing normalized flux.
    omega_factor = -model.plasma.ip_sign * np.sign(span) * radius * bp
    pressure = np.zeros_like(psi)
    if len(point.rho_profile) > 1:
        volume_rho = model.volume_radius(model.trace.edges)
        profile_psi = np.interp(point.rho_profile, volume_rho, model.trace.edges)**2
        density = np.asarray(point.n_fuel_profile_m3)
        ion_pressure_over_e = density * np.asarray(point.Ti_profile_keV) * 1000.0
        # At the LCFS model density can vanish. Use the last shell centre for dp/(e n dψₙ).
        evaluation_psi = np.minimum(psi, psi[-2])
        local_density = np.interp(evaluation_psi, profile_psi, density)
        gradient = PchipInterpolator(profile_psi, ion_pressure_over_e).derivative()(evaluation_psi)
        pressure = np.divide(gradient, local_density, out=np.full_like(psi, np.nan), where=local_density > 0)
        pressure *= grad_psi
    # Positive vθ is along eφ × n in the geometric toroidal convention.
    return {
        "psi_n": psi.tolist(), "pressure_V_m": pressure.tolist(),
        "poloidal_flow_V_m": (-poloidal_velocity * bt).tolist(),
        "toroidal_coefficient_V_s_m": omega_factor.tolist(),
    }


def _update_electric_field(solution):
    terms = solution.get("radial_electric_field")
    if not terms:
        return
    row = solution["samples"][0]
    omega = np.r_[row["omega_rad_s"], row["edge_omega_rad_s"]]
    toroidal = np.asarray(terms["toroidal_coefficient_V_s_m"]) * omega
    total = toroidal + terms["pressure_V_m"] + terms["poloidal_flow_V_m"]
    terms["toroidal_flow_V_m"] = toroidal.tolist()
    terms["total_V_m"] = total.tolist()
    # The signed mechanical work rate of the beam torque is a diagnostic.
    terms["beam_torque_power_W"] = float(np.dot(row["shell_thermal_torque_Nm"], omega[:-1]))


def _surface_metrics(equilibrium, rho, flux_span):
    radius, height = equilibrium.surface(rho, n_points=256)
    # Integrate 2π R³ over the enclosed poloidal area by Green's theorem.
    # Three-point Gauss quadrature integrates R⁴ exactly on each line segment.
    dr, dz = np.diff(radius), np.diff(height)
    gauss = np.array([-.7745966692414834, 0, .7745966692414834])
    weights = np.array([5, 8, 5]) / 18
    sample_radius = radius[:-1, None] + dr[:, None] * (1 + gauss) / 2
    moment = abs((np.pi / 2) * np.dot(dz, sample_radius**4 @ weights))
    face_radius = (radius[:-1] + radius[1:]) / 2
    face_height = (height[:-1] + height[1:]) / 2
    metric = 2 * np.pi * face_radius**3 * np.hypot(dr, dz)
    br, _, bz = equilibrium.field_at_rho(face_radius, face_height, np.full_like(face_radius, rho))
    gradient = face_radius * np.hypot(br, bz) / flux_span
    return moment, np.dot(metric, gradient), metric.sum()


def geometry(model):
    """Use nested resolved contours and their poloidal field for face factors."""
    equilibrium = model.equilibrium
    rho = model.trace.edges
    psi = rho**2
    volume = model.plasma_volume() * model.volume_radius(rho)**2
    span = abs(_signed_flux_span(equilibrium))
    metrics = np.array([(0.0, 0.0, 0.0), *(_surface_metrics(equilibrium, r, span) for r in rho[1:])])
    shell_volume = np.diff(volume)
    shell_r2 = np.diff(metrics[:, 0]) / shell_volume
    if not np.isfinite(metrics).all() or np.any(shell_volume <= 0) or np.any(shell_r2 <= 0):
        raise ValueError("The equilibrium does not supply finite nested rotation surfaces.")
    return {
        "id": model.provider,
        "psi_n_edges": psi.tolist(),
        "shell_volume_m3": shell_volume.tolist(),
        "shell_mean_R2_m2": shell_r2.tolist(),
        "face_diffusion_geometry_m3": metrics[:, 1].tolist(),
        "face_advection_geometry_m4": metrics[:, 2].tolist(),
    }


def _main_ion_mass(plasma):
    masses = [physics.beam_mass_kg(species) for species in "HDT"]
    fractions = [plasma.hydrogen_fraction, plasma.deuterium_fraction, plasma.tritium_fraction]
    return np.average(masses, weights=fractions)


def toroidal_mach(plasma, point, velocity_m_s, volume_rho=None):
    """Signed vφ / c_s for the isothermal electron and main-ion sound speed."""
    te, ti = point.Te_keV, point.Ti_keV
    if volume_rho is not None and len(point.rho_profile):
        te = np.interp(volume_rho, point.rho_profile, point.Te_profile_keV)
        ti = np.interp(volume_rho, point.rho_profile, point.Ti_profile_keV)
    speed_squared = (te + ti) * (1000 * elementary_charge / _main_ion_mass(plasma))
    valid = np.isfinite(speed_squared) & (speed_squared > 0)
    sound_speed = np.sqrt(np.where(valid, speed_squared, np.nan))
    return np.asarray(velocity_m_s) / sound_speed


@dataclass(frozen=True)
class ManualRotationProfile:
    rho: np.ndarray
    velocity_m_s: np.ndarray
    mach: np.ndarray
    mean_ti_keV: float


def manual_rotation_profile(plasma, point):
    """Scale Ti to the signed thermal-fuel mass mean on the volume-radius grid.

    The H/D/T fractions are radially constant. n_fuel already excludes fast
    ions. Use the same nodal volume quadrature as the thermal balance.
    """
    if not point.feasible:
        raise ValueError("Manual rotation requires a feasible operating point.")
    mean = float(point.v_phi_m_s)
    if not np.isfinite(mean):
        raise ValueError("The prescribed mean toroidal velocity must be finite.")
    if len(point.rho_profile):
        rho = np.asarray(point.rho_profile, dtype=float)
        ti = np.asarray(point.Ti_profile_keV, dtype=float)
        density = np.asarray(point.n_fuel_profile_m3, dtype=float)
        if (rho.ndim != 1 or len(rho) < 2 or ti.shape != rho.shape or density.shape != rho.shape
                or rho[0] != 0 or rho[-1] != 1 or not np.all(np.diff(rho) > 0)
                or not np.isfinite(ti).all() or not np.isfinite(density).all()
                or np.any(ti < 0) or np.any(density < 0)):
            raise ValueError("Manual rotation needs aligned, nonnegative thermal profiles from axis to edge.")
        mass_density = density * _main_ion_mass(plasma)
        mass = physics.profile_volume_average(mass_density, rho)
        if not np.isfinite(mass) or mass <= 0:
            raise ValueError("Manual rotation requires positive thermal fuel mass.")
        mean_ti = physics.profile_volume_average(mass_density * ti, rho) / mass
    elif not plasma.profile_averaging:
        # The 0D balance has flat temperatures and no plasma profile grid.
        rho = np.array([0., 1.])
        mean_ti = point.Ti_keV
        ti = np.full_like(rho, mean_ti)
    else:
        raise ValueError("Manual rotation needs the solved ion temperature and thermal fuel profiles.")
    if not np.isfinite(mean_ti) or mean_ti < 0 or (mean_ti == 0 and mean != 0):
        raise ValueError("A nonzero manual velocity requires positive mass-weighted ion temperature.")
    velocity = mean * (ti / mean_ti) if mean else np.zeros_like(rho)
    return ManualRotationProfile(rho, velocity, toroidal_mach(plasma, point, velocity, rho), mean_ti)


def _background(model, point, psi):
    rho = rotation_radius(model, (psi[:-1] + psi[1:]) / 2)
    mean_mass = _main_ion_mass(model.plasma)
    density = np.asarray(point.n_fuel_profile_m3) * mean_mass
    profiles = {
        "electron_density_m3": (point.ne_profile_m3, point.ne0_m3),
        "electron_temperature_keV": (point.Te_profile_keV, point.Te_keV),
        "ion_temperature_keV": (point.Ti_profile_keV, point.Ti_keV),
        "thermal_ion_mass_density_kg_m3": (density if len(point.rho_profile) else [], point.n_thermal_m3 * mean_mass),
    }
    background = {
        key: (np.interp(rho, point.rho_profile, values) if len(values) else np.full_like(rho, bulk)).tolist()
        for key, (values, bulk) in profiles.items()
    }
    mass_density = np.asarray(background["thermal_ion_mass_density_kg_m3"])
    invalid = np.flatnonzero(~np.isfinite(mass_density) | (mass_density <= 0))
    if invalid.size:
        raise ValueError(
            f"The operating point gives no positive thermal-ion mass density in {invalid.size} "
            f"rotation shell(s), starting at volume radius ρ={rho[invalid[0]]:.3f}. "
            "Try increasing central electron density while keeping the beam power fixed."
        )
    return background


def _beam_sources(model, point, psi, *, convection=False):
    """Allocate the signed injected angular momentum of confined births locally."""
    radial = np.asarray(point.deposition_rho)
    births = np.asarray(point.beam_birth_profiles_m3s)
    components = tuple(model.beam_components())
    edges = rotation_radius(model, psi)
    metadata, sources = [], {}
    surviving = np.zeros(len(psi) - 1)
    for i, (line, beam) in enumerate(components):
        identifier = f"nbi{line + 1}.component{i + 1}"
        metadata.append(dict(id=identifier, beamline_id=f"nbi{line + 1}", species=beam.species,
                             direction="co" if beam.co_current else "counter", energy_keV=beam.beam_energy_keV))
        torque = np.zeros(len(psi) - 1)
        if beam.power_MW > 0 and point.P_useful_w > 0:
            if (births.shape != (len(components), len(radial)) or len(radial) < 2
                    or radial[0] != 0 or radial[-1] != 1 or not np.all(np.diff(radial) > 0)):
                raise ValueError("The operating point did not return a usable beam birth profile.")
            rate = 2 * model.plasma_volume() * radial * births[i]
            enclosed = np.r_[0, np.cumsum((rate[:-1] + rate[1:]) * np.diff(radial) / 2)]
            birth_rate = np.diff(np.interp(edges, radial, enclosed))
            if convection:
                # Use the particle ledger for the rate. The radial birth profile
                # supplies only the shape, even for a beam with zero tangency.
                supply = (beam.power_MW * 1e6 / (beam.beam_energy_keV * 1e3 * physics.E_CHARGE)
                          * point.f_capture[i] * (1 - point.f_orbit_loss[i])
                          * (1 - point.cx_f_particle[i]))
                if len(point.f_delayed_loss_N):
                    supply *= 1 - point.f_delayed_loss_N[i]
                if supply > 0:
                    if birth_rate.sum() <= 0:
                        raise ValueError("Confined beam particles have no radial deposition profile.")
                    surviving += supply * birth_rate / birth_rate.sum()
            angular_momentum = (physics.beam_mass_kg(beam.species) * physics.beam_velocity(beam.beam_energy_keV, beam.species)
                                * (model.plasma.major_radius if beam.tangent_R_m is None else beam.tangent_R_m) * np.cos(np.radians(beam.vertical_angle_deg)))
            torque = birth_rate * angular_momentum * (1 if beam.co_current else -1)
        sources[identifier] = dict(injected_power_MW=beam.power_MW, thermal_torque_Nm=torque.tolist())
    return metadata, sources, surviving


def solve_operating_point_rotation(model, point, settings, *, particle_confinement_multiplier=2.0):
    if not point.feasible:
        raise ValueError("Rotation requires a feasible operating point.")
    if isinstance(settings, KineticRotationSettings):
        p = model.plasma
        profiles = None
        if settings.source_mode != "analytic":
            if not p.profile_averaging:
                raise ValueError("Enable profile averaging for the kinetic profile controls.")
            profiles = KineticProfiles(point.rho_profile, point.n_fuel_profile_m3, point.Ti_profile_keV)
        # Stage 5 diagnostic only. Evaluate the Parra scaling on the same thermal
        # background, independent of the selected kinetic source control.
        parra = None
        if p.plasma_current and len(point.rho_profile):
            parra = (point.rho_profile, _parra_velocity(p, np.asarray(point.Ti_profile_keV)))
        solution = collisionless_midplane(
            parra_profile=parra,
            major_radius_m=p.major_radius, minor_radius_m=p.minor_radius, field_T=p.toroidal_field,
            bt_sign=p.bt_sign, q=p.q0, edge_er_V_m=settings.edge_er_V_m,
            ti_keV=point.Ti_keV, ion_mass_kg=_main_ion_mass(p), peaked_fraction=settings.peaked_fraction,
            source_mode=settings.source_mode, profiles=profiles, geometry_mode=settings.geometry_mode,
            elongation=p.elongation, triangularity=p.triangularity, plasma_current_A=p.plasma_current,
            er_interior_V_m=settings.er_interior_V_m,
            source_coordinate="volume" if profiles is not None and settings.geometry_mode == "mapped_current" else "minor")
        velocity = np.asarray(solution["vphi_m_s"], dtype=float)
        if profiles is None:
            mach = toroidal_mach(p, point, velocity)
        else:
            te = np.interp(solution["source_radius"], point.rho_profile, point.Te_profile_keV)
            cs2 = (te + solution["source_ti_keV"])*1e3*elementary_charge/_main_ion_mass(p)
            mach = velocity / np.sqrt(np.where(cs2 > 0, cs2, np.nan))
        solution["mach"] = [float(v) if np.isfinite(v) else None for v in mach]
        return solution
    balance = isinstance(settings, MomentumBalanceSettings)
    resolved = hasattr(model, "equilibrium")
    if resolved:
        grid = geometry(model)
    elif balance:
        p = model.plasma
        rho = point.rho_profile if len(point.rho_profile) else np.linspace(0., 1., 121)
        grid = reduced_rotation_geometry(p.major_radius, p.minor_radius, p.elongation, model.plasma_volume(), rho)
    else:
        raise ValueError("Select Analytical Miller or Calculated 2D for Native 1D rotation.")
    psi = np.asarray(grid["psi_n_edges"])
    edge = settings.edge_omega_rad_s
    fields, field_error = None, ""
    if resolved:
        try:
            profile_psi = np.r_[(psi[:-1] + psi[1:]) / 2.0, 1.0]
            fields = _force_balance_terms(model, point, profile_psi, 0.0 if balance else settings.poloidal_velocity_m_s)
            if not all(np.isfinite(values).all() for values in fields.values()):
                raise ValueError("The pressure or magnetic geometry is undefined on the force-balance grid.")
            if not balance and settings.edge_er_V_m is not None:
                factor = fields["toroidal_coefficient_V_s_m"][-1]
                if abs(factor) < 1e-9:
                    raise ValueError("The outboard edge poloidal field is too small to infer rotation.")
                edge = (settings.edge_er_V_m - fields["pressure_V_m"][-1] -
                        fields["poloidal_flow_V_m"][-1]) / factor
        except (ValueError, ArithmeticError) as exc:
            if not balance and settings.edge_er_V_m is not None:
                raise ValueError(f"Electric-field boundary unavailable: {exc}") from exc
            fields, field_error = None, str(exc)
    convection = balance and settings.extensions.particle_convection
    beams, sources, surviving = _beam_sources(model, point, psi, convection=convection)
    case = {
        "format": "hi-fns-rotation-case",
        "schema_version": 1,
        "case_id": "desktop-operating-point",
        "provenance": {
            "kind": "design",
            "background_source": "HI-FNS solved thermal profiles on " + grid["id"],
            "torque_source": "Reduced local confined-birth torque",
        },
        "equilibrium": grid,
        "beam_components": beams,
        "transport": {
            "face_diffusivity_m2_s": [1.0 if settings.diffusivity_m2_s is None else settings.diffusivity_m2_s] * len(psi),
            "face_pinch_m_s": [0.0 if balance else settings.pinch_m_s] * len(psi),
        },
        "initial_omega_rad_s": [0.0] * (len(psi) - 1),
        "torque_interpolation": "previous",
        "samples": [dict(time_s=0.0, background=_background(model, point, psi), beam_sources=sources,
                         edge_omega_rad_s=edge)],
    }
    from jsonschema.exceptions import ValidationError

    try:
        if balance:
            ratio = settings.tau_phi_over_tauEi
            tau = None if ratio is None else float(point.tau_Ei_s * ratio)
            inputs = None
            if settings.extensions.active:
                mass = _main_ion_mass(model.plasma)
                edge_density = point.n_fuel_profile_m3[-1] if len(point.rho_profile) else point.n_thermal_m3
                inputs = BalanceInputs(
                    model.plasma.major_radius, model.plasma.minor_radius, mass,
                    particle_time_s=particle_confinement_multiplier * point.tau_E_s if convection else None,
                    beam_births_s=surviving, edge_mass_density_kg_m3=mass * edge_density if edge_density > 0 else None,
                )
            solution = solve_momentum_balance(case, tau_phi_s=tau, extensions=settings.extensions, inputs=inputs)
            solution["momentum_balance"]["coordinate"] = "psi_n" if resolved else "volume_fraction"
        else:
            solution = solve_rotation(case)
    except ValidationError as exc:
        raise ValueError(f"Native rotation input {exc.json_path}: {exc.message}") from exc

    if fields is not None:
        solution["radial_electric_field"] = fields
        _update_electric_field(solution)
    elif field_error:
        solution["radial_electric_field_error"] = field_error
    return solution


def project_velocity(equilibrium, solution, radius, height):
    """Project the solved angular rotation onto R–Z and return signed v_phi."""
    sample = solution["samples"][0]
    rho = equilibrium.rho(radius, height)
    omega = np.interp(rho**2, [*solution["psi_n_centres"], 1],
                      [*sample["omega_rad_s"], sample["edge_omega_rad_s"]])
    return np.ma.masked_invalid(radius * omega)


def theta_averaged_velocity(equilibrium, psi_n, omega):
    """Average RΩ uniformly in geometric poloidal angle about the magnetic axis."""
    axis_r, axis_z = equilibrium.axis
    mean_radius = []
    for psi in psi_n:
        if psi == 0:
            mean_radius.append(axis_r)
            continue
        r, z = equilibrium.surface(np.sqrt(psi), n_points=256)
        theta = np.arctan2(z - axis_z, r - axis_r)
        dtheta = np.abs(np.diff(np.unwrap(theta)))
        mean_radius.append(np.average((r[1:] + r[:-1]) / 2, weights=dtheta))
    return np.asarray(omega) * mean_radius


def cumulative_torque(solution):
    """Cumulative local torque per injection direction and in total."""
    sample = solution["samples"][0]
    net = np.asarray(sample["shell_thermal_torque_Nm"])
    groups = {"co": np.zeros_like(net), "counter": np.zeros_like(net), "net": net}
    for beam in solution["beam_components"]:
        groups[beam["direction"]] += sample["beam_sources"][beam["id"]]["thermal_torque_Nm"]
    return {key: np.r_[0, np.cumsum(torque)] for key, torque in groups.items()}


PARRA_COEFFICIENT = 18_000.0  # m/s · MA / keV, fit for hollow profiles


def solve_parra_rotation(model, point):
    """Extend the Parra core difference scaling locally with a zero edge reference."""
    if any(beam.power_MW > 0 for beam in model.beams):
        raise ValueError("Set both NBI powers to zero for Parra intrinsic rotation.")
    if not point.feasible:
        raise ValueError("Rotation requires a feasible operating point.")
    if not hasattr(model, "equilibrium"):
        raise ValueError("Select Analytical Miller or Calculated 2D for Parra intrinsic rotation.")
    edges = model.trace.edges**2
    psi = np.r_[0.0, (edges[1:] + edges[:-1]) / 2, 1.0]
    omega, ti = _parra_profile(model, point, psi)
    return {
        "psi_n_centres": psi[:-1].tolist(),
        "samples": [{
            "omega_rad_s": omega[:-1].tolist(),
            "edge_omega_rad_s": 0.0,
            "ion_temperature_keV": ti.tolist(),
        }],
    }


def _parra_velocity(plasma, ti):
    current_ma = abs(plasma.plasma_current) / 1e6
    if not np.isfinite(current_ma) or current_ma <= 0:
        raise ValueError("Parra intrinsic rotation requires a nonzero plasma current.")
    # Hollow branch in the positive co-current convention.
    return -PARRA_COEFFICIENT * (ti - ti[-1]) / current_ma


def _parra_profile(model, point, psi):
    rho = model.volume_radius(np.sqrt(psi))
    if len(point.Ti_profile_keV):
        ti = np.interp(rho, point.rho_profile, point.Ti_profile_keV)
    else:
        ti = np.full_like(psi, point.Ti_keV)
    velocity = _parra_velocity(model.plasma, ti)
    mean_radius = theta_averaged_velocity(model.equilibrium, psi, np.ones_like(psi))
    return velocity / mean_radius, ti


def _add_intrinsic_offset(solution, offsets):
    for sample, intrinsic in zip(solution["samples"], offsets):
        response = np.r_[sample["omega_rad_s"], sample["edge_omega_rad_s"]]
        sample["omega_rad_s"] = (response[:-1] + intrinsic).tolist()
        for key in ("shell_angular_momentum_kg_m2_s", "total_angular_momentum_kg_m2_s",
                    "outward_face_momentum_flux_Nm"):
            sample[f"beam_response_{key}"] = sample.pop(key)
        sample["beam_response_omega_rad_s"] = response.tolist()
        sample["intrinsic_omega_rad_s"] = np.r_[intrinsic, 0.0].tolist()
    if solution["mode"] == "steady":
        solution["beam_response_steady_shell_budget_residual_Nm"] = solution.pop("steady_shell_budget_residual_Nm")
    else:
        solution["beam_response_intervals"] = solution.pop("intervals")
    solution["provenance"] = dict(solution["provenance"],
                                  rotation_model="Native 1D with a Parra intrinsic offset on the same background")
    return solution


def solve_combined_rotation(model, point, settings):
    """Superpose the zero-edge intrinsic offset and the steady Native 1D response."""
    solution = solve_operating_point_rotation(model, point, settings)
    psi = np.r_[solution["psi_n_centres"], 1.0]
    intrinsic, _ = _parra_profile(model, point, psi)
    _add_intrinsic_offset(solution, [intrinsic[:-1]])
    _update_electric_field(solution)
    return solution


def solve_transient_combined_rotation(case, intrinsic_offsets, *, max_step_s=None):
    """Evolve the response and add one prescribed zero-edge intrinsic offset per sample.

    The initial profile specifies total rotation. Subtract the initial intrinsic
    contribution before evolving the response so both models start from the same
    total profile. The momentum ledger describes the response component.
    """
    offsets = np.asarray(intrinsic_offsets, dtype=float)
    shape = (len(case["samples"]), len(case["initial_omega_rad_s"]))
    if shape[0] < 2 or offsets.shape != shape or not np.isfinite(offsets).all():
        raise ValueError("Supply finite intrinsic shell offsets for every transient sample.")
    response_case = copy.deepcopy(case)
    response_case["initial_omega_rad_s"] = (np.asarray(case["initial_omega_rad_s"]) - offsets[0]).tolist()
    return _add_intrinsic_offset(solve_rotation(response_case, max_step_s=max_step_s), offsets)
