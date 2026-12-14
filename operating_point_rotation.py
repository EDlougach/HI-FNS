"""Build the native rotation case from a solved desktop operating point."""

from dataclasses import dataclass

import numpy as np
from hotjass import physics

from rotation_transport import solve_rotation


@dataclass(frozen=True)
class NativeRotationSettings:
    diffusivity_m2_s: float = 1.0
    pinch_m_s: float = 0.0
    edge_omega_rad_s: float = 0.0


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
    mid_r, mid_z = (axis[0] for axis in equilibrium.surface(0.5))
    span = abs(float(equilibrium.psi(mid_r, mid_z) - equilibrium.psi(*equilibrium.axis))) / 0.25
    if not np.isfinite(span) or span <= 0:
        raise ValueError("Normalized poloidal flux is unavailable for rotation.")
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


def _background(model, point, psi):
    rho = model.volume_radius(np.sqrt((psi[:-1] + psi[1:]) / 2))
    masses = np.array([physics.beam_mass_kg(species) for species in "HDT"])
    p = model.plasma
    fractions = np.asarray([p.hydrogen_fraction, p.deuterium_fraction, p.tritium_fraction])
    mean_mass = np.dot(masses, fractions) / fractions.sum()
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


def _beam_sources(model, point, psi):
    """Allocate the signed injected angular momentum of confined births locally."""
    radial = np.asarray(point.deposition_rho)
    births = np.asarray(point.beam_birth_profiles_m3s)
    components = tuple(model.beam_components())
    edges = model.volume_radius(np.sqrt(psi))
    metadata, sources = [], {}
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
            angular_momentum = (physics.beam_mass_kg(beam.species) * physics.beam_velocity(beam.beam_energy_keV, beam.species)
                                * (model.plasma.major_radius if beam.tangent_R_m is None else beam.tangent_R_m) * np.cos(np.radians(beam.vertical_angle_deg)))
            torque = birth_rate * angular_momentum * (1 if beam.co_current else -1)
        sources[identifier] = dict(injected_power_MW=beam.power_MW, thermal_torque_Nm=torque.tolist())
    return metadata, sources


def solve_operating_point_rotation(model, point, settings):
    if not point.feasible:
        raise ValueError("Rotation requires a feasible operating point.")
    if not hasattr(model, "equilibrium"):
        raise ValueError("Select Analytical Miller or Calculated 2D for Native 1D rotation.")
    grid = geometry(model)
    psi = np.asarray(grid["psi_n_edges"])
    beams, sources = _beam_sources(model, point, psi)
    case = {
        "format": "hi-fns-rotation-case",
        "schema_version": 1,
        "case_id": "desktop-operating-point",
        "provenance": {
            "kind": "design",
            "background_source": "HI-FNS solved thermal profiles and resolved equilibrium",
            "torque_source": "Reduced local confined-birth torque",
        },
        "equilibrium": grid,
        "beam_components": beams,
        "transport": {
            "face_diffusivity_m2_s": [settings.diffusivity_m2_s] * len(psi),
            "face_pinch_m_s": [settings.pinch_m_s] * len(psi),
        },
        "initial_omega_rad_s": [0.0] * (len(psi) - 1),
        "torque_interpolation": "previous",
        "samples": [dict(time_s=0.0, background=_background(model, point, psi), beam_sources=sources,
                         edge_omega_rad_s=settings.edge_omega_rad_s)],
    }
    from jsonschema.exceptions import ValidationError

    try:
        return solve_rotation(case)
    except ValidationError as exc:
        raise ValueError(f"Native rotation input {exc.json_path}: {exc.message}") from exc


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


def _parra_profile(model, point, psi):
    current_ma = abs(model.plasma.plasma_current) / 1e6
    if not np.isfinite(current_ma) or current_ma <= 0:
        raise ValueError("Parra intrinsic rotation requires a nonzero plasma current.")
    rho = model.volume_radius(np.sqrt(psi))
    if len(point.Ti_profile_keV):
        ti = np.interp(rho, point.rho_profile, point.Ti_profile_keV)
    else:
        ti = np.full_like(psi, point.Ti_keV)
    # Hollow branch in the positive co-current convention.
    velocity = -PARRA_COEFFICIENT * (ti - ti[-1]) / current_ma
    mean_radius = theta_averaged_velocity(model.equilibrium, psi, np.ones_like(psi))
    return velocity / mean_radius, ti


def solve_combined_rotation(model, point, settings):
    """Superpose the zero-edge intrinsic offset and the Native 1D response."""
    solution = solve_operating_point_rotation(model, point, settings)
    psi = np.r_[solution["psi_n_centres"], 1.0]
    intrinsic, _ = _parra_profile(model, point, psi)
    sample = solution["samples"][0]
    beam = np.r_[sample["omega_rad_s"], sample["edge_omega_rad_s"]]
    sample["omega_rad_s"] = (beam[:-1] + intrinsic[:-1]).tolist()
    for key in ("shell_angular_momentum_kg_m2_s", "total_angular_momentum_kg_m2_s",
                "outward_face_momentum_flux_Nm"):
        sample[f"beam_response_{key}"] = sample.pop(key)
    solution["beam_response_steady_shell_budget_residual_Nm"] = solution.pop("steady_shell_budget_residual_Nm")
    sample["beam_response_omega_rad_s"] = beam.tolist()
    sample["intrinsic_omega_rad_s"] = intrinsic.tolist()
    solution["provenance"]["rotation_model"] = "Native 1D with a Parra intrinsic offset on the same background"
    return solution
