"""Fixed-speed, fixed-gyrophase slices of the phase-mixed Maxwellian (Fig. 7)."""

import numpy as np
from scipy.constants import elementary_charge

from contextlib import contextmanager
from operating_point_rotation import _main_ion_mass
from kinetic_orbits import integrator, field_header
from rotation_kinetic import KineticProfiles, electric_coefficient, surface_map


def _field_header(k, settings, grid, aspect):
    """Use the same flux slope and radial electric field as the midplane solution."""
    pitch = np.asarray(k["safety_factor"])
    x = np.asarray(k["x"])
    slope = np.asarray(k["flux_factor"]) / (pitch * np.sqrt(1 - (x * aspect)**2))
    field = electric_coefficient(settings.edge_er_V_m, settings.er_interior_V_m, grid)
    positive = x >= 0
    correction = np.interp(grid, x[positive]**2, slope[positive])
    return field_header(k["elongation"], k["triangularity"], grid, correction,
                        np.broadcast_to(field, grid.shape))


@contextmanager
def orbit_samples(plasma, point, settings, k, velocity, *, transits, steps_per_gyro=16):
    """Evaluate the time-averaged source at arbitrary (R, Z) in the co-current frame."""
    R0, a, B = plasma.major_radius, plasma.minor_radius, plasma.toroidal_field
    vt = k["thermal_speed_m_s"]
    gyro = elementary_charge * B / _main_ion_mass(plasma)
    dt = -2*np.pi/(steps_per_gyro*gyro)
    steps = round(2*np.pi*k["q_axis"]*R0*transits/(vt*abs(dt)))
    if not 1 <= steps <= 500000:
        raise ValueError("The orbit integration window is outside the supported range.")
    grid = np.linspace(0, 1, 4097)
    shaped = settings.geometry_mode != "circular" or bool(settings.er_interior_V_m)
    header = _field_header(k, settings, grid, a/R0) if shaped else None
    profiled = settings.source_mode != "analytic"
    if profiled:
        mapped, _ = surface_map(grid, a/R0, k["triangularity"], k["source_coordinate"])
        source = KineticProfiles(point.rho_profile, point.n_fuel_profile_m3, point.Ti_profile_keV)
        t0, density, temperature, *_ = source.sample(np.sqrt(mapped), settings.source_mode)
        profiles = np.column_stack((density, temperature/t0, density, temperature/t0))
    with integrator(profiles=profiled, shape_header=header, off_midplane=True) as solve:
        def sample(R, Z, *, field_on=True):
            field = (1. if shaped else settings.edge_er_V_m) if field_on else 0.
            weights = np.zeros((len(velocity), 4))
            args = (len(velocity), velocity, weights, R0, a, 1. if shaped else k["q_axis"],
                    R, Z, dt*vt, gyro/vt, field/(a*B*vt), steps, steps_per_gyro)
            if profiled:
                moments = np.zeros((len(velocity), 9))
                solve(*args, profiles, moments, len(grid)-1, 1)
                curve = moments[:, 3]/steps
            else:
                solve(*args)
                share = settings.peaked_fraction
                curve = ((1-share)*weights[:, 0] + share*weights[:, 1])*np.exp(
                    -np.sum(velocity**2, axis=1))
            if not np.isfinite(curve).all():
                raise ValueError("The orbit calculation produced a non-finite distribution.")
            return curve

        yield sample


def distribution_slice(plasma, point, settings, k, x, *, transits=8):
    """Return vφ/v and f̄(πvT₀²)³ᐟ²/nA for zero and prescribed Eᵣ.

    Use v=vT₀, vR=0 and the negative vertical branch for the reference
    gyrophase. Reflect Z for reversed toroidal field in the co-current frame.
    """
    pitch = np.linspace(-1, 1, 201)
    velocity = np.column_stack((np.zeros_like(pitch), pitch, -plasma.bt_sign*np.sqrt(1-pitch**2)))
    R = plasma.major_radius + plasma.minor_radius*x
    with orbit_samples(plasma, point, settings, k, velocity, transits=transits) as sample:
        return pitch, sample(R, 0., field_on=False), sample(R, 0.)
