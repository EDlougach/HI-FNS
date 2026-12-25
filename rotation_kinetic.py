"""Local collisionless relaxation of a radially varying Maxwellian in a circular torus.

Linear, narrow-orbit reduction of Sorokina & Ilgisonis (2012), Eqs. (2)–(5).
See docs/rotation/KINETIC.md for the derivation and full-orbit comparison.
"""

from dataclasses import dataclass
import math

import numpy as np
from numpy.typing import ArrayLike
from scipy.constants import elementary_charge
from scipy.interpolate import PchipInterpolator


PROFILE_MODES = ("uniform", "density", "temperature", "profiles")


@dataclass(frozen=True)
class KineticProfiles:
    """Thermal fuel density and ion temperature on the normalized volume radius."""
    rho: ArrayLike
    density_m3: ArrayLike
    ti_keV: ArrayLike

    def sample(self, x, mode):
        rho, n, t = (np.asarray(v, dtype=float) for v in (self.rho, self.density_m3, self.ti_keV))
        if (rho.ndim != 1 or len(rho) < 2 or rho.shape != n.shape or rho.shape != t.shape
                or not np.isfinite([rho, n, t]).all() or rho[0] != 0 or rho[-1] != 1
                or np.any(np.diff(rho) <= 0)):
            raise ValueError("Kinetic profiles need matching finite arrays on increasing ρ from 0 to 1. "
                             "Enable profile averaging for solved profiles.")
        if np.any(n[:-1] <= 0) or np.any(t[:-1] <= 0) or n[-1] < 0 or t[-1] < 0:
            raise ValueError("Fuel density and Ti must be positive except for a possible zero at ρ = 1.")
        g = n/n[0] if mode in ("density", "profiles") else np.ones_like(n)
        temp = t if mode in ("temperature", "profiles") else np.full_like(t, t[0])
        # Interpolate directly in squared radius, including a regular derivative at r = 0.
        curve = PchipInterpolator(rho**2, np.column_stack([g, temp]), extrapolate=False)
        values = curve(x*x)
        values[np.abs(x) == 1] = [g[-1], temp[-1]]  # exact zero endpoints
        return t[0], *values.T, *curve(x*x, 1).T


@dataclass(frozen=True)
class KineticRotationSettings:
    """Prescribed outward radial field at the edge of the circular model."""
    edge_er_V_m: float
    peaked_fraction: float = 0.0
    source_mode: str = "analytic"

    def __post_init__(self):
        if type(self.edge_er_V_m) not in (float, int) or not math.isfinite(self.edge_er_V_m):
            raise ValueError("Enter a finite edge Eᵣ in V/m. Use zero for the field-free control.")
        _check_source(self.source_mode, self.peaked_fraction)


def _check_source(mode, share):
    _check_fraction(share)
    if not isinstance(mode, str) or mode not in ("analytic", *PROFILE_MODES):
        raise ValueError("Unknown kinetic source mode.")
    if mode != "analytic" and share:
        raise ValueError("Peaked source share applies only to the analytic source.")


def _check_fraction(value):
    if type(value) not in (float, int) or not 0 <= value <= 1:
        raise ValueError("Peaked source share must be between 0 and 1.")


def _passing_moment(epsilon, order):
    """Return 3 ∫ ξ / <1/|ξ(θ)|> dξ, evaluated on the inboard midplane.

    Integrate over the absolute pitch u at minimum R. The substitution
    θ = π(1-y²) resolves the transit-time peak near the mirror boundary.
    R(θ)/R0 = 1-ε + 2ε sin²(πy²/2). All quadrature points are interior.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)
    u, w = (nodes + 1)/2, weights/2
    gap = 2 * epsilon[:, None, None] * np.sin(np.pi*u**2/2)**2
    rmin = 1 - epsilon[:, None, None]
    inverse_pitch = np.sqrt((rmin + gap) / (rmin*u[None, :, None]**2 + gap))
    transit = inverse_pitch @ (2*u*w)
    return 3 * ((u / transit) @ w)


def collisionless_midplane(*, major_radius_m, minor_radius_m, field_T, q, edge_er_V_m,
                           ti_keV=None, ion_mass_kg, bt_sign=1, x=None, order=48, peaked_fraction=0.,
                           source_mode="analytic", profiles=None):
    """Compute local moments in SI. Positive vφ is co-current. Positive vz is up.

    q and field_T are magnitudes. The positive species is singly charged.
    The second species is a fictitious, equal-mass negative counterpart.
    The analytic source uses n0/nA = 1-s + s(1-x²)² and bulk Ti. Profile
    controls use the supplied on-axis values for any quantity held fixed.
    Fluxes are normalized by nA vT(axis). Reversing Ip reverses geometric toroidal flow,
    leaving this co-current component unchanged.
    """
    _check_source(source_mode, peaked_fraction)
    if (source_mode == "analytic") != (profiles is None) or (
            profiles is not None and not isinstance(profiles, KineticProfiles)):
        raise ValueError("Supply KineticProfiles only for a profile-based source.")
    positive = (major_radius_m, minor_radius_m, field_T, q, ion_mass_kg)
    if profiles is None:
        positive += (ti_keV,)
    if not all(v is not None and np.isfinite(v) and v > 0 for v in positive) or minor_radius_m >= major_radius_m:
        raise ValueError("Kinetic rotation requires R₀ > a > 0 and positive |B₀|, q, Ti and ion mass.")
    if bt_sign not in (-1, 1) or not np.isfinite(edge_er_V_m):
        raise ValueError("Specify a finite radial field and a ±1 toroidal field sign.")
    if type(order) is not int or order < 4:
        raise ValueError("Use at least four quadrature nodes.")
    x = np.linspace(-1, 1, 121) if x is None else np.asarray(x, dtype=float)
    if x.ndim != 1 or not x.size or not np.isfinite(x).all() or np.any(np.abs(x) > 1):
        raise ValueError("Use a vector of signed midplane positions in [-1, 1].")

    with np.errstate(over="raise", divide="raise", invalid="raise"):
        d = x * (minor_radius_m / major_radius_m)
        eps = np.abs(d)
        radius = 1 + d
        # Map the inboard pitch u to local positive parallel pitch ξ.
        # ξ dξ = (Rmin/R) u du. Trapped particles have zero bounce-mean
        # parallel momentum but contribute to the local Maxwellian subtraction.
        jacobian = (1 - eps) / radius
        trapped = np.sqrt(np.maximum(0., 1 - jacobian))
        projection = 1 / (1 + (d/q)**2)
        passing = projection * jacobian * _passing_moment(eps, order)
        passing[d == 0] = 1.  # analytic axis limit
        speed = -edge_er_V_m / field_T * q * (major_radius_m / minor_radius_m)
        kernel_phi = passing - radius
        kernel_z = -bt_sign * d/q * passing
        # Local E × B / B², in the same frames as the velocity moments.
        drift = edge_er_V_m / field_T * x * radius * projection
        exb_phi = drift * d/q
        exb_z = bt_sign * drift
        if profiles is None:
            g = 1 - peaked_fraction + peaked_fraction*(1 - x*x)**2
            dg_dy = -2*peaked_fraction*(1 - x*x)
            t, dt_dy = np.full_like(x, ti_keV), np.zeros_like(x)
        else:
            ti_keV, g, t, dg_dy, dt_dy = profiles.sample(x, source_mode)
        vt = math.sqrt(2e3 * elementary_charge * ti_keV / ion_mass_kg)
        larmor = ion_mass_kg * vt / (elementary_charge * field_T)
        local_vt = vt*np.sqrt(t/ti_keV)
        # d ln f_M/dy includes (v²/vT² - 3/2) d ln T/dy. Weighting by
        # v² for the first moment gives 5/2 - 3/2 = 1, hence d(gT)/dy.
        coefficient = 2e3*q*major_radius_m/(field_T*minor_radius_m**2)
        density_drive = coefficient*t*dg_dy
        temperature_drive = coefficient*g*dt_dy
        gradient = density_drive + temperature_drive
        common = g*speed
        fluxes = {}
        for component, kernel in (("phi", kernel_phi), ("z", kernel_z)):
            even = common*kernel/vt
            odd = gradient*kernel/vt
            fluxes[component + "_plus"] = even + odd
            fluxes[component + "_minus"] = even - odd
            fluxes[component + "_field"] = even
            fluxes[component + "_density"] = density_drive*kernel/vt
            fluxes[component + "_temperature"] = temperature_drive*kernel/vt
            fluxes[component + "_gradient"] = odd
            fluxes[component + "_sum"] = 2*even
            fluxes[component + "_difference"] = 2*odd

        # Test the drives separately to avoid hiding two steep, opposing slopes.
        valid = (g > 0) & (t > 0)
        ratios = {}
        for name, drive in (("density_parameter", density_drive), ("temperature_parameter", temperature_drive),
                            ("gradient_parameter", gradient), ("field_parameter", common)):
            ratios[name] = np.divide(abs(drive), g*local_vt, out=np.full_like(g, np.nan), where=valid)
        supported = valid & (np.maximum.reduce(list(ratios.values())) < 1)
        ion_speed = speed + np.divide(gradient, g, out=np.full_like(g, np.nan), where=supported)
        vphi = ion_speed*kernel_phi
        vz = ion_speed*kernel_z
        scales = dict(thermal_speed_m_s=vt, response_parameter=abs(speed)/vt,
                      orbit_parameter=q*larmor/minor_radius_m)
        if (not np.isfinite(list(scales.values())).all() or not np.isfinite(list(fluxes.values())).all()
                or not np.isfinite([vphi[supported], vz[supported]]).all()
                or not np.isfinite([exb_phi, exb_z]).all()
                or not np.isfinite([v[valid] for v in ratios.values()]).all()):
            raise ValueError("Non-finite kinetic velocity or validity scale.")
        # The analytic peaked source has a known zero-flux limit at the edge.
        if profiles is not None:
            for value in fluxes.values():
                value[~valid] = np.nan

    def available(array):
        return [float(value) if np.isfinite(value) else None for value in array]

    return dict(x=x.tolist(), vphi_m_s=available(vphi), vz_m_s=available(vz),
                source_density=g.tolist(), source_ti_keV=t.tolist(), local_thermal_speed_m_s=local_vt.tolist(),
                **{key: available(value) for key, value in ratios.items()},
                velocity_supported=supported.tolist(),
                flux={key: available(value) for key, value in fluxes.items()},
                exb_phi_m_s=exb_phi.tolist(), exb_z_m_s=exb_z.tolist(),
                trapped_fraction=trapped.tolist(), **scales)
