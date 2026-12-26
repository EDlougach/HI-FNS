"""Local collisionless relaxation of a radially varying Maxwellian on nested toroidal surfaces.

Linear, narrow-orbit reduction of Sorokina & Ilgisonis (2012), Eqs. (2)–(5).
See docs/rotation/KINETIC.md for the derivation and full-orbit comparison.
"""

from dataclasses import dataclass
import math

import numpy as np
from numpy.typing import ArrayLike
from scipy.constants import elementary_charge, mu_0
from scipy.interpolate import PchipInterpolator


GEOMETRY_MODES = ("circular", "fixed_q", "fixed_current", "mapped_current")
PROFILE_MODES = ("uniform", "density", "temperature", "profiles")


@dataclass(frozen=True)
class KineticProfiles:
    """Thermal fuel density and Ti tabulated on the requested source radius."""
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
    """Prescribed outward radial field at the outboard midplane edge."""
    edge_er_V_m: float
    peaked_fraction: float = 0.0
    source_mode: str = "analytic"
    geometry_mode: str = "circular"
    er_interior_V_m: tuple = ()

    def __post_init__(self):
        if type(self.edge_er_V_m) not in (float, int) or not math.isfinite(self.edge_er_V_m):
            raise ValueError("Enter a finite edge Eᵣ in V/m. Use zero for the field-free control.")
        if self.geometry_mode not in GEOMETRY_MODES:
            raise ValueError("Unknown kinetic geometry.")
        electric_coefficient(self.edge_er_V_m, self.er_interior_V_m, 0.)
        object.__setattr__(self, "er_interior_V_m", tuple(self.er_interior_V_m))
        _check_source(self.source_mode, self.peaked_fraction)


def electric_coefficient(edge, interior, y):
    """Outward Er/(r/a) in V/m. Interpolate in y, regular at the axis."""
    if (not isinstance(interior, (tuple, list)) or len(interior) > 4095 or
            any(type(v) not in (int, float) or not math.isfinite(v) for v in interior)):
        raise ValueError("Supply up to 4095 finite interior Eᵣ values in V/m.")
    if not interior:
        return edge
    r = np.arange(1, len(interior)+2)/(len(interior)+1)
    values = np.array([*interior, edge])/r
    return PchipInterpolator(np.r_[0., r*r], np.r_[values[0], values])(y)


def surface_map(y, aspect, delta, coordinate):
    """Return normalized squared source radius and its derivative w.r.t. (r/a)²."""
    y = np.asarray(y, float)
    if coordinate == "minor":
        return y, np.ones_like(y)
    if coordinate == "volume":
        shift = aspect*delta/4
        return y*(1-shift*y)/(1-shift), (1-2*shift*y)/(1-shift)
    if coordinate != "toroidal_flux":
        raise ValueError("Unknown kinetic source coordinate.")
    # Toroidal flux through the poloidal section has derivative proportional to <1/D>.
    grid = np.linspace(0., 1., 513)
    c = np.cos(np.arange(512)*2*np.pi/512)
    D = 1+aspect*(np.sqrt(grid[:, None])*c-delta*grid[:, None]*(1-c*c))
    if D.min() <= 0:
        raise ValueError("Flux mapping requires positive major radius.")
    primitive = PchipInterpolator(grid, np.mean(1/D, axis=1)).antiderivative()
    norm = primitive(1.)-primitive(0.)
    return np.clip((primitive(y)-primitive(0.))/norm, 0., 1.), primitive(y, 1)/norm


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


def _magnetic_geometry(aspect, a, field, q, mode, k, delta, current, rho):
    """Normalize the poloidal flux by the field-line integral or edge Ampère loop."""
    if mode not in GEOMETRY_MODES:
        raise ValueError("Unknown kinetic geometry.")
    if mode == "circular":
        k, delta = 1., 0.
    if not np.isfinite([k, delta]).all() or k <= 0 or abs(delta) >= 1:
        raise ValueError("Kinetic geometry needs κ > 0 and |δ| < 1.")
    # The minimum of R can move away from the midplane for δ > 1/2.
    if delta > .5 and aspect*(delta + .25/delta) >= 1:
        raise ValueError("Shaped surfaces must stay at positive major radius.")
    c = np.cos(np.arange(512)*2*np.pi/512)
    def correction(r):
        if delta == 0:
            return 1.
        e = aspect*r
        return np.sqrt(1-e*e)*np.mean(1/(1+e*(c-delta*r*(1-c*c))))
    metric = (k*c)**2 + (1-c*c)*(1+2*delta*c)**2
    edge = 1 + aspect*(c-delta*(1-c*c))
    unit_current = 2*np.pi*field*a*aspect*correction(1.)*np.mean(metric/edge)/mu_0
    if mode in ("fixed_current", "mapped_current"):
        if current is None or not np.isfinite(current) or current <= 0:
            raise ValueError("Fixed-current kinetic geometry needs positive |Ip| in A.")
        q = unit_current/current
    factors = np.array([correction(r) for r in rho])
    return k, delta, q, unit_current/q, factors


def _shaped_moment(d, rho, k, delta, h, q, order):
    """Pitch integral at maximum |B| with transit time weighted by ds ∝ m dθ."""
    from numpy.polynomial import Polynomial
    nodes, weights = np.polynomial.legendre.leggauss(order)
    u, w = (nodes+1)/2, weights/2
    passing, trapped = np.ones_like(d), np.zeros_like(d)
    for r in np.unique(rho[rho > 0]):
        idx = rho == r
        e, t = abs(d[idx][0]), delta*r
        p = e*h[idx][0]/q
        c = Polynomial([0., 1.])
        radius = 1+e*(c-t*(1-c*c))
        m2 = 1+p*p*((k*c)**2+(1-c*c)*(1+2*t*c)**2)
        # Include off-midplane mirrors. Cluster nodes at all stationary points.
        roots = (m2.deriv()*radius-2*m2*radius.deriv()).roots()
        extrema = [z.real for z in roots if abs(z.imag) < 1e-10 and -1 < z.real < 1]
        bounds = np.arccos(np.unique([-1., *extrema, 1.])[::-1])
        bmax = np.max(np.sqrt(m2(np.cos(bounds)))/radius(np.cos(bounds)))
        transit = np.zeros_like(u)
        for lo, hi in zip(bounds[:-1], bounds[1:]):
            ct = np.cos(lo+(hi-lo)*np.sin(np.pi*u/2)**2)
            m = np.sqrt(m2(ct))
            gap = np.maximum(0., 1-m/(radius(ct)*bmax))
            pitch = np.sqrt(u[:, None]**2+(1-u[:, None]**2)*gap)
            transit += (m/pitch) @ (w*(hi-lo)*np.sin(np.pi*u)/2)
        mid = np.hypot(1., k*p)
        jac = np.minimum(1., mid/((1+d[idx])*bmax))
        trapped[idx] = np.sqrt(1-jac)
        passing[idx] = jac/mid * 3*(1-e*t/2)*np.dot(w, u/transit)
    return passing, trapped


def _surface_average(x, aspect, k, delta, passing, field_scale, er, gradient, g, local_vt,
                     valid, supported, gradient_ok, parra_profile):
    """Average the toroidal kernel over the full surface with the volume Jacobian.

    D = R/R0 and the passing term is C/D, since the local mirror factor
    contains |B| ∝ m/D and the toroidal projection contributes 1/m.
    The surface Jacobian is proportional to D, including for shaped surfaces.
    """
    # Opposite points on a linspace can differ by roundoff in |x|.
    _, idx = np.unique(np.round(np.abs(x), 14), return_index=True)
    r = np.abs(x[idx])
    eps, tri = aspect*r, delta*r
    mean_d = 1 - eps*tri/2
    mean_d2 = 1 - eps*tri + eps**2*(.5 + 3*tri**2/8)
    passing_numerator = passing[idx]*(1 + aspect*x[idx])
    kernel = (passing_numerator - mean_d2)/mean_d
    rho = np.sqrt(surface_map(r*r, aspect, delta, "volume")[0])
    scale = field_scale[idx]
    drive = np.divide(gradient[idx], g[idx], out=np.full_like(r, np.nan), where=valid[idx])
    pressure = drive/scale

    def values(array):
        return [float(v) if np.isfinite(v) else None for v in array]

    def velocity(field):
        # Apply the same independent gradient and electric response checks as on the midplane.
        ok = gradient_ok[idx] & (np.abs(field*scale) < local_vt[idx])
        return values(np.where(ok, kernel*(drive - field*scale), np.nan))

    result = dict(r_over_a=r.tolist(), rho_volume=rho.tolist(),
                  prescribed_m_s=values(np.where(supported[idx], kernel*(drive-er[idx]*scale), np.nan)),
                  zero_field_m_s=velocity(0.), pressure_field_m_s=velocity(pressure),
                  pressure_V_m=values(r*pressure), prescribed_V_m=values(r*er[idx]))
    if parra_profile is not None:
        # Parra specifies a uniform geometric-angle mean. Convert to rigid Ω
        # on each kinetic surface before applying the same volume weighting.
        theta = np.arange(512)*2*np.pi/512
        c, s = np.cos(theta), np.sin(theta)
        radial = c - tri[:, None]*s*s
        polar_weight = k*(1 + tri[:, None]*c*s*s)/(radial**2 + (k*s)**2)
        geometric_d = 1 + eps*np.average(radial, axis=1, weights=polar_weight)
        rigid_speed = np.interp(rho, *parra_profile)/geometric_d
        # The toroidal contribution to outboard Er is -Vphi Bz with Vz = 0.
        field = pressure + rigid_speed/scale
        result.update(parra_m_s=values(rigid_speed*mean_d2/mean_d),
                      parra_field_m_s=velocity(field), parra_V_m=values(r*field))
    return result


def collisionless_midplane(*, major_radius_m, minor_radius_m, field_T, q, edge_er_V_m,
                           ti_keV=None, ion_mass_kg, bt_sign=1, x=None, order=48, peaked_fraction=0.,
                           source_mode="analytic", profiles=None, geometry_mode="circular",
                           elongation=1., triangularity=0., plasma_current_A=None,
                           er_interior_V_m=(), source_coordinate="minor", parra_profile=None):
    """Compute local moments in SI. Positive vφ is co-current. Positive vz is up.

    q and field_T are magnitudes. Fixed current replaces q by the derived axis value.
    Mapped current sets the edge pitch from Ip and keeps q on axis. The positive species is singly charged.
    The second species is a fictitious, equal-mass negative counterpart.
    Optional parra_profile is (volume radius, geometric-angle mean in m/s).
    Surface averages use the kinetic geometry and the same positive-ion source.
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
        k, delta, q_axis, current, h = _magnetic_geometry(
            minor_radius_m/major_radius_m, minor_radius_m, field_T, q, geometry_mode,
            elongation, triangularity, plasma_current_A, np.abs(x))
        y = x*x
        pitch = np.full_like(x, q_axis)
        if geometry_mode == "mapped_current":
            # The edge loop fixes only the last surface. Interpolate pitch from input q0.
            pitch = q+(q_axis-q)*y
            q_axis = q
        mapped, slope = surface_map(y, minor_radius_m/major_radius_m, delta, source_coordinate)
        er = np.broadcast_to(electric_coefficient(edge_er_V_m, er_interior_V_m, y), x.shape)
        q = pitch/(k*h)  # inverse flux slope, distinct from the field-line safety factor
        projection = 1 / (1 + (d/q)**2)
        if k == 1 and delta == 0:
            jacobian = (1 - eps) / radius
            trapped = np.sqrt(np.maximum(0., 1 - jacobian))
            passing = projection * jacobian * _passing_moment(eps, order)
        else:
            passing, trapped = _shaped_moment(d, abs(x), k, delta, h*q_axis/pitch, q_axis, order)
        passing[d == 0] = 1.  # analytic axis limit
        field_scale = q * major_radius_m / (field_T * minor_radius_m)
        speed = -er * field_scale
        kernel_phi = passing - radius
        kernel_z = -bt_sign * d/q * passing
        # Local E × B / B², in the same frames as the velocity moments.
        drift = er / field_T * x * radius * projection
        exb_phi = drift * d/q
        exb_z = bt_sign * drift
        if profiles is None:
            g = 1 - peaked_fraction + peaked_fraction*(1 - x*x)**2
            dg_dy = -2*peaked_fraction*(1 - x*x)
            t, dt_dy = np.full_like(x, ti_keV), np.zeros_like(x)
        else:
            ti_keV, g, t, dg_dy, dt_dy = profiles.sample(np.sqrt(mapped), source_mode)
            dg_dy *= slope
            dt_dy *= slope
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
        gradient_ok = valid & (np.maximum.reduce([ratios["density_parameter"], ratios["temperature_parameter"],
                                                  ratios["gradient_parameter"]]) < 1)
        supported = gradient_ok & (ratios["field_parameter"] < 1)
        surface = _surface_average(x, minor_radius_m/major_radius_m, k, delta, passing, field_scale, er,
                                   gradient, g, local_vt, valid, supported, gradient_ok, parra_profile)
        ion_speed = speed + np.divide(gradient, g, out=np.full_like(g, np.nan), where=supported)
        vphi = ion_speed*kernel_phi
        vz = ion_speed*kernel_z
        axis_field = float(electric_coefficient(edge_er_V_m, er_interior_V_m, 0.))
        scales = dict(thermal_speed_m_s=vt,
                      response_parameter=abs(axis_field/field_T)*q_axis/k*major_radius_m/minor_radius_m/vt,
                      orbit_parameter=q_axis/k*larmor/minor_radius_m, q_axis=q_axis,
                      plasma_current_A=current, elongation=k, triangularity=delta)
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

    return dict(surface_average=surface, geometry_mode=geometry_mode, safety_factor=(pitch/np.sqrt(1-d*d)).tolist(),
                source_radius=np.sqrt(mapped).tolist(), radial_field_V_m=(er*abs(x)).tolist(),
                source_coordinate=source_coordinate,
                poloidal_field_T=(field_T*eps/q/radius).tolist(), flux_factor=h.tolist(),
                x=x.tolist(), vphi_m_s=available(vphi), vz_m_s=available(vz),
                source_density=g.tolist(), source_ti_keV=t.tolist(), local_thermal_speed_m_s=local_vt.tolist(),
                **{key: available(value) for key, value in ratios.items()},
                velocity_supported=supported.tolist(),
                flux={key: available(value) for key, value in fluxes.items()},
                exb_phi_m_s=exb_phi.tolist(), exb_z_m_s=exb_z.tolist(),
                trapped_fraction=trapped.tolist(), **scales)
