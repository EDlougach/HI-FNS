"""Midplane radial force per charge from the full velocity moments (Eq. 7)."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.constants import elementary_charge
from scipy.special import ndtri
from scipy.stats import qmc

from kinetic_distribution import orbit_samples
from operating_point_rotation import _main_ion_mass


def radial_force_balance(plasma, point, settings, k, *, power=8, transits=4,
                         steps_per_gyro=16, spacing=.03, seed=2012):
    """Return x and the four signed terms in V/m, with R increasing outwards.

    A common antithetic Maxwellian sample at each stencil point reduces
    noise in the derivatives. The stress uses raw second moments, including
    bulk motion. The co-current frame has positive toroidal field.
    """
    R0, a, B = plasma.major_radius, plasma.minor_radius, plasma.toroidal_field
    vt = k["thermal_speed_m_s"]
    h = a*spacing
    x = np.linspace(-1, 1, 11)
    field = np.interp(x, k["x"], k["radial_field_V_m"])*np.sign(x)
    bz = -np.interp(x, k["x"], k["poloidal_field_T"])*np.sign(x)
    bphi = B*R0/(R0+a*x)
    if settings.source_mode == "analytic" and not settings.peaked_fraction and not np.any(k["radial_field_V_m"]):
        return x, np.zeros((4, len(x)))

    u = qmc.Sobol(3, scramble=True, seed=seed).random_base2(power)
    v = ndtri(u)/np.sqrt(2)
    velocity = np.vstack((v, -v))
    vr, vp, vz = velocity.T
    inverse_maxwellian = np.exp(np.sum(velocity**2, axis=1))
    mass = _main_ion_mass(plasma)

    with orbit_samples(plasma, point, settings, k, velocity, transits=transits,
                       steps_per_gyro=steps_per_gyro) as sample:
        def moments(R, Z):
            weights = sample(R, Z)*inverse_maxwellian
            # Subtract a constant Maxwellian analytically in the odd and
            # anisotropic moments. Its isotropic pressure cancels in div P.
            perturbation = weights - weights.mean()
            return (weights.mean(), np.mean(perturbation*vp), np.mean(perturbation*vz),
                    np.mean(perturbation*vr**2) + .5*weights.mean(),
                    np.mean(perturbation*vp**2) + .5*weights.mean(),
                    np.mean(perturbation*vr*vz))

        def at_radius(R):
            density, phi, z, rr, pp, _ = moments(R, 0.)
            if density <= 0:
                return np.nan, np.nan, np.nan
            radial = (moments(R+h, 0.)[3] - moments(R-h, 0.)[3])/(2*h)
            vertical = (moments(R, h)[5] - moments(R, -h)[5])/(2*h)
            divergence = radial + vertical + (rr-pp)/R
            return vt*phi/density, vt*z/density, -mass*vt**2*divergence/(elementary_charge*density)

        with ThreadPoolExecutor(max_workers=4) as pool:
            vphi, vertical, pressure = np.array(list(pool.map(at_radius, R0+a*x))).T
    return x, np.array([field, vphi*bz, -vertical*bphi, pressure])
