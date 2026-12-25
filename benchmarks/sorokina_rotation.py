"""Reproduce the homogeneous-source test of Sorokina & Ilgisonis (2012), Fig. 2.

Run from the repository root with python -m benchmarks.sorokina_rotation.
Use --orbits for an independent, slower finite-time backtracking calculation.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.constants import elementary_charge as e, proton_mass, speed_of_light
from scipy.special import ndtri
from scipy.stats import qmc

from rotation_kinetic import collisionless_midplane

R0, A, B0, Q = 1.5, 0.3, 2.0, 1.0
ER = -0.6 * speed_of_light * 1e-4  # statvolt/cm -> V/m, inward
TI = 3.36
VT = np.sqrt(2 * 1e3 * TI * e / proton_mass)
GYRO = e * B0 / proton_mass
POSITIONS = [-.8, -.4, 0., .4, .8]


def _drift(r, z, vr, vp, vz, distance):
    """Cartesian free flight in a local cylindrical frame, v in units of vT."""
    x, y = r + vr * distance, vp * distance
    radius = np.sqrt(x*x + y*y)
    return radius, z + vz * distance, (vr*x + vp*y) / radius, vp*r / radius


def backtrack(x, *, power=10, steps_per_gyro=16, transits=4, seed=2012, edge_er=ER,
              charge=1, peaked_fraction=0.):
    """Integrate inverse Lorentz characteristics with a time-centred Boris step.

    The analytic fields and uniform part continue beyond a. The peaked
    source vanishes outside the circle. No wall is imposed. Each velocity at the observation point is weighted by the time
    average of f0 along its trajectory, as in equations (2)–(5).
    """
    x = np.asarray(x, dtype=float)
    if power < 1 or steps_per_gyro < 4 or transits <= 0 or x.ndim != 1 or not len(x):
        raise ValueError("Use a nonempty midplane grid, paired velocities and positive integration time.")
    if charge not in (-1, 1) or not 0 <= peaked_fraction <= 1:
        raise ValueError("Use charge ±1 and a peaked source share in [0, 1].")
    gyro = charge*GYRO
    local = 1 - peaked_fraction + peaked_fraction*(1-x*x)**2
    # Scrambled Sobol Maxwellian and its exact antithetic partner.
    u = qmc.Sobol(3, scramble=True, seed=seed).random_base2(power - 1)
    v = ndtri(u) / np.sqrt(2)
    initial = np.vstack([v, -v]) * [1, charge, charge]
    vr, vp, vz = np.tile(initial, (len(x), 1)).T.copy()
    r = np.repeat(R0 + A*x, len(initial))
    z = np.zeros_like(r)
    speed2 = vr*vr + vp*vp + vz*vz
    field = edge_er / (A * B0 * VT)
    energy0 = speed2 - gyro / VT * field * (r-R0)**2
    momentum0 = r*vp - gyro / (2*Q*VT) * (r-R0)**2

    dt = -2*np.pi / (steps_per_gyro * GYRO)
    distance = dt * VT
    half = 0.5 * dt * gyro
    steps = round(2*np.pi * Q * R0 * transits / (VT * abs(dt)))
    if steps < 1:
        raise ValueError("The averaging window is shorter than a time step.")
    r, z, vr, vp = _drift(r, z, vr, vp, vz, distance/2)
    weight = np.zeros_like(speed2)
    baseline = np.repeat(local, len(initial))
    energy_error = momentum_error = 0.
    for step in range(1, steps + 1):
        delta = r - R0
        er, ez = half*field*delta, half*field*z
        tr, tp, tz = half*z/(Q*r), half*R0/r, -half*delta/(Q*r)
        vr += er
        vz += ez
        scale = 2 / (1 + tr*tr + tp*tp + tz*tz)
        ur = vr + vp*tz - vz*tp
        up = vp + vz*tr - vr*tz
        uz = vz + vr*tp - vp*tr
        vr += (up*tz - uz*tp)*scale + er
        vp += (uz*tr - ur*tz)*scale
        vz += (ur*tp - up*tr)*scale + ez
        new_speed2 = vr*vr + vp*vp + vz*vz
        # Subtract the local Maxwellian, whose first moment is exactly zero.
        sample = step % steps_per_gyro == 0 or step == steps
        if sample or peaked_fraction:
            rc, zc, _, pc = _drift(r, z, vr, vp, vz, distance/2)
            radius2 = (rc-R0)**2 + zc*zc
        if peaked_fraction:
            g = 1 - peaked_fraction + peaked_fraction*np.maximum(0., 1-radius2/A**2)**2
            weight += g*np.exp(speed2-new_speed2) - baseline
        else:
            weight += np.expm1(speed2 - new_speed2)
        if sample:
            energy = new_speed2 - gyro / VT * field * radius2
            momentum = rc*pc - gyro / (2*Q*VT) * radius2
            energy_error = max(energy_error, np.max(abs(energy - energy0)))
            momentum_error = max(momentum_error, np.max(abs(momentum - momentum0))/R0)
        r, z, vr, vp = _drift(r, z, vr, vp, vz, distance)

    correction = weight.reshape(len(x), -1) / steps
    density = local + correction.mean(axis=1)
    flux = (correction @ initial) / len(initial)
    flow = np.divide(flux, density[:, None], out=np.full_like(flux, np.nan), where=density[:, None] > 0)
    return dict(x=x.tolist(), markers_per_point=len(initial), seed=seed,
                flux_phi=flux[:, 1].tolist(), flux_z=flux[:, 2].tolist(),
                steps_per_gyro=steps_per_gyro, transits=transits, duration_s=abs(dt)*steps,
                max_energy_error_over_T=float(energy_error), max_Pphi_error_over_mR0vT=float(momentum_error),
                density_ratio=density.tolist(), vphi_over_vT=flow[:, 1].tolist(), vz_over_vT=flow[:, 2].tolist())


def reduced(x, **changes):
    inputs = dict(major_radius_m=R0, minor_radius_m=A, field_T=B0, q=Q,
                  edge_er_V_m=ER, ti_keV=TI, ion_mass_kg=proton_mass, x=x)
    return collisionless_midplane(**(inputs | changes))


def plot(path, runs):
    from matplotlib import pyplot as plt

    x = np.linspace(-1, 1, 201)
    k = reduced(x)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharex=True)
    fig.subplots_adjust(top=.75, bottom=.20, wspace=.26, left=.10, right=.97)
    fig.suptitle("Collisionless rotation across the magnetic midplane", y=.97, fontsize=15)
    for ax, component, drift, label in zip(axes, ("vphi", "vz"), ("exb_phi", "exb_z"),
                                            (r"Toroidal velocity  $V_\phi / v_T$", r"Vertical velocity  $V_Z / v_T$")):
        ax.axhline(0, color="0.55", lw=.8)
        ax.axvline(0, color="0.72", lw=.8)
        ax.plot(x, np.array(k[component + "_m_s"])/VT, color="#075985", lw=2.3, label="Narrow-orbit model")
        ax.plot(x, np.array(k[drift + "_m_s"])/VT, color="#a16207", ls="--", lw=1.7, label="Local E × B drift")
        if runs:
            ensemble = np.array([row[component + "_over_vT"] for row in runs])
            ax.errorbar(runs[0]["x"], ensemble.mean(axis=0), yerr=ensemble.std(axis=0), capsize=3,
                        fmt="o", ms=5, color="#b91c1c", label="Backtracked protons")
        ax.set(xlim=(-1, 1), xlabel="Inboard     ←     (R − R₀) / a     →     Outboard", ylabel=label)
        ax.set_xticks([-.8, -.4, 0, .4, .8])
        ax.grid(alpha=.16)
        ax.spines[["top", "right"]].set_visible(False)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5,.91),
               frameon=False, ncol=3)
    fig.text(.5, .035, "Sorokina & Ilgisonis (2012), Fig. 2 parameters   •   H⁺, 3.36 keV   •   B₀ = 2 T   •   "
             "q = 1   •   Eᵣ(a) = −17.99 kV/m", ha="center", fontsize=9)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--orbits", action="store_true", help="Run one independent full-orbit check.")
    group.add_argument("--convergence", action="store_true", help="Refine the step and sample four longer ensembles.")
    group.add_argument("--replay", type=Path, help="Use a saved benchmark JSON for the orbit overlay.")
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    solution = reduced(POSITIONS)
    runs = []
    if args.orbits or args.convergence:
        runs.append(backtrack(POSITIONS))
    if args.convergence:
        runs.append(backtrack(POSITIONS, steps_per_gyro=32))
        runs.extend(backtrack(POSITIONS, power=11, transits=8, seed=seed) for seed in (32, 75, 211, 646))
    if args.replay:
        saved = json.loads(args.replay.read_text())
        runs = saved["orbits"]
        if any(row["x"] != POSITIONS for row in runs):
            parser.error("Replay positions differ from the reference midplane points.")
    if args.plot:
        longest = max((row["transits"] for row in runs), default=0)
        plot(args.plot, [row for row in runs if row["transits"] == longest])
    print(json.dumps(dict(reference="10.1134/S1063780X12040071, Fig. 2", source="uniform Maxwellian protons",
                          major_radius_m=R0, minor_radius_m=A, q=Q, field_T=B0, ti_keV=TI,
                          vT_m_s=VT, edge_er_V_m=ER, x=POSITIONS, orbits=runs,
                          vphi_over_vT=(np.array(solution["vphi_m_s"])/VT).tolist(),
                          vz_over_vT=(np.array(solution["vz_m_s"])/VT).tolist()), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
