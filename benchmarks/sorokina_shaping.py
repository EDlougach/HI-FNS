"""Compare shaped HI-FNS moments with archived independent full-orbit ensembles."""
import argparse
import json
from pathlib import Path

import numpy as np

from benchmarks import sorokina_temperature as b
from rotation_kinetic import KineticProfiles, collisionless_midplane

ARCHIVE = Path(__file__).parent / "results" / "sorokina-shaping.json"
KS = (1., 1.2, 1.4, 1.7, 2.)
DS = (-.4, -.2, 0., .2, .4)
SHAPES = [(k, 0.) for k in KS] + [(1.7, d) for d in DS if d]
CONSTRAINTS = ("fixed_q", "fixed_current")
IP = 3.5e6
ER = -10000.


def orbit_field(k, d):
    """Independent Fourier sampling and polynomial fit for the Boris field."""
    from numpy.polynomial import Polynomial
    from scipy.constants import mu_0

    def factor(y, count):
        r = b.A*np.sqrt(y[:, None])
        theta = np.arange(count)*2*np.pi/count
        radius = b.R0+r*np.cos(theta)-d*r*r*np.sin(theta)**2/b.A
        return np.sqrt(b.R0**2-r[:, 0]**2)*np.mean(1/radius, axis=1)

    y = np.linspace(0, 1.3, 129)
    fit = Polynomial.fit(y, factor(y, 256), 8).convert() if d else Polynomial([1.])
    y = np.linspace(0, 1, 501)
    if np.max(abs(factor(y, 1024)/fit(y)-1)) > 1e-8:
        raise ArithmeticError("Inaccurate orbit field fit.")
    theta = np.arange(8192)*2*np.pi/8192
    c, s = np.cos(theta), np.sin(theta)
    radius = b.R0+b.A*(c-d*s**2)
    length2 = b.A**2*((k*c)**2+(s*(1+2*d*c))**2)
    current = 2*np.pi*b.B0*fit(1.)*np.mean(length2/radius)/(mu_0*b.Q)

    def horner(poly):
        expr = "0."
        for coef in poly.coef[::-1]:
            expr = f"({coef:.17e}+t*{expr})"
        return expr

    header = f"""#define SHAPED_ORBITS
#define KAPPA ({float(k)})
#define TRI ({float(d)})
static inline double correction(double t) {{return {horner(fit)};}}
static inline double flux(double t) {{return {horner(fit.integ())};}}
static inline double radius2(double dr, double z, double a) {{
    double l=z/KAPPA, u=dr+TRI*l*l/a;
    return u*u+l*l;
}}
"""
    return header, current


def verify_orbits(full=False):
    """Reintegrate a paired subset, or all 72 ensembles, at fixed physical duration."""
    from benchmarks.sorokina_density import integrator
    archive = json.loads(ARCHIVE.read_text())
    indices = list(range(len(b.X))) if full else [2, 6]
    for group in archive["groups"]:
        k, d = group["elongation"], group["triangularity"]
        if not full and (k, d) not in ((1.7, -.4), (1.7, .4), (2., 0.)):
            continue
        header, current = orbit_field(k, d)
        axis = b.Q if group["geometry_mode"] == "fixed_q" else b.Q/(IP/current)
        with integrator(profiles=True, shape_header=header) as solve:
            for old in group["orbits"] if full else group["orbits"][:1]:
                new = b.ensemble(solve, x=b.X[indices], seed=old["seed"], q_axis=axis,
                                 fields={"inward": ER})
                for shot in b.SHOTS:
                    for source in b.MODES:
                        for component in ("phi", "z"):
                            def velocity(run):
                                return b.orbit_samples({"orbits": [run]}, shot, source, "inward", component)[0]
                            np.testing.assert_allclose(velocity(new), velocity(old)[indices], atol=.1, rtol=0)
                print("Verified", group["geometry_mode"], k, d, old["seed"], flush=True)


def comparison():
    archive = json.loads(ARCHIVE.read_text())
    expected = dict(b.REFERENCE, edge_er_V_m=ER, fixed_current_A=IP)
    if archive["reference"] != expected:
        raise ValueError("Orbit source or machine parameters changed.")
    rows = {}
    for group in archive["groups"]:
        mode, k, d = (group[name] for name in ("geometry_mode", "elongation", "triangularity"))
        runs = group["orbits"]
        if [r["seed"] for r in runs] != [32, 75, 211, 646] or any(
                r["x"] != b.X.tolist() or r["markers_per_point"] != 1024 or r["transits"] != 6
                or r["steps_per_gyro"] != 16 or r["every"] != 7 or r["intervals"] != 8192 for r in runs):
            raise ValueError("Mismatched full-orbit grid or sampling.")
        for shot in b.SHOTS:
            raw = b.PROFILES[shot]
            profiles = KineticProfiles(b.RHO, np.array(raw["nD_1e19_m3"])*1e19, raw["Ti_keV"])
            for source in b.MODES:
                model = collisionless_midplane(
                    major_radius_m=b.R0, minor_radius_m=b.A, field_T=b.B0, q=b.Q, edge_er_V_m=ER,
                    ion_mass_kg=b.MASS, x=b.X, profiles=profiles, source_mode=source,
                    geometry_mode=mode, elongation=k, triangularity=d, plasma_current_A=IP)
                if mode == "fixed_current":
                    for run in runs:
                        np.testing.assert_allclose(model["q_axis"], run["q_axis"], rtol=1e-8)
                for component in ("phi", "z"):
                    samples = b.orbit_samples(group, shot, source, "inward", component)/1000
                    theory = np.array(model["v"+component+"_m_s"], float)/1000
                    mean = samples.mean(axis=0)
                    if not np.isfinite([*samples, theory]).all():
                        raise ValueError("Unavailable velocity on comparison grid.")
                    rows[mode, k, d, shot, source, component] = dict(
                        reduced=theory, orbit=mean, sd=samples.std(axis=0, ddof=1),
                        rmse=np.sqrt(np.mean((mean-theory)**2)))
    if set(rows) != {(m, k, d, s, src, c) for m in CONSTRAINTS for k, d in SHAPES
                     for s in b.SHOTS for src in b.MODES for c in ("phi", "z")}:
        raise ValueError("Incomplete shaping scan.")
    return rows


def plot(rows, folder):
    from matplotlib import pyplot as plt
    folder.mkdir(parents=True, exist_ok=True)
    for label, shapes in (("elongation", [(k, 0.) for k in (1., 1.7, 2.)]),
                          ("triangularity", [(1.7, d) for d in (-.4, 0., .4)])):
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, sharey="row")
        for i, shot in enumerate(b.SHOTS):
            for j, mode in enumerate(CONSTRAINTS):
                ax = axes[i, j]
                for (k, d), color, marker in zip(shapes, ("#16659a", "#b24915", "#257557"), ("o", "s", "^")):
                    row = rows[mode, k, d, shot, "profiles", "phi"]
                    name = f"κ = {k:g}" if label == "elongation" else f"δ = {d:g}"
                    ax.plot(b.X, row["reduced"], color=color, label=name, lw=1.6)
                    ax.errorbar(b.X, row["orbit"], yerr=row["sd"], fmt=marker, ms=5,
                                color=color, mfc="white", capsize=2)
                ax.axhline(0, color=".45", lw=.7)
                ax.axvline(0, color=".45", lw=.7)
                ax.grid(alpha=.16)
                ax.set_xticks(b.X[::2])
                ax.set_title(f"JET #{shot}   /   " + ("Fixed q₀ = 1" if not j else "Fixed Ip = 3.5 MA"))
                if not j:
                    ax.set_ylabel("Toroidal velocity (km/s)")
                if i:
                    ax.set_xlabel("Inboard    ←    x = (R − R₀)/a    →    Outboard")
        fig.suptitle(label.capitalize()+" scan  ·  "+("δ = 0" if label == "elongation" else "κ = 1.7"),
                     fontsize=16, y=.99)
        fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center",
                   bbox_to_anchor=(.5, .95), ncol=3, frameon=False)
        fig.text(.5, .02, "Lines connect HI-FNS samples. Symbols show full-orbit means ± one seed SD. "
                 "Both density and Ti vary.", ha="center")
        fig.tight_layout(rect=(0, .05, 1, .91))
        fig.savefig(folder / f"kinetic-{label}.png", dpi=160)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot-dir", type=Path)
    parser.add_argument("--json", type=Path, help="Save all profiles in km/s")
    parser.add_argument("--verify-orbits", choices=("subset", "all"), help="Reintegrate with a C99 compiler")
    args = parser.parse_args()
    if args.verify_orbits:
        verify_orbits(args.verify_orbits == "all")
    rows = comparison()
    print("shot  constraint       κ     δ    reduced/orbit at x=+0.4    RMSE φ     RMSE z  (km/s)")
    for (mode, k, d, shot, source, component), row in rows.items():
        if source == "profiles" and component == "phi":
            z = rows[mode, k, d, shot, source, "z"]
            print(f"{shot} {mode:14} {k:4.1f} {d:5.1f}   {row['reduced'][6]:8.3f} / {row['orbit'][6]:8.3f}"
                  f"          {row['rmse']:6.3f}     {z['rmse']:6.3f}")
    if args.plot_dir:
        plot(rows, args.plot_dir)
    if args.json:
        records = [dict(constraint=m, kappa=k, delta=d, shot=s, source=src, component=c, **row)
                   for (m, k, d, s, src, c), row in rows.items()]
        args.json.write_text(json.dumps(dict(x=b.X.tolist(), units="km/s", rows=records),
                                       default=lambda a: a.tolist(), allow_nan=False, indent=2)+"\n")
