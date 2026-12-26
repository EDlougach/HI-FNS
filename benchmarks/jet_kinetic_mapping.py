"""JET force-balance sensitivity test on an analytic, current-constrained equilibrium."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.constants import mu_0
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator

from benchmarks import sorokina_temperature as b
from benchmarks.sorokina_density import integrator
from rotation_kinetic import KineticProfiles, collisionless_midplane, electric_coefficient

K, D, B, IP, Q = 1.6, .25, 3.3, 3.5e6, 1.
SEEDS = (32, 75, 211, 646)
ARCHIVE = Path(__file__).parent / "results" / "jet-mapped"
Y = np.linspace(0., 1., 4097)


def equilibrium():
    """Orbit-side direct contour integral and edge normalization."""
    c = np.cos(np.arange(256)*2*np.pi/256)
    r = b.A*np.sqrt(Y[:, None])
    R = b.R0+r*c-D*r*r/b.A*(1-c*c)
    inv = (b.R0/R).mean(axis=1)
    phi = cumulative_trapezoid(inv, Y, initial=0.)
    h = np.sqrt(1-Y*(b.A/b.R0)**2)*inv
    metric = (K*c)**2+(1-c*c)*(1+2*D*c)**2
    edge = 2*np.pi*B*b.A**2*h[-1]*np.mean(metric/R[-1])/(mu_0*IP)
    return phi/phi[-1], h/(Q+(edge-Q)*Y), edge


PHI, F, EDGE = equilibrium()


def source(y):
    return b.source_values(np.interp(y, Y, PHI))


def field(shot):
    """Outboard radial force balance with Vz = 0 and co-current angular velocity."""
    raw = b.PROFILES[shot]
    r = np.arange(1, 101)/100
    y = r*r
    z = np.interp(y, Y, PHI)
    dz = np.interp(y, Y, np.gradient(PHI, Y, edge_order=2))
    curve = PchipInterpolator(b.RHO**2, np.array([raw[key] for key in
                              ("nD_1e19_m3", "Ti_keV", "omega_krad_s")]).T)
    n, t, omega = curve(z).T
    dn, dt, _ = curve(z, 1).T
    pressure = 2000*r*dz*(dt+t*dn/n)/b.A
    flow = 1000*omega*B*K*b.A*r*np.interp(y, Y, F)
    return pressure+flow


def table(name, primitive, values):
    """C linear interpolation plus its exact primitive. Hold coefficients outside the LCFS."""
    n = len(values)-1
    def array(v):
        return ",".join(format(a, ".17g") for a in v)
    return f"""
static const double {name}_v[] = {{{array(values)}}};
static const double {name}_p[] = {{{array(cumulative_trapezoid(values, Y, initial=0.))}}};
static inline double {name}(double y) {{
    if (y >= 1.) return {name}_v[{n}];
    double s = y*{n};
    int i = (int)s;
    return {name}_v[i]+(s-i)*({name}_v[i+1]-{name}_v[i]);
}}
static inline double {primitive}(double y) {{
    int i = y >= 1. ? {n} : (int)(y*{n});
    return {name}_p[i]+.5*(y-(double)i/{n})*({name}_v[i]+{name}(y));
}}
"""


def header(er):
    return f"""#define SHAPED_ORBITS
#define PROFILE_ER
#define KAPPA {K}
#define TRI {D}
static inline double radius2(double dr,double z,double a) {{
    double l=z/KAPPA, u=dr+TRI*l*l/a;
    return u*u+l*l;
}}
""" + table("correction", "flux", F) + table("electric", "potential", er)


def inputs(shot):
    values = field(shot)
    return dict(edge_er_V_m=float(values[-1]), er_interior_V_m=values[:-1].tolist())


def reduced(shot, x, *, mapped=True, linear=False):
    raw = b.PROFILES[shot]
    profiles = KineticProfiles(b.RHO, np.array(raw["nD_1e19_m3"])*1e19, raw["Ti_keV"])
    return collisionless_midplane(
        major_radius_m=b.R0, minor_radius_m=b.A, field_T=B, q=Q, ion_mass_kg=b.MASS,
        x=x, geometry_mode="mapped_current", elongation=K, triangularity=D,
        plasma_current_A=IP, source_coordinate="toroidal_flux" if mapped else "minor",
        source_mode="profiles", profiles=profiles,
        **(dict(edge_er_V_m=-10000.) if linear else inputs(shot)))


def run(shot, seed, *, steps=16, transits=6, power=10, x=b.X):
    values = field(shot).tolist()
    er = electric_coefficient(values[-1], values[:-1], Y)
    with integrator(profiles=True, shape_header=header(er)) as solve:
        result = b.ensemble(solve, x=x, power=power, seed=seed, fields={"profile": 1.},
                            steps_per_gyro=steps, transits=transits, field_T=B, source=source)
    # The common source table has two columns per shot. Retain only the matched field.
    case = result["cases"].pop("profile")
    result.pop("cases")
    result.update(shot=shot, moments=case.pop("shots")[shot]["profiles"], **case)
    return result


def reference(shot):
    return dict(shot=shot, source=b.PROFILES[shot], kappa=K, delta=D, field_T=B, current_A=IP,
                R0=b.R0, a=b.A, q_axis=Q, pitch_edge=EDGE, **inputs(shot))


def generate(job):
    shot, seed = job
    data = run(shot, seed)
    data["reference"] = reference(shot)
    path = ARCHIVE/f"{shot}-{seed}.json"
    path.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
    print(path, flush=True)


def refine(shot):
    samples = [run(shot, 2012, power=9, steps=steps, transits=n, x=[-.4, .4])
               for steps, n in ((16, 6), (32, 6), (16, 12))]
    (ARCHIVE/f"{shot}-checks.json").write_text(json.dumps(samples, allow_nan=False, indent=2)+"\n")


def velocity(data, component):
    m = data["moments"]
    speed = b.VREF*np.sqrt(b.PROFILES[data["shot"]]["Ti_keV"][0]/b.TREF)
    return speed*np.array(m[component])/m["density_over_nA"]/1000


def compare():
    results = {}
    for shot in b.SHOTS:
        runs = [json.loads((ARCHIVE/f"{shot}-{seed}.json").read_text()) for seed in SEEDS]
        checks = json.loads((ARCHIVE/f"{shot}-checks.json").read_text())
        for seed, run_data in zip(SEEDS, runs):
            ref = run_data["reference"]
            if (run_data["seed"] != seed or run_data["x"] != b.X.tolist()
                    or run_data["markers_per_point"] != 1024 or run_data["shot"] != shot
                    or run_data["steps_per_gyro"] != 16 or run_data["transits"] != 6
                    or ref["source"] != b.PROFILES[shot]):
                raise ValueError("Orbit grid, sampling or JET source changed.")
            for key, value in reference(shot).items():
                if key not in ("shot", "source"):
                    np.testing.assert_allclose(ref[key], value, rtol=1e-10, atol=1e-7)
        if [(a["steps_per_gyro"], a["transits"]) for a in checks] != [(16, 6), (32, 6), (16, 12)] or any(
                a["shot"] != shot or a["x"] != [-.4, .4] or a["seed"] != 2012 for a in checks):
            raise ValueError("Unexpected refinement cases.")
        model = reduced(shot, b.X)
        np.testing.assert_allclose(np.square(model["source_radius"]), np.interp(b.X**2, Y, PHI), atol=1e-8)
        np.testing.assert_allclose(model["safety_factor"],
                                   (Q+(EDGE-Q)*b.X**2)/np.sqrt(1-(b.X*b.A/b.R0)**2))
        result = results[shot] = dict(field_samples=inputs(shot), x=b.X.tolist(), rho_tor=model["source_radius"],
                                      field_V_m=model["radial_field_V_m"], q=model["safety_factor"],
                                      max_response=max(model["field_parameter"]),
                                      energy_error=max(r["max_energy_error_over_Tref"] for r in runs),
                                      momentum_error=max(r["max_Pphi_error_over_mR0vref"] for r in runs))
        unmapped = reduced(shot, b.X, mapped=False)
        linear = reduced(shot, b.X, linear=True)
        for comp in ("phi", "z"):
            key = "v"+comp+"_m_s"
            theory = np.array(model[key], float)/1000
            samples = np.array([velocity(r, comp) for r in runs])
            mean = samples.mean(axis=0)
            base, fine, long = [velocity(r, comp) for r in checks]
            result[comp] = dict(reduced=theory.tolist(), orbit=mean.tolist(),
                                sd=samples.std(axis=0, ddof=1).tolist(),
                                rmse=float(np.sqrt(np.mean((mean-theory)**2))),
                                unmapped_source=(np.array(unmapped[key])/1000).tolist(),
                                linear_field=(np.array(linear[key])/1000).tolist(),
                                dt_change=(fine-base).tolist(), window_change=(long-base).tolist())
    return results


def plot(results, path):
    from matplotlib import pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 7))
    for shot, color in zip(b.SHOTS, ("#006782", "#b24d1a")):
        axes[0, 0].plot(np.linspace(0, 1, 101), np.r_[0., field(shot)]/1000,
                        color=color, label="#"+shot)
    axes[0, 0].set(xlabel="Outboard r/a", ylabel="Outward Eᵣ (kV/m)", title="Force-balance estimate")
    axes[0, 0].legend()
    ax = axes[0, 1]
    ax.plot(np.sqrt(Y), (Q+(EDGE-Q)*Y)/np.sqrt(1-Y*(b.A/b.R0)**2), color="#006782")
    ax.set(xlabel="r/a", ylabel="Field-line q", title="Current-constrained analytic equilibrium")
    side = ax.twinx()
    side.plot(np.sqrt(Y), 100*(np.sqrt(PHI)-np.sqrt(Y)), color="#b24d1a", ls="--")
    side.set_ylabel("100 × (ρtor − r/a)", color="#b24d1a")
    for ax, shot in zip(axes[1], b.SHOTS):
        row = results[shot]["phi"]
        ax.plot(b.X, row["reduced"], color="#006782", lw=2, label="HI-FNS")
        ax.errorbar(b.X, row["orbit"], yerr=row["sd"], color="#b24d1a", fmt="o",
                    capsize=3, ms=5, label="Full orbit ± 1 SD")
        ax.plot(b.X, row["linear_field"], color="#646477", ls="--", label="Linear field control")
        ax.set(title="JET #"+shot, xlabel="Inboard   ←   x   →   Outboard", ylabel="Toroidal velocity (km/s)")
        ax.legend(fontsize=9, loc="upper left")
        ax.axvline(0, color=".55", lw=.7)
    for ax in axes.flat:
        ax.grid(alpha=.2)
        ax.axhline(0., color=".5", lw=.7)
    fig.suptitle("JET kinetic comparison   /   3.5 MA, 3.3 T", fontsize=16)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    if args.refine:
        ARCHIVE.mkdir(exist_ok=True)
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(refine, b.SHOTS))
    if args.generate:
        ARCHIVE.mkdir(exist_ok=True)
        with ThreadPoolExecutor(3) as pool:
            list(pool.map(generate, [(s, n) for n in SEEDS for s in b.SHOTS]))
    if args.plot or args.json or not (args.generate or args.refine):
        results = compare()
        if args.json:
            args.json.write_text(json.dumps(results, indent=2, allow_nan=False)+chr(10))
        if args.plot:
            plot(results, args.plot)
        for shot, result in results.items():
            for component in ("phi", "z"):
                v = result[component]
                print(shot, component, "km/s, RMS", round(v["rmse"], 3),
                      "dt", np.round(v["dt_change"], 3), "window", np.round(v["window_change"], 3))
                print("HI-FNS", np.round(v["reduced"], 2))
                print("Orbit ", np.round(v["orbit"], 2))
