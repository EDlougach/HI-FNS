"""Compare local kinetic moments with Cartesian orbits for two JET source shapes."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.constants import elementary_charge, physical_constants
from scipy.interpolate import PchipInterpolator
from scipy.special import ndtri
from scipy.stats import qmc

from benchmarks.sorokina_density import integrator

ROOT = Path(__file__).parent
ARCHIVE = ROOT / "results" / "sorokina-temperature.json"
SHOTS = ("94980", "96713")
PROFILES = json.loads((ROOT / "examples" / "jet-rotation-profiles.json").read_text())
RHO = np.linspace(0., 1., 21)
X = np.arange(-4, 5)/5
MODES = ("uniform", "density", "temperature", "profiles")
FIELDS = {"off": 0., "inward": -10000.}
R0, A, B0, Q = 2.96, 1., 3.45, 1.
MASS = physical_constants["deuteron mass"][0]
TREF = 6.4
VREF = np.sqrt(2e3 * elementary_charge * TREF / MASS)
RUNS = [dict(power=9, transits=2), dict(power=9, transits=2, steps_per_gyro=32),
        dict(power=9, transits=2, every=1, intervals=16384), dict(power=9, transits=6),
        *(dict(power=p, transits=6, seed=seed) for p in (10, 12) for seed in (32, 75, 211, 646)),
        dict(power=9, transits=12), dict(power=9, transits=6, field_T=3.3)]
REFERENCE = dict(major_radius_m=R0, minor_radius_m=A, field_T=B0, q=Q, edge_er_V_m=FIELDS,
                 ion="D+", mass_kg=MASS, reference_keV=TREF, flux_unit="nA vT(axis)",
                 source="10.1088/1361-6587/ac1567, HI-FNS digitization, PCHIP in rho^2",
                 boundary="zero source outside, extended fields, no absorbing wall",
                 rho=RHO.tolist(), x=X.tolist(), modes=list(MODES),
                 inputs={shot: {key: PROFILES[shot][key] for key in ("nD_1e19_m3", "Ti_keV")}
                         for shot in SHOTS})


def source_values(y):
    """Independent orbit source lookup. Columns are g1, T1/Tref, g2, T2/Tref."""
    columns = []
    for shot in SHOTS:
        n = np.asarray(PROFILES[shot]["nD_1e19_m3"])
        t = np.asarray(PROFILES[shot]["Ti_keV"])
        columns.extend([n/n[0], t/TREF])
    return PchipInterpolator(RHO**2, np.column_stack(columns), extrapolate=False)(y)


def maxwellian(speed2, t):
    return np.exp(-speed2/t) / t**1.5


def ensemble(solve, *, x=X, power=10, seed=2012, steps_per_gyro=16, transits=6,
             every=7, intervals=8192, field_T=B0, fields=FIELDS, q_axis=Q, source=source_values):
    x = np.asarray(x, float)
    if (x.ndim != 1 or not len(x) or not np.all(abs(x) <= 1) or power < 1 or steps_per_gyro < 4
            or not 1 <= intervals <= 10**6 or every < 1 or transits <= 0 or field_T <= 0):
        raise ValueError("Invalid orbit grid or sampling.")
    gyro = elementary_charge * field_T / MASS
    dt = -2*np.pi/(steps_per_gyro*gyro)
    steps = round(2*np.pi*Q*R0*transits/(VREF*abs(dt)))
    if not every <= steps < 2**31:
        raise ValueError("Invalid orbit integration window.")
    u = qmc.Sobol(4, scramble=True, seed=seed).random_base2(power-1)
    normals = ndtri(u[:, :3]) / np.sqrt(2.)
    table = np.ascontiguousarray(source(np.linspace(0., 1., intervals+1)))
    if table.shape != (intervals+1, 4) or not np.all(np.isfinite(table) & (table > 0)):
        raise ValueError("The orbit table requires two positive density and temperature pairs.")
    axis_t = table[0, 1::2]
    local = source(x*x)
    count = 2**power

    def run(field):
        values = np.empty((len(x), 2, 4, 3))
        maxima = np.zeros(2)
        outside = []
        for i, (position, source) in enumerate(zip(x, local)):
            # Sample both local and hot-core tails, paired in opposite directions.
            hot, cold = max(axis_t), max(source[1::2])
            v = normals * np.sqrt(np.where(u[:, 3:] < .5, hot, cold))
            velocity = np.ascontiguousarray(np.vstack([v, -v]))
            speed2 = np.sum(velocity**2, axis=1)
            proposal = .5*(maxwellian(speed2, hot) + maxwellian(speed2, cold))
            invariants = np.zeros((count, 4))
            sums = np.zeros((count, 9))
            solve(count, velocity, invariants, R0, A, q_axis, R0+A*position, dt*VREF,
                  gyro/VREF, field/(A*field_T*VREF), steps, steps_per_gyro, table, sums, intervals, every)
            maxima = np.maximum(maxima, invariants[:, 2:].max(axis=0))
            sums /= steps//every
            outside.append(float(sums[:, 8].mean()))
            for j, (g, t) in enumerate(source.reshape(2, 2)):
                # Subtract the analytically known local isotropic moment before
                # integrating the perturbation. All four controls share markers.
                iso, varying = maxwellian(speed2, axis_t[j]), maxwellian(speed2, t)
                baseline = np.column_stack([iso, g*iso, varying, g*varying])
                delta = (sums[:, 4*j:4*j+4]-baseline)/proposal[:, None]
                values[i, j, :, 0] = [1., g, 1., g] + delta.mean(axis=0)
                values[i, j, :, 1:] = delta.T @ velocity[:, 1:] / (count*np.sqrt(axis_t[j]))
        if not np.isfinite(values).all() or not np.isfinite(maxima).all() or np.any(values[..., 0] <= 0):
            raise ArithmeticError("Invalid orbit moment or invariant.")
        return dict(max_energy_error_over_Tref=float(maxima[0]), max_Pphi_error_over_mR0vref=float(maxima[1]),
                    outside_sample_fraction=outside,
                    shots={shot: {mode: dict(zip(("density_over_nA", "phi", "z"), values[:, j, k].T.tolist()))
                                   for k, mode in enumerate(MODES)} for j, shot in enumerate(SHOTS)})

    with ThreadPoolExecutor(max_workers=2) as pool:
        cases = dict(zip(fields, pool.map(run, fields.values())))
    return dict(x=x.tolist(), markers_per_point=count, seed=seed, transits=transits, duration_s=abs(dt)*steps,
                steps_per_gyro=steps_per_gyro, every=every, intervals=intervals, cases=cases,
                **({"field_T": field_T} if field_T != B0 else {}))


def calculate(path):
    data = json.loads(path.read_text()) if path.exists() else dict(reference=REFERENCE, plan=RUNS, orbits=[])
    if (data.get("reference") != REFERENCE or not isinstance(data.get("plan"), list)
            or data["plan"] != RUNS[:len(data["plan"])]
            or len(data["orbits"]) > len(data["plan"])):
        raise ValueError("Incompatible orbit archive. Choose a fresh path.")
    data["plan"] = RUNS
    path.parent.mkdir(exist_ok=True, parents=True)
    with integrator(profiles=True) as solve:
        for params in RUNS[len(data["orbits"]):]:
            data["orbits"].append(ensemble(solve, **params))
            temp = path.with_suffix(".part")
            temp.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
            temp.replace(path)
            print(f"Saved ensemble {len(data['orbits'])}/{len(RUNS)}", flush=True)
    return data


def reduced(shot, mode, field, x=X):
    from rotation_kinetic import KineticProfiles, collisionless_midplane

    raw = PROFILES[shot]
    profiles = KineticProfiles(RHO, np.asarray(raw["nD_1e19_m3"])*1e19, raw["Ti_keV"])
    return collisionless_midplane(major_radius_m=R0, minor_radius_m=A, field_T=B0, q=Q,
                                  edge_er_V_m=FIELDS[field], ion_mass_kg=MASS,
                                  x=x, source_mode=mode, profiles=profiles)


def orbit_samples(data, shot, mode, field, direction):
    """Form each replicate's velocity with its own relaxed density before averaging."""
    cases = [run["cases"][field]["shots"][shot][mode] for run in data["orbits"]]
    speed = VREF*np.sqrt(PROFILES[shot]["Ti_keV"][0]/TREF)
    return np.array([speed*np.asarray(case[direction])/case["density_over_nA"] for case in cases])


def statistics(samples, model):
    production = samples[8:12]
    mean = production.mean(axis=0)
    return dict(reduced=model.tolist(), full=mean.tolist(), spread=production.std(axis=0).tolist(),
                rmse=float(np.sqrt(np.mean((mean-model)**2))),
                max_step_change=float(np.max(abs(samples[1]-samples[0]))),
                max_weight_change=float(np.max(abs(samples[2]-samples[0]))),
                max_window_change=float(np.max(abs(samples[3]-samples[0]))),
                max_sampling_change=float(np.max(abs(samples[4:8].mean(axis=0)-mean))),
                max_long_window_change=float(np.max(abs(samples[12]-samples[3]))),
                change_at_3_3_T=(samples[13]-samples[3]).tolist())


def comparison(data):
    if (data["reference"] != REFERENCE or data["plan"] != RUNS or len(data["orbits"]) != len(RUNS)
            or any(row["x"] != X.tolist() or row["markers_per_point"] != 2**params["power"]
                   or row.get("field_T", B0) != params.get("field_T", B0)
                   or any(row[key] != params.get(key, default) for key, default in
                          dict(seed=2012, transits=6, steps_per_gyro=16, every=7, intervals=8192).items())
                   for row, params in zip(data["orbits"], RUNS))):
        raise ValueError("Incomplete or incompatible temperature benchmark.")
    output = dict(x=X.tolist(), velocity_unit="m/s", shots={})
    for shot in SHOTS:
        output["shots"][shot] = cases = {}
        for field in FIELDS:
            cases[field] = directions = {}
            theory = {mode: reduced(shot, mode, field) for mode in MODES}
            for direction in ("phi", "z"):
                key = "v" + direction + "_m_s"
                models = {m: np.asarray(v[key]) for m, v in theory.items()}
                samples = {m: orbit_samples(data, shot, m, field, direction) for m in MODES}
                for values in (models, samples):
                    # Difference paired within each scramble preserves covariance.
                    values["change_with_ti"] = values["profiles"] - values["density"]
                directions[direction] = {m: statistics(samples[m], models[m]) for m in models}
    return output


def plot(results, path):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.4), sharex=True, sharey="row")
    fig.subplots_adjust(left=.095, right=.965, top=.805, bottom=.14, wspace=.1, hspace=.22)
    fig.text(.05, .937, "How the ion temperature profile changes toroidal flow",
             fontsize=18, weight="bold", color="#153448")
    fig.text(.05, .898, "JET source shapes    ·    Deuterons in circular fields    ·    Edge electric field −10 kV/m",
             fontsize=11, color="#405768")
    fine = np.linspace(-.8, .8, 481)
    colors = {"density": "#945122", "profiles": "#006b6c", "change_with_ti": "#415298"}
    for column, shot in enumerate(SHOTS):
        rows = results["shots"][shot]["inward"]["phi"]
        curves = {m: np.array(reduced(shot, m, "inward", fine)["vphi_m_s"])/1000
                  for m in ("density", "profiles")}
        curves["change_with_ti"] = curves["profiles"] - curves["density"]
        for mode, curve in curves.items():
            ax = axes[int(mode == "change_with_ti"), column]
            row, color = rows[mode], colors[mode]
            ax.plot(fine, curve, color=color, ls="--" if mode == "density" else "-", lw=1.8)
            ax.errorbar(X, np.array(row["full"])/1e3, yerr=np.array(row["spread"])/1e3,
                        fmt="o" if mode != "density" else "s", ms=4.7, capsize=3, lw=1.2, color=color,
                        mfc="white", zorder=3)
        axes[0, column].set_title(f"JET #{shot}", color="#153448", loc="left", weight="bold")
        axes[1, column].set_xlabel("Inboard     ←     x = (R − R₀)/a     →     Outboard")
    for ax in axes.flat:
        ax.set_xticks(X)
        ax.set_xlim(-.84, .84)
        ax.axhline(0, lw=.8, color="#738390")
        ax.axvline(0, lw=.8, color="#738390")
        ax.grid(alpha=.14)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0, 0].set_ylabel("Toroidal ion velocity [km/s]")
    axes[1, 0].set_ylabel("Change from adding Ti(ρ) [km/s]")
    handles = [Line2D([], [], color=colors[key], lw=2, ls=style, label=label)
               for key, label, style in [("density", "n(ρ), fixed Ti(0)", "--"),
                                         ("profiles", "n(ρ) and Ti(ρ)", "-"),
                                         ("change_with_ti", "Paired difference", "-")]]
    fig.legend(handles=handles, ncol=3, loc="upper left", frameon=False, bbox_to_anchor=(.04, .887))
    fig.text(.05, .056, "Lines show the local model. Symbols show full-orbit means ± 1 SD across four scrambles.",
             fontsize=10, color="#405768")
    fig.text(.05, .029, "Positive velocity is co-current. The electric field and geometry are prescribed for this comparison.",
             fontsize=10, color="#405768")
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--run", action="store_true", help="Run or resume the orbit ensembles (requires cc).")
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--summary", type=Path)
    args = parser.parse_args()
    data = calculate(args.archive) if args.run else json.loads(args.archive.read_text())
    results = comparison(data)
    if args.plot:
        plot(results, args.plot)
    if args.summary:
        args.summary.write_text(json.dumps(results, allow_nan=False, indent=2)+"\n")
    for shot, cases in results["shots"].items():
        for field, values in cases.items():
            for direction, modes in values.items():
                print(f"{shot} {field} {direction} RMSE [m/s]",
                      "  ".join(f"{name} {row['rmse']:.1f}" for name, row in modes.items()))


if __name__ == "__main__":
    main()
