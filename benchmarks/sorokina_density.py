"""Section 5 of Sorokina & Ilgisonis (2012). Run with python -m benchmarks.sorokina_density."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import ctypes
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc

from benchmarks.sorokina_rotation import A, B0, ER, GYRO, Q, R0, TI, VT, reduced

X = np.linspace(-1, 1, 11)
CASES = {"off_plus": (0., 1), "off_minus": (0., -1), "on_plus": (ER, 1), "on_minus": (ER, -1)}
RUNS = [dict(power=9, transits=2), dict(power=9, transits=2, steps_per_gyro=32), dict(power=9, transits=4),
        *(dict(power=10, transits=6, seed=seed) for seed in (32, 75, 211, 646))]
REFERENCE = dict(doi="10.1134/S1063780X12040071", figure=8, major_radius_m=R0, minor_radius_m=A,
                 field_T=B0, q=Q, ti_keV=TI, thermal_speed_m_s=VT, edge_er_V_m=ER,
                 masses="proton", charges_e=[1, -1], flux_unit="nA vT", source="max(0,1-r²/a²)²",
                 boundary="extended analytic fields, no absorbing wall")


@contextmanager
def integrator(*, profiles=False, shape_header=None):
    """Build the optional Cartesian verification code in a private directory."""
    with tempfile.TemporaryDirectory() as folder:
        so = Path(folder) / "orbit.so"
        include = []
        if shape_header is not None:
            header = Path(folder) / "shape.h"
            header.write_text(shape_header)
            include = ["-include", str(header)]
        subprocess.run(["cc", *include, "-std=c99", "-O3", "-march=native", "-fno-math-errno", "-ffp-contract=off",
                        "-shared", "-fPIC", str(Path(__file__).with_name("sorokina_orbit.c")), "-lm", "-o", str(so)],
                       check=True)
        lib = ctypes.CDLL(str(so))
        solve = lib.profile_weights if profiles else lib.orbit_weights
        array = np.ctypeslib.ndpointer(np.float64, ndim=2, flags="C_CONTIGUOUS")
        solve.argtypes = [ctypes.c_size_t, array, array] + [ctypes.c_double]*7 + [ctypes.c_int]*2
        if profiles:
            solve.argtypes += [array, array, ctypes.c_int, ctypes.c_int]
        solve.restype = None
        yield solve


def ensemble(solve, *, x=X, power=10, seed=2012, steps_per_gyro=16, transits=4):
    """Common samples for all four cases, mirrored between charges to reduce noise."""
    x = np.asarray(x, float)
    if (x.ndim != 1 or not len(x) or not np.all(abs(x) <= 1) or power < 1
            or steps_per_gyro < 4 or transits <= 0):
        raise ValueError("Invalid orbit grid, sampling or integration window.")
    u = qmc.Sobol(3, scramble=True, seed=seed).random_base2(power-1)
    v = ndtri(u)/np.sqrt(2)
    initial = np.vstack([v, -v])
    dt = -2*np.pi/(steps_per_gyro*GYRO)
    steps = round(2*np.pi*Q*R0*transits/(VT*abs(dt)))
    if not 1 <= steps < 2**31:
        raise ValueError("The orbit integration window is out of range.")
    record = dict(x=x.tolist(), markers_per_point=len(initial), seed=seed, steps_per_gyro=steps_per_gyro,
                  transits=transits, duration_s=abs(dt)*steps, cases={})

    def run_case(pair):
        field, charge = pair
        velocity = np.ascontiguousarray(initial * [1, charge, charge])
        output = np.zeros((len(x), len(initial), 4))
        for position, weights in zip(x, output):
            solve(len(velocity), velocity, weights, R0, A, Q, R0+A*position, dt*VT,
                  charge*GYRO/VT, field/(A*B0*VT), steps, steps_per_gyro)
        if not np.isfinite(output).all():
            raise ArithmeticError("Invalid orbit moment or invariant.")
        result = dict(max_energy_error_over_T=float(output[:, :, 2].max()),
                      max_Pphi_error_over_mR0vT=float(output[:, :, 3].max()))
        for i, source in enumerate(("uniform", "peaked")):
            w = output[:, :, i]
            # The local isotropic Maxwellian has exactly zero first moment.
            correction = w - (1. if i == 0 else (1.-x[:, None]**2)**2)
            flux = (correction @ velocity)/len(initial)
            result[source] = dict(density_over_nA=w.mean(axis=1).tolist(),
                                  phi=flux[:, 1].tolist(), z=flux[:, 2].tolist())
        return result

    with ThreadPoolExecutor(max_workers=2) as pool:
        record["cases"] = dict(zip(CASES, pool.map(run_case, CASES.values())))
    return record


def calculate(path):
    """Checkpoint each complete four-case run. Resume compatible partial results."""
    data = json.loads(path.read_text()) if path.exists() else dict(reference=REFERENCE, plan=RUNS, orbits=[])
    if data.get("reference") != REFERENCE or data.get("plan") != RUNS:
        raise ValueError("Different benchmark configuration. Choose a fresh output file.")
    with integrator() as solve:
        for params in RUNS[len(data["orbits"]):]:
            data["orbits"].append(ensemble(solve, **params))
            temp = path.with_suffix(".part")
            temp.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
            temp.replace(path)
            print(f"Saved {len(data['orbits'])}/{len(RUNS)} orbit ensembles", flush=True)
    return data


def moments(run, component="phi", source="peaked"):
    """Combine the two signed species within each scramble, retaining covariance."""
    values = {name: np.asarray(case[source][component]) for name, case in run["cases"].items()}
    for prefix in ("on", "off"):
        pos, neg = values[prefix+"_plus"], values[prefix+"_minus"]
        values[prefix+"_difference"] = pos - neg
        values[prefix+"_sum"] = pos + neg
        values[prefix+"_field"] = (pos + neg)/2
    values["current_change"] = values["on_difference"] - values["off_difference"]
    return values


def theory(x, component="phi", share=1.):
    values = {}
    for prefix, field in (("off", 0.), ("on", ER)):
        k = reduced(x, edge_er_V_m=field, peaked_fraction=share)
        for term in ("plus", "minus", "difference", "sum", "field"):
            values[prefix+"_"+term] = np.asarray(k["flux"][component+"_"+term])
    values["current_change"] = values["on_difference"] - values["off_difference"]
    return values


def comparison(data, component="phi", source="peaked"):
    runs = data["orbits"]
    if (data["reference"] != REFERENCE or data["plan"] != RUNS or len(runs) != len(RUNS)
            or any(row["x"] != X.tolist() for row in runs)):
        raise ValueError("The archive is incomplete or uses different benchmark settings.")
    expected = theory(X, component, 1. if source == "peaked" else 0.)
    samples = [moments(run, component, source) for run in runs[3:]]
    result = {}
    for name, model in expected.items():
        values = np.stack([sample[name] for sample in samples])
        mean = values.mean(axis=0)
        error = mean - model
        result[name] = dict(model=model.tolist(), full=mean.tolist(), spread=values.std(axis=0).tolist(),
                            rmse_interior=float(np.sqrt(np.mean(error[1:-1]**2))),
                            max_abs_edge=float(np.max(abs(error[[0, -1]]))))
    return result


def plot(data, path):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    curves = comparison(data)
    fine = np.linspace(-1, 1, 401)
    smooth = theory(fine)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.0), sharex=True)
    fig.subplots_adjust(left=.10, right=.97, top=.81, bottom=.13, hspace=.36, wspace=.22)
    fig.text(.055, .94, "How a peaked source changes toroidal flow", fontsize=19, weight="bold", color="#152e42")
    fig.text(.055, .895, "Isothermal Maxwellian    ·    n₀/nA = (1 − x²)²    ·    Equal masses, opposite charges",
             fontsize=11, color="#465869")
    colors = {"off": "#16756f", "on": "#b34027"}
    labels = [("plus", "Positive particles", r"$F_+$"), ("minus", "Negative particles", r"$F_-$"),
              ("difference", "Charge current", r"$F_+ - F_-$"), ("field", "Common flow", r"$(F_+ + F_-)/2$")]
    for ax, (term, title, label) in zip(axes.flat, labels):
        for prefix, style, marker in (("off", "--", "o"), ("on", "-", "D")):
            key = prefix + "_" + term
            row = curves[key]
            ax.plot(fine, smooth[key], color=colors[prefix], ls=style, lw=1.9, zorder=2)
            ax.errorbar(X, row["full"], yerr=row["spread"], color=colors[prefix], fmt=marker,
                        ms=6 if prefix == "off" else 3.8, capsize=2, elinewidth=1,
                        mfc="white" if prefix == "off" else colors[prefix], zorder=3)
        ax.set_title(title, loc="left", fontsize=12, pad=8, color="#152e42", weight="bold")
        ax.set_ylabel(label, fontsize=12)
        ax.axhline(0, color="#87949e", lw=.75, zorder=0)
        ax.axvline(0, color="#87949e", lw=.75, zorder=0)
        ax.grid(alpha=.16)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlim(-1.045, 1.045)
        ax.set_xticks([-1, -.6, -.2, 0, .2, .6, 1])
    for ax in axes[-1]:
        ax.set_xlabel("Inboard     ←     x = (R − R₀)/a     →     Outboard")
    handles = [Line2D([], [], color=colors["off"], ls="--", marker="o", mfc="white", label="Zero field"),
               Line2D([], [], color=colors["on"], marker="D", ms=4, label="Inward field, 17.99 kV/m at edge")]
    fig.legend(handles=handles, loc="upper left", frameon=False, ncol=2, bbox_to_anchor=(.045, .885))
    fig.text(.57, .852, "Lines  ·  reduced model      Points  ·  full orbits ± 1 SD", fontsize=10, color="#465869")
    fig.text(.055, .037, "F± = n±Vφ,± / (nA vT)     ·     Sorokina & Ilgisonis (2012), Fig. 8 parameters     ·     "
             "HI-FNS calculations", fontsize=10, color="#465869")
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=Path(__file__).with_name("results")/"sorokina-density.json")
    parser.add_argument("--run", action="store_true", help="Calculate or resume an orbit archive (requires cc).")
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--summary", type=Path, help="Write numerical comparisons including the uniform control.")
    args = parser.parse_args()
    if args.run:
        args.archive.parent.mkdir(parents=True, exist_ok=True)
        data = calculate(args.archive)
    else:
        data = json.loads(args.archive.read_text())
    cases = {source: {direction: comparison(data, direction, source) for direction in ("phi", "z")}
             for source in ("uniform", "peaked")}
    if args.summary:
        args.summary.write_text(json.dumps(dict(x=X.tolist(), **cases), allow_nan=False, indent=2)+"\n")
    if args.plot:
        plot(data, args.plot)
    for key, result in cases["peaked"]["phi"].items():
        print(f"{key:20} interior RMSE {result['rmse_interior']:.6f}   max edge error {result['max_abs_edge']:.6f}")


if __name__ == "__main__":
    main()
