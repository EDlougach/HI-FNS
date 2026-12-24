"""Run the Stage 3 JET comparisons with the production steady balance solver.

python -m benchmarks.jet_stage3 [directory] [--scan]
Sources and conventions in docs/rotation/MOMENTUM_BALANCE.md.
"""

import argparse
from dataclasses import asdict, replace
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.constants import atomic_mass

from benchmarks.jet_momentum_balance import A, INPUT, R0, build_case, replay
from rotation_extensions import BalanceExtensions, BalanceInputs
from rotation_transport import solve_momentum_balance


# Signed cumulative thermal CX braking, Field et al. Figs. C3b and C4b.
CX_RADIUS = [0, .3, .5, .6, .7, .75, .8, .85, .9, .93, .95, .97, .99, 1.]
CX = {
    "94980": [0, .10, .12, .08, 0, -.14, -.31, -.59, -1.03, -1.5, -1.90, .35, 6.9, 6.9],
    "96713": [0, .10, .15, .11, 0, -.15, -.26, -.36, -.37, -.44, .55, 2.4, 4.7, 4.7],
}
# Independent, offline reference scores in krad/s, fixed mean chi then total time.
REFERENCE = {
    "94980": {"reference": (11.26037, 18.58310), "lowcore": (7.64726, 21.400),
              "weak": (10.42287, 22.1479), "weak_half": (9.90118, 22.5099),
              "slip_lowcore": (10.65466, 27.2926)},
    "96713": {"reference": (17.11289, 16.58966), "lowcore": (16.891, 14.0237),
              "weak": (14.09069, 13.76885), "weak_half": (14.49601, 13.81158),
              "slip_lowcore": (14.69324, 20.8967)},
}


def scenarios(scan):
    # Ratios parameterize the volume-normalized linear chi shape.
    yield "reference", "net", "reference", 1., 0.
    yield "layer", "net", "layer", 1., 0.
    yield "pinch_half", "net", "reference", 1., .5
    yield "lowcore", "net", "reference", 2., 0.
    yield "slip_lowcore", "net", "slip1", 2., 0.
    yield "weak", "net", "reference", 2., .125
    yield "weak_half", "net", "half_layer", 2., .125
    if scan:
        shapes = {"flat": 1., "lowcore": 2., "highcore": .5}
        for time, edge, shape, strength in product(
                ("net", "gross"), ("reference", "edge9", "slip1", "layer"), shapes, (0., .25, .5, .75, 1.)):
            yield f"grid_{time}_{edge}_{shape}_{strength}", time, edge, shapes[shape], strength


def compare(shot, data, *, count=480, scan=False):
    baseline = replay(shot, data, count)
    case = build_case(shot, data, count)
    case["transport"]["face_diffusivity_m2_s"] = [baseline["diffusivity_m2_s"]] * (count + 1)
    sample = case["samples"][0]
    s = np.array(baseline["rho"])
    obs = np.array(data["omega_krad_s"])
    f = np.linspace(0., 1., count + 1)
    centres = np.sqrt((f[1:]**2 + f[:-1]**2) / 2)
    volume = np.array(case["equilibrium"]["shell_volume_m3"])
    mass = 2 * atomic_mass
    inventory = volume * sample["background"]["thermal_ion_mass_density_kg_m3"] / mass
    tau_p = 2 * (3.18 / 10 if shot == "94980" else 3.71 / 11)
    weights = volume * np.maximum(np.interp(centres, s, data["local_Nm_m3"]), 0.)
    beam = .2 * inventory.sum() / tau_p * weights / weights.sum()
    inputs = BalanceInputs(R0, A, mass, tau_p, beam, mass * data["nD_1e19_m3"][-1] * 1e19,
                           np.interp(f, CX_RADIUS, CX[shot]))
    target = data["Wi_MJ"] / data["Pi_MW"]
    rows = {}
    for name, clock, edge, ratio, strength in scenarios(scan):
        settings = BalanceExtensions(
            particle_convection=True, recycling=.5, pellet_fraction=1.3 / 2.3 if shot == "96713" else 0.,
            chi_edge_over_core=ratio, pinch_multiplier=strength,
            layer_fraction={"layer": 1., "half_layer": .5}.get(edge, 0.),
            slip_length_m=.01 if edge == "slip1" else 0.)
        sample["edge_omega_rad_s"] = 9000. if edge == "edge9" else 0.
        # Using the same numerical time as a gross time doubles the net time at R=0.5.
        sources = inputs if clock == "net" else replace(inputs, particle_time_s=2 * tau_p)
        rows[name] = {}
        for mode, time in (("fixed", None), ("total", target)):
            result = solve_momentum_balance(case, tau_phi_s=time, extensions=settings, inputs=sources)
            row = result["samples"][0]
            info = result["momentum_balance"]
            omega = np.array(row["omega_rad_s"]) / 1000
            edge_rate = row["edge_omega_rad_s"] / 1000
            fit = np.interp(s, np.r_[centres, 1], np.r_[omega, edge_rate])
            error = np.sqrt(np.mean((fit[2:19] - obs[2:19])**2))
            rates = info["particle_rates"]
            np.testing.assert_allclose(rates["fresh_s"] + rates["recycled_s"],
                                       rates["boundary_s"] + rates["layer_s"], rtol=1.e-10)
            flux = np.array(row["outward_face_momentum_flux_Nm"])
            enclosed = np.interp(f, s, data["enclosed_Nm"])
            np.testing.assert_allclose(flux + row["enclosed_cx_braking_Nm"] + row["enclosed_exit_torque_Nm"],
                                       enclosed, atol=1.e-7, rtol=0)
            if time is not None:
                np.testing.assert_allclose(info["effective_time_s"], time, rtol=1.e-8)
            if count == 480 and name in REFERENCE[shot]:
                np.testing.assert_allclose(error, REFERENCE[shot][name][int(time is not None)], atol=.001)
            # Replacing the modeled rotation by the JET fit isolates the particle-current discrepancy.
            fit_conv90 = mass * R0**2 * np.interp(.9, f, row["outward_face_particle_rate_s"]) * obs[18] * 1000
            rows[name][mode] = dict(
                **info, RMSE=error, mean=np.average(omega, weights=inventory), axis=omega[0], edge=edge_rate,
                omega_krad_s=fit.tolist(), conv90=np.interp(.9, f, row["outward_face_convective_momentum_flux_Nm"]),
                fitted_rotation_conv90_Nm=fit_conv90, settings=asdict(settings))
            if not name.startswith("grid_"):
                rows[name][mode]["profiles"] = row
    return dict(stage2=baseline, results=rows, face_rho=f.tolist(),
                TRANSP_conv90_Nm=4.44 if shot == "94980" else 4.72)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=Path("output/jet_stage3"))
    parser.add_argument("--scan", action="store_true", help="also run the 120 shared parameter combinations")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    runs = {}
    for shot, data in json.loads(INPUT.read_text()).items():
        run = compare(shot, data, scan=args.scan)
        runs[shot] = run
        (args.directory / f"{shot}.json").write_text(json.dumps(run, indent=2, allow_nan=False) + "\n")
        print(shot, "Stage 2", run["stage2"]["rmse_krad_s"]["balance"])
        print(shot, "convection at ρ=0.90 with JET fit vs TRANSP [N m]",
              round(run["results"]["reference"]["fixed"]["fitted_rotation_conv90_Nm"], 4),
              run["TRANSP_conv90_Nm"])
        for name, row in run["results"].items():
            if not name.startswith("grid_"):
                print(shot, name, "fixed χ, fixed τ", *(round(v["RMSE"], 5) for v in row.values()))
    if args.scan:
        for mode in ("fixed", "total"):
            counts = np.zeros(3, dtype=int)
            for name, *_ in scenarios(True):
                if not name.startswith("grid_"):
                    continue
                errors = [r["results"][name][mode]["RMSE"] for r in runs.values()]
                beat2 = all(e < r["stage2"]["rmse_krad_s"]["balance"] for e, r in zip(errors, runs.values()))
                beat3 = all(e < r["results"]["reference"][mode]["RMSE"] for e, r in zip(errors, runs.values()))
                counts += [beat2, beat3, beat2 and beat3]
            print(mode, "improved both shots vs Stage 2, Stage 3, both", counts)
            np.testing.assert_array_equal(counts, [14, 4, 2] if mode == "fixed" else [0, 0, 0])


if __name__ == "__main__":
    main()
