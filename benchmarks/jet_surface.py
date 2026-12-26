"""Stage 5 JET surface comparison and independent full-orbit checks.

Run from the checkout with python -m benchmarks.jet_surface [directory].
Use --orbits to generate the finite-time checks. Each run checkpoints its results.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.constants import elementary_charge
from scipy.interpolate import PchipInterpolator
from scipy.special import ndtri
from scipy.stats import qmc

from benchmarks import jet_kinetic_mapping as km
from benchmarks.jet_stage3d import Discharge, CX, CX_RADIUS, MASS
from hotjass import physics
from kinetic_orbits import integrator
from operating_point_rotation import manual_rotation_profile, reduced_rotation_geometry
from rotation_kinetic import KineticProfiles, collisionless_midplane, electric_coefficient, surface_map
from rotation_transport import solve_momentum_balance

ARCHIVE = Path(__file__).parent / "results" / "jet-surface"
R0, A, B, K, D = km.b.R0, km.b.A, km.B, km.K, km.D
RHO = km.b.RHO
VOLUME = surface_map(km.Y, A/R0, D, "volume")[0]
R = np.linspace(0., 1., 101)
TOR = np.sqrt(np.interp(R**2, km.Y, km.PHI))
VOL = np.sqrt(surface_map(R**2, A/R0, D, "volume")[0])
# Approximate fitted red traces in Field et al. (2021), Fig. 2(a), 10–12 s.
# Read at the archived 0.05 toroidal-radius knots. Edge value from the caption to Table 2.
TE = {
    "94980": [5.68, 5.64, 5.56, 5.43, 5.20, 4.88, 4.55, 4.18, 3.80, 3.42, 3.05,
              2.65, 2.31, 2.02, 1.76, 1.53, 1.36, 1.22, 1.00, .29, .10],
    "96713": [7.21, 7.16, 7.00, 6.76, 6.45, 6.05, 5.58, 5.11, 4.63, 4.11, 3.62,
              3.14, 2.71, 2.27, 1.95, 1.69, 1.46, 1.29, 1.01, .60, .10],
}
# One parameter at a time. The edge control uses the digitized last knot.
CONTROLS = {"reference": (0., 1., 0.), "edge": (1., 1., 0.),
            "tau_half": (0., .5, 0.), "tau_double": (0., 2., 0.),
            "pinch_0125": (0., 1., .125), "pinch_05": (0., 1., .5)}


def toroidal_radius(volume_radius):
    return np.sqrt(np.interp(volume_radius**2, VOLUME, km.PHI))


def profile(shot):
    data = km.b.PROFILES[shot]
    return PchipInterpolator(RHO**2, np.column_stack([
        np.asarray(data["nD_1e19_m3"])*1e19, data["Ti_keV"], data["omega_krad_s"], TE[shot]]))


def transport(shot, shells=960):
    """Stage 3D source assumptions on the common toroidal-to-volume mapping."""
    data = km.b.PROFILES[shot]
    base = Discharge(shot, data, shells)
    case = base.case
    sample = case["samples"][0]
    radii = toroidal_radius(base.r)
    density, ti, _, te = profile(shot)(radii**2).T
    dx = np.diff(base.f**2)
    volume = data["Wi_MJ"]*1e6/(1.5*elementary_charge*1e3*((density*ti) @ dx))
    case["equilibrium"] = reduced_rotation_geometry(R0, A, K, volume, base.f)
    sample["background"].update(thermal_ion_mass_density_kg_m3=(MASS*density).tolist(),
                                electron_density_m3=density.tolist(), electron_temperature_keV=te.tolist(),
                                ion_temperature_keV=ti.tolist())
    faces = toroidal_radius(base.f)
    torque = np.interp(faces, RHO, data["enclosed_Nm"])
    sample["beam_sources"]["net"]["thermal_torque_Nm"] = np.diff(torque).tolist()
    settings, inputs = base.source()
    fresh = (volume*dx @ density)/inputs.particle_time_s
    weights = dx*np.maximum(np.interp(radii, RHO, data["local_Nm_m3"]), 0.)
    inputs = replace(inputs, beam_births_s=.2*fresh*weights/weights.sum(),
                     enclosed_cx_Nm=np.interp(faces, CX_RADIUS, CX[shot]))
    runs = {}
    for name, (edge, ratio, pinch) in CONTROLS.items():
        sample["edge_omega_rad_s"] = edge*1000*data["omega_krad_s"][-1]
        tau = ratio*data["Wi_MJ"]/data["Pi_MW"]
        result = solve_momentum_balance(case, tau_phi_s=tau, inputs=inputs,
                                        extensions=replace(settings, pinch_multiplier=pinch))
        row, info = result["samples"][0], result["momentum_balance"]
        flux = np.array(row["outward_face_momentum_flux_Nm"])
        np.testing.assert_allclose(flux + row["enclosed_cx_braking_Nm"] + row["enclosed_exit_torque_Nm"],
                                   torque, atol=1e-7, rtol=0)
        np.testing.assert_allclose(info["effective_time_s"], tau, rtol=1e-8)
        omega = np.interp(VOL, np.r_[base.r, 1.], np.r_[row["omega_rad_s"], row["edge_omega_rad_s"]])/1000
        runs[name] = dict(omega=omega, chi=info["diffusivity_m2_s"], tau=tau, edge=omega[-1],
                          pinch=pinch, residual=info["max_residual_Nm"])
    return runs


def electric_fields(shot, omega):
    """Outboard Er in V/m. Zero vertical flow and a flux-function potential."""
    curve = profile(shot)
    n, t, _, _ = curve(TOR**2).T
    dn, dt, _, _ = curve(TOR**2, 1).T
    slope = np.interp(R**2, km.Y, np.gradient(km.PHI, km.Y, edge_order=2))
    pressure = 2000*R*slope*(dt+t*dn/n)/A
    flow = 1000*omega*B*K*A*R*np.interp(R**2, km.Y, km.F)
    return pressure, pressure + flow


def kinetic(shot, field):
    data = km.b.PROFILES[shot]
    return collisionless_midplane(major_radius_m=R0, minor_radius_m=A, field_T=B, q=km.Q,
        ion_mass_kg=km.b.MASS, x=R, geometry_mode="mapped_current", elongation=K, triangularity=D,
        plasma_current_A=km.IP, source_coordinate="toroidal_flux", source_mode="profiles",
        profiles=KineticProfiles(RHO, np.asarray(data["nD_1e19_m3"])*1e19, data["Ti_keV"]),
        edge_er_V_m=float(field[-1]), er_interior_V_m=field[1:-1].tolist())


def orbit_surface(shot, field, radius, seed, power, transits, angles, steps_per_gyro=16):
    """Cartesian full orbits at off-midplane locations, weighted by R dtheta."""
    b = km.b
    y = radius**2
    g, t = km.source(y).reshape(2, 2)[b.SHOTS.index(shot)]
    u = qmc.Sobol(4, scramble=True, seed=seed).random_base2(power-1)
    hot = max(km.source(0.)[1::2])
    v = ndtri(u[:, :3])*np.sqrt(np.where(u[:, 3:] < .5, hot, t)/2)
    v = np.vstack([v, -v])
    speed2 = np.sum(v*v, axis=1)
    local = b.maxwellian(speed2, t)
    proposal = .5*(b.maxwellian(speed2, hot) + local)
    table = np.ascontiguousarray(km.source(km.Y))
    gyro = elementary_charge*B/b.MASS
    dt = -2*np.pi/(steps_per_gyro*gyro)
    steps = round(2*np.pi*km.Q*R0*transits/(b.VREF*abs(dt)))
    stride = 7
    theta = np.arange(angles)*2*np.pi/angles if radius else np.array([0.])
    major = R0+A*radius*(np.cos(theta)-D*radius*np.sin(theta)**2)
    height = K*A*radius*np.sin(theta)
    er = electric_coefficient(float(field[-1]), field[1:-1].tolist(), km.Y)
    with integrator(profiles=True, shape_header=km.header(er), off_midplane=True) as solve:
        def at_angle(i):
            invariants = np.zeros((len(v), 4))
            sums = np.zeros((len(v), 9))
            solve(len(v), v, invariants, R0, A, km.Q, major[i], height[i], dt*b.VREF,
                  gyro/b.VREF, 1/(A*B*b.VREF), steps, steps_per_gyro, table, sums, len(km.Y)-1, stride)
            weight = sums[:, 4*b.SHOTS.index(shot)+3]/(steps//stride)
            change = (weight-g*local)/proposal
            density = g+change.mean()
            if density <= 0 or not np.isfinite(change).all():
                raise ArithmeticError("Invalid full-orbit surface moment.")
            return (b.VREF/1000*(change @ v[:, 1])/len(v)/density, *invariants[:, 2:].max(axis=0))
        with ThreadPoolExecutor(max_workers=4) as pool:
            values = np.array(list(pool.map(at_angle, range(len(theta)))))
    return dict(velocity_km_s=float(np.average(values[:, 0], weights=major)),
                energy_error=float(values[:, 1].max()), momentum_error=float(values[:, 2].max()))


def orbit_plan():
    plan = [(r, "transport", seed, 9, 6, 12) for r in (0., .1, .6, .4, .8) for seed in (32, 75, 211)]
    plan += [(.6, "transport", 32, power, time, angles) for power, time, angles in
             [(10, 6, 12), (9, 12, 12), (9, 6, 24)]]
    plan += [(r, "transport", 32, 9, 12, 12) for r in (0., .1)]
    plan += [(.6, name, seed, 9, 6, 12) for name in ("zero", "pressure") for seed in (32, 75, 211)]
    return [dict(radius=r, field=name, seed=seed, power=power, transits=time, angles=angles)
            for r, name, seed, power, time, angles in plan]


def read_orbits(path):
    rows = json.loads(path.read_text())
    plan = orbit_plan()
    if len(rows) > len(plan) or any(any(row.get(k) != v for k, v in config.items())
                                    for row, config in zip(rows, plan)):
        raise ValueError(f"Unexpected orbit configuration in {path}")
    for row in rows:
        if not np.isfinite([row["velocity_km_s"], row["energy_error"], row["momentum_error"]]).all():
            raise ValueError(f"Non-finite orbit result in {path}")
    return rows


def orbit_checks(shot, folder, fields):
    path = folder / (shot+"-orbits.json")
    results = read_orbits(path) if path.exists() else []
    plan = orbit_plan()
    for config in plan[len(results):]:
        values = orbit_surface(shot, fields[config["field"]], config["radius"], config["seed"],
                               config["power"], config["transits"], config["angles"])
        results.append({**config, **values})
        temp = path.with_suffix(".part")
        temp.write_text(json.dumps(results, indent=2, allow_nan=False))
        temp.replace(path)
        print(shot, len(results), "/", len(plan), config, values["velocity_km_s"], flush=True)
    return results


def fields_for(shot, runs):
    pressure, driven = electric_fields(shot, runs["reference"]["omega"])
    return {"zero": np.zeros_like(R), "pressure": pressure, "transport": driven,
            "measured": np.r_[0., km.field(shot)]}


def compare(shot, folder, runs, fields):
    """Use the same volume Jacobian for RΩ and the local kinetic velocity."""
    n, ti, observed, te = profile(shot)(TOR**2).T
    eps = A*R/R0
    tri = D*R
    lever = R0*(1-eps*tri+eps**2*(.5+3*tri**2/8))/(1-eps*tri/2)
    sound = np.sqrt(1000*elementary_charge*(ti+te)/km.b.MASS)/1000
    grid = np.linspace(0, 1, 1001)
    ng, tg, om, teg = profile(shot)(toroidal_radius(grid)**2).T
    average = lambda v: physics.profile_volume_average(v, grid)
    mean = average(ng*om)/average(ng)
    plasma = SimpleNamespace(hydrogen_fraction=0., deuterium_fraction=1., tritium_fraction=0.)
    point = SimpleNamespace(feasible=True, rho_profile=grid, n_fuel_profile_m3=ng,
                            Ti_profile_keV=tg, Te_profile_keV=teg,
                            Ti_keV=tg[0], Te_keV=te[0], v_phi_m_s=R0*mean*1000)
    prescribed = manual_rotation_profile(plasma, point)
    manual = np.interp(VOL, grid, prescribed.velocity_m_s)/(R0*1000)
    np.testing.assert_allclose(average(ng*prescribed.velocity_m_s)/average(ng), point.v_phi_m_s)
    omega = runs["reference"]["omega"]
    models = {"observed": lever*observed, "manual": lever*manual, "momentum": lever*omega}
    response = {}
    for name, field in fields.items():
        result = kinetic(shot, field)
        surface = result["surface_average"]
        np.testing.assert_allclose(surface["rho_volume"], VOL, atol=1e-12)
        np.testing.assert_allclose(result["source_radius"], TOR, atol=1e-7)
        models[name] = np.asarray(surface["prescribed_m_s"], float)/1000
        response[name] = np.asarray(result["field_parameter"], float)
        if name == "pressure":
            np.testing.assert_allclose(models[name][R <= .8], 0., atol=1e-5)
        if name == "zero":
            np.testing.assert_allclose(models[name], np.asarray(surface["zero_field_m_s"], float)/1000)
            np.testing.assert_allclose(surface["pressure_field_m_s"], 0., atol=1e-7)
    # The measured-rotation field is a diagnostic based on the same rotation data.
    # All profile scores use the same 17 original interior toroidal-radius knots.
    knots = RHO[2:19]
    target = np.interp(knots, TOR, models["observed"])
    cols = dict(r_over_a=R, rho_tor=TOR, rho_volume=VOL, Ti_keV=ti, Te_keV=te, nD_m3=n,
                lever_m=lever, sound_km_s=sound)
    scores = {}
    for name, velocity in models.items():
        sample = np.interp(knots, TOR, velocity)
        shape = velocity/sample.mean() if name != "pressure" else np.full_like(velocity, np.nan)
        cols[name+"_km_s"] = velocity
        cols[name+"_shape"] = shape
        cols[name+"_mach"] = velocity/sound
        cols[name+"_shear_ks"] = np.gradient(velocity, A*R, edge_order=2)
        if name in fields:
            cols[name+"_Er_kV_m"] = fields[name]/1000
            cols[name+"_response"] = response[name]
        scores[name] = dict(velocity_rms_km_s=float(np.sqrt(np.mean((sample-target)**2))),
                            shape_rms=None if name == "pressure" else float(np.sqrt(np.mean((sample/sample.mean()-target/target.mean())**2))),
                            mean_km_s=float(sample.mean()), velocity_at_06=float(velocity[60]),
                            mach_at_06=float(velocity[60]/sound[60]))
    for name, values in (("observed", observed), ("manual", manual), ("momentum", omega)):
        cols[name+"_omega_krad_s"] = values
        cols[name+"_omega_shear_krad_s_m"] = np.gradient(values, A*R, edge_order=2)
    # Retain the rescaled profile as a separate shape diagnostic.
    cols["mean_matched_momentum_km_s"] = models["momentum"]*target.mean()/np.interp(knots, TOR, models["momentum"]).mean()
    sensitivity = {}
    for name, run in runs.items():
        speed = run["omega"]*lever
        _, field = electric_fields(shot, run["omega"])
        field_case = kinetic(shot, field)
        response_speed = np.asarray(field_case["surface_average"]["prescribed_m_s"], float)/1000
        cols[name+"_field_response"] = np.array(field_case["field_parameter"], float)
        cols[name+"_1D_km_s"] = speed
        cols[name+"_kinetic_km_s"] = response_speed
        cols[name+"_field_kV_m"] = field/1000
        sensitivity[name] = {k: float(v) for k, v in run.items() if k != "omega"}
        sensitivity[name].update(speed_at_06=float(speed[60]), field_at_06=float(field[60]/1000),
                                 kinetic_at_06=float(response_speed[60]),
                                 max_field_response_to_08=float(max(field_case["field_parameter"][:81])),
                                 rms_km_s=float(np.sqrt(np.mean((np.interp(knots, TOR, speed)-target)**2))))
    np.savetxt(folder/(shot+"-profiles.csv"), np.column_stack(list(cols.values())), delimiter=",",
               header=",".join(cols), comments="", fmt="%.10g")
    orbit_path = folder/(shot+"-orbits.json")
    if not orbit_path.exists():
        orbit_path = ARCHIVE/orbit_path.name
    orbits = read_orbits(orbit_path) if orbit_path.exists() else []
    checks = {}
    for name in ("transport", "zero", "pressure"):
        samples = [row for row in orbits if row["field"] == name and row["transits"] == 6
                   and row["angles"] == 12 and row["power"] == 9]
        for radius in sorted(set(s["radius"] for s in samples)):
            values = [s["velocity_km_s"] for s in samples if s["radius"] == radius]
            if len(values) < 3:
                continue
            predicted = models[name][round(100*radius)]
            checks[f"{name}_{radius:g}"] = dict(mean=float(np.mean(values)), sd=float(np.std(values, ddof=1)),
                                                 reduced=float(predicted), difference=float(np.mean(values)-predicted))
    refinement = {}
    for row in orbits:
        if row["field"] != "transport" or row["seed"] != 32:
            continue
        radius = row["radius"]
        if row["power"] == 9 and row["transits"] == 6 and row["angles"] == 12:
            refinement[radius] = {"base_km_s": row["velocity_km_s"]}
        else:
            key = "markers" if row["power"] == 10 else "angles" if row["angles"] == 24 else "window"
            refinement[radius][key+"_change_km_s"] = row["velocity_km_s"] - refinement[radius]["base_km_s"]
    summary = dict(shot=shot, scores=scores, sensitivity=sensitivity, orbits=checks, refinement=refinement,
                   Te_source="Field et al. (2021) Fig. 2(a), approximate digitization; 0.1 keV separatrix assumption",
                   mean_rotation_krad_s=float(mean), scoring_radius=knots.tolist())
    (folder/(shot+"-summary.json")).write_text(json.dumps(summary, indent=2, allow_nan=False))
    plot(shot, folder, cols, models, sensitivity, checks)
    return summary


def plot(shot, folder, cols, models, sensitivity, checks):
    from matplotlib import pyplot as plt
    colors = {"observed": "#202832", "manual": "#b78423", "momentum": "#087b85",
              "zero": "#788575", "pressure": "#777777", "transport": "#b64834", "measured": "#675b99"}
    labels = {"observed": "Measured Ω projected", "manual": "Manual", "momentum": "1D momentum",
              "zero": "Kinetic, zero field", "pressure": "Kinetic, pressure only",
              "transport": "Kinetic, 1D field", "measured": "Kinetic, measured Ω field"}
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), layout="constrained")
    fig.suptitle(f"JET #{shot}    |    Flux-surface comparison", fontsize=15)
    for ax, suffix, ylabel in zip(axes.flat, ("km_s", "shape", "shear_ks", "mach"),
                                  ("Mean toroidal speed [km/s]", "Speed / mean over 17 knots",
                                   "d⟨Vφ⟩/dr [10³ s⁻¹]", "Toroidal Mach number")):
        for name in ("observed", "manual", "momentum", "transport", "zero", "pressure"):
            if suffix == "shape" and name == "pressure":
                continue
            values = cols[name+"_"+suffix]
            interior = TOR <= .91
            ax.plot(TOR[interior], values[interior], color=colors[name], label=labels[name], lw=1.8,
                    ls="--" if name in ("pressure", "zero") else "-")
        ax.set(xlabel="Toroidal flux radius", ylabel=ylabel, xlim=(0, .9))
        ax.grid(alpha=.2)
    axes[0,0].legend(fontsize=8, frameon=False, ncol=2, loc="upper right")
    axes[0,1].set_ylim(-.05, 2.2)
    fig.savefig(folder/(shot+"-comparison.png"), dpi=170)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), layout="constrained")
    fig.suptitle(f"JET #{shot}    |    Field and transport sensitivity", fontsize=15)
    for name in ("pressure", "transport", "measured"):
        axes[0,0].plot(R, cols[name+"_Er_kV_m"], color=colors[name], label=labels[name])
    for name in ("zero", "pressure", "transport", "measured"):
        axes[0,1].plot(R, models[name], color=colors[name], label=labels[name])
    for name in ("transport", "zero", "pressure"):
        points = [(float(key.split("_")[1]), v) for key, v in checks.items() if key.startswith(name+"_")]
        if points:
            axes[0,1].errorbar([v[0] for v in points], [v[1]["mean"] for v in points],
                               yerr=[v[1]["sd"] for v in points], fmt="o", color=colors[name], capsize=3)
    for name, label in zip(sensitivity, ("Reference", "Measured edge", "Half τφ", "Double τφ", "Pinch 0.125", "Pinch 0.5")):
        axes[1,0].plot(R, cols[name+"_1D_km_s"], label=label)
        axes[1,1].plot(R, cols[name+"_kinetic_km_s"], label=label)
    for ax, ylabel in zip(axes.flat, ["Outboard Eᵣ [kV/m]", "Kinetic surface speed [km/s]",
                                    "1D surface speed [km/s]", "Kinetic speed with 1D field [km/s]"]):
        ax.set(xlabel="Minor radius r/a", ylabel=ylabel, xlim=(-.02, .82))
        ax.grid(alpha=.2)
        ax.legend(fontsize=8, frameon=False, ncol=2, loc="best")
    axes[0,1].legend(fontsize=8, frameon=False, ncol=2, loc="lower right")
    axes[0,1].set_ylim(-14, max(np.max(models["transport"][:81]), np.max(models["measured"][:81]))*1.35)
    fig.savefig(folder/(shot+"-sensitivity.png"), dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=Path("output/jet_surface"))
    parser.add_argument("--orbits", action="store_true")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    for shot in reversed(km.b.SHOTS):
        runs = transport(shot)
        fields = fields_for(shot, runs)
        if args.orbits:
            orbit_checks(shot, args.directory, fields)
        compare(shot, args.directory, runs, fields)


if __name__ == "__main__":
    main()
