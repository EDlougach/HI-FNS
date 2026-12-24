"""Replay digitized JET profiles with the production steady diffusion solver.

Run python -m benchmarks.jet_momentum_balance [output directory].
Field et al., PPCF 63 (2021) 095013, doi:10.1088/1361-6587/ac1567.
UKAEA-CCFE-PR(21)35, Fig. 2, Table 3 and Figs. C1 through C4. Inputs
preserve the earlier JET_Option_B_calculations.zip readings at Δrho=.05.
The paper's 10–12 s interval is matched to the shifted 50–52 s energy table.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.constants import atomic_mass, elementary_charge

from operating_point_rotation import reduced_rotation_geometry
from rotation_transport import solve_momentum_balance

INPUT = Path(__file__).with_name("examples") / "jet-rotation-profiles.json"
R0 = 2.96
A = 1.0


def build_case(shot, data, count=480):
    s = np.linspace(0., 1., 21)
    edges = np.linspace(0., 1., count + 1)
    x = edges**2
    dx = np.diff(x)
    c = (x[1:] + x[:-1]) / 2
    r = np.sqrt(c)
    density = np.interp(r, s, data["nD_1e19_m3"]) * 1e19
    ti = np.interp(r, s, data["Ti_keV"])
    volume = data["Wi_MJ"] * 1e6 / (1.5 * elementary_charge * 1e3 * ((density * ti) @ dx))
    enclosed = np.interp(edges, s, data["enclosed_Nm"])
    torque = np.diff(enclosed)
    # Prescribed TRANSP torque only. Electron fields (quasineutral D, Te=Ti)
    # and zero injected power are unused schema placeholders for this replay.
    sample = dict(time_s=0., edge_omega_rad_s=0.,
                  background=dict(thermal_ion_mass_density_kg_m3=(2 * atomic_mass * density).tolist(),
                                  electron_density_m3=density.tolist(), electron_temperature_keV=ti.tolist(),
                                  ion_temperature_keV=ti.tolist()),
                  beam_sources={"net": dict(injected_power_MW=0., thermal_torque_Nm=torque.tolist())})
    case = dict(format="hi-fns-rotation-case", schema_version=1, case_id="JET-" + shot,
                provenance=dict(kind="shot_replay", background_source="Field et al., Fig. 2 and Table 3",
                                torque_source="TRANSP enclosed NBI torque, Fig. C3 or C4"),
                equilibrium=reduced_rotation_geometry(R0, A, 1., volume, edges),
                beam_components=[dict(id="net", beamline_id="aggregate", source_scope="beamline_total",
                                      species="D", direction="co")],
                initial_omega_rad_s=[0.] * count, torque_interpolation="previous",
                samples=[sample], transport=dict(face_pinch_m_s=[0.] * (count + 1),
                                                 face_diffusivity_m2_s=[1.] * (count + 1)))
    return case


def replay(shot, data, count=480):
    case = build_case(shot, data, count)
    s = np.linspace(0., 1., 21)
    edges = np.linspace(0., 1., count + 1)
    x = edges**2
    dx = np.diff(x)
    c = (x[1:] + x[:-1]) / 2
    r = np.sqrt(c)
    sample = case["samples"][0]
    density = np.array(sample["background"]["thermal_ion_mass_density_kg_m3"]) / (2 * atomic_mass)
    ti = np.array(sample["background"]["ion_temperature_keV"])
    volume = sum(case["equilibrium"]["shell_volume_m3"])
    weight = density * dx / (density @ dx)
    tau = data["Wi_MJ"] / data["Pi_MW"]
    enclosed = np.interp(edges, s, data["enclosed_Nm"])
    sol = solve_momentum_balance(case, tau_phi_s=tau)
    info = sol["momentum_balance"]
    chi = info["diffusivity_m2_s"]
    row = sol["samples"][0]
    omega = np.array(row["omega_rad_s"]) / 1000
    np.testing.assert_allclose(row["outward_face_momentum_flux_Nm"], enclosed, atol=2e-8)
    np.testing.assert_allclose(info["effective_time_s"], tau, rtol=1e-8)
    # Independent integration from the edge. The last face uses the last
    # interior density. Compare every shell against the matrix solve.
    nf = np.interp(x[1:], c, density)
    k = nf * x[1:] / np.diff(np.r_[c, 1.])
    def integrate(f):
        return np.cumsum((f / k)[::-1])[::-1]
    g = integrate(enclosed[1:])
    expected = g * A**2 / (4 * volume * R0**2 * 2 * atomic_mass * chi * 1000)
    np.testing.assert_allclose(omega, expected, rtol=1e-8)
    case["transport"]["face_diffusivity_m2_s"] = [chi] * (count + 1)
    direct = solve_momentum_balance(case)
    np.testing.assert_allclose(direct["samples"][0]["omega_rad_s"], omega * 1000)
    # Reproduce the previous mean-constrained diffusion calculation.
    old = (enclosed[-1] + (g - weight @ g) / (weight @ integrate(np.cumsum(weight)))) * (
        tau / info["inertia_kg_m2"] / 1000)
    obs = np.asarray(data["omega_krad_s"])
    mean = weight @ np.interp(r, s, obs)
    manual = ti * mean / (weight @ ti)
    sample["edge_omega_rad_s"] = obs[-1] * 1000
    edge = solve_momentum_balance(case, tau_phi_s=tau)
    shifted = np.asarray(edge["samples"][0]["omega_rad_s"]) / 1000
    np.testing.assert_allclose(shifted, omega + obs[-1], rtol=1e-8)
    def score(y):
        return float(np.mean((y[2:19] - obs[2:19])**2)**.5)
    profiles = dict(observed=obs, manual=np.interp(s, r, manual), previous=np.interp(s, r, old),
                    balance=np.interp(s, np.r_[r, 1], np.r_[omega, 0.]),
                    edge_fit=np.interp(s, np.r_[r, 1], np.r_[shifted, obs[-1]]))
    shape = profiles["balance"] * mean / (weight @ omega)
    return dict(shot=shot, shells=count, volume_m3=volume, torque_Nm=enclosed[-1], **info,
                measured_mean_krad_s=mean, predicted_mean_krad_s=weight @ omega,
                rmse_krad_s={k: score(y) for k, y in profiles.items() if k != "observed"},
                shape_rmse_krad_s=score(shape), max_residual_Nm=max(abs(np.array(sol["steady_shell_budget_residual_Nm"]))),
                rho=s.tolist(), omega_krad_s={k: y.tolist() for k, y in profiles.items()},
                velocity_km_s={k: (R0 * y).tolist() for k, y in profiles.items()},
                cumulative_NBI_Nm=data["enclosed_Nm"], intrinsic_Nm=[0.] * len(s),
                local_NBI_reading_Nm_m3=data["local_Nm_m3"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=Path("output/jet_momentum_balance"))
    out = parser.parse_args().directory
    out.mkdir(parents=True, exist_ok=True)
    for shot, data in json.loads(INPUT.read_text()).items():
        runs = [replay(shot, data, n) for n in (40, 120, 240, 480, 960)]
        for row in runs:
            print(shot, row["shells"], round(row["diffusivity_m2_s"], 6), round(row["rmse_krad_s"]["balance"], 5))
        (out / (shot + ".json")).write_text(json.dumps(runs, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
