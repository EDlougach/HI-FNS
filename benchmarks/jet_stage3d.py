"""Investigate particle convection using the Stage 3C backgrounds and solver.

Run python -m benchmarks.jet_stage3d [output directory] [--shells 480].
No access to TRANSP is required. Source data and conventions are documented in
docs/rotation/MOMENTUM_BALANCE.md. Rates in the numerical core are ions/s.
"""

import argparse
from dataclasses import replace
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.constants import atomic_mass, elementary_charge
from scipy.optimize import least_squares

from benchmarks.jet_momentum_balance import A, INPUT, R0, build_case, replay
from benchmarks.jet_stage3 import CX, CX_RADIUS
from rotation_extensions import BalanceExtensions, BalanceInputs, particle_flow
from rotation_transport import solve_momentum_balance

# Stage 3 offline readings of the magenta S Pi_conv traces, Field et al. (2021),
# Figs. 5(b) and 6(b), preprint C3(b) and C4(b). No extrapolation to the LCFS.
RHO = np.r_[np.arange(19) / 20, .92, .94, .95, .96, .97, .98, .99]
CONV_NM = {
    "94980": [0, .14, .14, .28, .28, .42, .49, .56, .69, .83, .97, 1.11, 1.32,
              1.53, 1.81, 2.22, 2.78, 3.47, 4.44, 5., 5.56, 6.39, 7.85, 8.61, 10.35, 12.08],
    "96713": [0, .14, .28, .49, .62, .83, 1.11, 1.53, 1.81, 2.08, 2.22, 2.57, 2.78,
              3.06, 3.33, 3.75, 4.24, 4.58, 4.72, 4.72, 4.93, 5.42, 6.25, 6.46, 6.53, 6.67],
}
SCORE = RHO >= .20
TRAIN = np.isin(RHO, [.2, .3, .4, .5, .6, .7, .8, .92, .95, .97])
TEST = SCORE & ~TRAIN
ANCHORS = np.isin(RHO, [.90, .99])
MASS = 2 * atomic_mass
MU = MASS * R0**2
Q = 1e21


def rms(values):
    return float(np.sqrt(np.mean(np.square(values))))


def transport_equivalents(rho, ion_density, current, volume):
    """Effective one-term representations and a family of signed residual drifts."""
    r = rho * A
    area = 2 * volume * rho / A
    grad = np.gradient(ion_density, r)
    if np.any(grad >= 0) or np.any(area <= 0):
        raise ValueError("Use positive radii and resolved, falling density for D_eff.")
    gamma = current / area
    velocity = gamma / ion_density
    drift = {str(d): (gamma + d * grad) / ion_density for d in (.2, .4, .5, 1.)}
    for d, v in drift.items():
        np.testing.assert_allclose(area * (-float(d) * grad + v * ion_density), current, rtol=1e-12)
    return dict(velocity_m_s=velocity, D_eff_m2_s=-gamma / grad,
                drift_m_s_at_D=drift, gamma_m2_s=gamma, gradient_m4=grad)


def density_from_current(faces, current, volume, edge_density, diffusion, drift=0.):
    """Inward integration for constant D and drift with frozen sources.

    Exact cell propagation for a piecewise constant midpoint flux per unit area.
    Inputs are the radial grid and its cumulative current, including the axis.
    """
    if diffusion <= 0:
        raise ValueError("Positive particle diffusivity required.")
    dr = A * np.diff(faces)
    # Symmetry gives zero flux density on axis. Interpolate J/area itself
    # so a uniform source (J proportional to rho squared) is exact.
    gamma = np.r_[0., current[1:] * A / (2 * volume * faces[1:])]
    gamma_mid = .5 * (gamma[1:] + gamma[:-1])
    n = np.empty(len(faces))
    n[-1] = edge_density
    for k in range(len(dr) - 1, -1, -1):
        if drift == 0:
            n[k] = n[k + 1] + gamma_mid[k] * dr[k] / diffusion
        else:
            t = -dr[k] * drift / diffusion
            n[k] = np.exp(t) * n[k + 1] - np.expm1(t) * gamma_mid[k] / drift
    return n


class Discharge:
    def __init__(self, shot, data, shells):
        self.shot = shot
        self.data = data
        self.case = build_case(shot, data, shells)
        self.baseline = replay(shot, data, shells)
        self.chi = self.baseline["diffusivity_m2_s"]
        self.case["transport"]["face_diffusivity_m2_s"] = [self.chi] * (shells + 1)
        self.f = np.linspace(0., 1., shells + 1)
        self.r = np.sqrt((self.f[1:]**2 + self.f[:-1]**2) / 2)
        self.depth = A * (1 - self.r)
        self.vol = np.array(self.case["equilibrium"]["shell_volume_m3"])
        self.density = np.array(self.case["samples"][0]["background"]["thermal_ion_mass_density_kg_m3"])
        self.inventory = self.density * self.vol / MASS
        self.s = np.linspace(0., 1., 21)
        self.n = np.array(data["nD_1e19_m3"]) * 1e19
        self.omega = np.interp(RHO, self.s, data["omega_krad_s"]) * 1000
        self.target = np.array(CONV_NM[shot])
        self.required = self.target / (MU * self.omega)
        tau = 2 * (3.18 / 10 if shot == "94980" else 3.71 / 11)
        self.fresh = self.inventory.sum() / tau
        weights = self.vol * np.maximum(np.interp(self.r, self.s, data["local_Nm_m3"]), 0.)
        self.inputs = BalanceInputs(R0, A, MASS, tau, .2 * self.fresh * weights / weights.sum(),
                                    MASS * self.n[-1], np.interp(self.f, CX_RADIUS, CX[shot]))
        self.ref = BalanceExtensions(particle_convection=True, recycling=.5,
                                     pellet_fraction=1.3 / 2.3 if shot == "96713" else 0.)
        self.beam = self.inputs.beam_births_s.sum()
        self.gas = (self.fresh - self.beam) * (1 - self.ref.pellet_fraction)
        self.pellet = self.fresh - self.beam - self.gas

    def source(self, *, rec=.5, length=.014, gas_depth=.014, beam_factor=1.,
               pellet="included", fresh_factor=1.):
        """Vary retained sources explicitly, with a separate fixed-gas removal test."""
        fresh = self.fresh * fresh_factor
        if pellet == "removed":
            fresh -= self.pellet
        elif pellet not in ("included", "reassigned"):
            raise ValueError("Unknown pellet treatment")
        settings = replace(self.ref, recycling=rec, return_depth_m=length, gas_depth_m=gas_depth,
                           pellet_fraction=self.ref.pellet_fraction if pellet == "included" else 0.)
        inputs = replace(self.inputs, particle_time_s=self.inventory.sum() / fresh,
                         beam_births_s=self.inputs.beam_births_s * beam_factor)
        return settings, inputs

    def current(self, **kwargs):
        settings, inputs = self.source(**kwargs)
        flow, _, rates = particle_flow(settings, inputs, self.vol, self.density, self.depth, self.r)
        np.testing.assert_allclose(flow[-1], rates["fresh_s"] + rates["recycled_s"], rtol=1.e-12)
        return np.r_[0., flow], rates

    def estimate(self, **kwargs):
        flow, rates = self.current(**kwargs)
        current = np.interp(RHO, self.f, flow)
        torque = MU * self.omega * current
        error = torque - self.target
        return dict(parameters=kwargs, rates_s=rates, current_1e21_s=current / Q,
                    convection_Nm=torque, RMSE_Nm=rms(error[SCORE]), holdout_Nm=rms(error[TEST]),
                    inner_Nm=rms(error[(RHO >= .2) & (RHO <= .8)]),
                    outer_Nm=rms(error[RHO >= .85]))

    def momentum(self, params):
        settings, inputs = self.source(**params)
        solutions = {}
        for label, target in (("fixed_chi", None), ("fixed_tau", self.data["Wi_MJ"] / self.data["Pi_MW"])):
            result = solve_momentum_balance(self.case, tau_phi_s=target, extensions=settings, inputs=inputs)
            row = result["samples"][0]
            info = result["momentum_balance"]
            np.testing.assert_allclose(row["outward_face_particle_rate_s"], self.current(**params)[0],
                                       rtol=2e-12, atol=1.e8)
            omega = np.interp(self.s, np.r_[self.r, 1.], np.r_[row["omega_rad_s"], 0.]) / 1000
            error = (omega - self.data["omega_krad_s"])[2:19]
            conv = np.interp(RHO, self.f, row["outward_face_convective_momentum_flux_Nm"])
            solutions[label] = dict(RMSE_krad_s=rms(error), omega_krad_s=omega, convection_Nm=conv,
                                    chi_m2_s=info["diffusivity_m2_s"], tau_s=info["effective_time_s"],
                                    max_residual_Nm=info["max_residual_Nm"])
        return solutions


def fit(shots, mask=SCORE, *, factors=None, beam=False, shared_depth=False, pellet="included",
        radial_weight=False):
    """Minimize residuals in plotted N m, with no fit to predicted rotation."""
    weights = np.ones(mask.sum())
    if radial_weight:
        r = RHO[mask]
        weights = np.sqrt(np.diff(np.r_[r[0], (r[:-1] + r[1:]) / 2, r[-1]]))

    def params(x):
        p = dict(rec=float(x[0]), length=float(x[1]), pellet=pellet)
        if beam:
            p["beam_factor"] = float(x[2])
        if shared_depth:
            p["gas_depth"] = float(x[1])
        return p

    def residual(x):
        rows = []
        for shot in shots:
            pred = shot.estimate(**params(x))["convection_Nm"][mask]
            goal = shot.target[mask]
            if factors is not None:
                goal = goal * factors
            rows.extend((pred - goal) * weights)
        return rows

    guess, low, high = [.75, .06], [0., .003], [.98, .3]
    if beam:
        guess.append(1.)
        low.append(.25)
        high.append(3.)
    result = least_squares(residual, guess, bounds=(low, high), ftol=1e-12, xtol=1e-12)
    if not result.success:
        raise RuntimeError(result.message)
    return params(result.x)


def particle_diagnostics(shot):
    j, rates = shot.current()
    at = np.interp(RHO, shot.f, j)
    # Use only original 0.05 density knots. The last centred slope uses .85 and .95.
    idx = slice(1, 20)
    radius = shot.s[idx]
    dens = shot.n[idx]
    fluxes = {}
    for name, values in (("base", at), ("inferred", shot.required)):
        currents = np.interp(radius, RHO, values)
        fluxes[name] = transport_equivalents(radius, dens, currents, shot.vol.sum())
    flow = fluxes["inferred"]
    grad = (shot.n[17:19] - shot.n[18:20]) / (.05 * A)
    side = flow["gamma_m2_s"][-2] / grad
    deficit = shot.required[18] - at[18]
    content = np.interp(.9, shot.f, np.r_[0., np.cumsum(shot.inventory)])
    no_return = shot.current(rec=0.)[0]
    net = np.interp(.9, shot.f, no_return)
    frac = (at[18] - net) / rates["recycled_s"]
    needed_returns = (shot.required[18] - net) / frac
    beam_inside = np.interp(.9, shot.f, np.r_[0., np.cumsum(shot.inputs.beam_births_s)])
    gas_only = shot.current(rec=0., pellet="removed")[0]
    gas_inside = np.interp(.9, shot.f, gas_only) - beam_inside
    beam_frac = beam_inside / shot.beam
    other_frac = (net - beam_inside) / (shot.fresh - shot.beam)
    needed_beam = shot.beam + deficit / (beam_frac - other_frac)
    # Density changes for alternative transport coefficients with identical current.
    forward = {}
    for d, drift in ((.2, 0.), (.4, 0.), (1., 0.), (.4, -.2), (.4, .2)):
        n = density_from_current(shot.f, j, shot.vol.sum(), shot.n[-1], d, drift)
        forward[f"D{d}_v{drift}"] = np.interp(shot.s, shot.f, n) / 1.e19
    return dict(rho=radius, transport=fluxes, profiles_1e19_m3=forward,
                source90_1e21_s=dict(beam=beam_inside / Q, gas=gas_inside / Q,
                                     pellet=(net - beam_inside - gas_inside) / Q,
                                     returns=(at[18] - net) / Q),
                fraction_return_inside90=frac, deficit90_1e21_s=deficit / Q,
                inventory90=content, depletion_s=content / deficit, side_D90_m2_s=side,
                recycling_for_90_at_14mm=needed_returns / (needed_returns + shot.fresh),
                beam_required90_1e21_s=needed_beam / Q,
                beam_power90_MW_at_80keV=needed_beam * 8.e4 * elementary_charge / 1.e6,
                geometry_or_omega_factor90=shot.required[18] / at[18],
                min_gross_1e21_s=shot.required[-1] / Q,
                min_recycling_at_nominal_fresh=1 - shot.fresh / shot.required[-1],
                effective_speed90_m_s=flow["velocity_m_s"][-2])


def neutral_survival(shot, width=.04):
    """Radial single-pass D0 survival to rho=.90 against electron impact alone.

    Field et al. Table 2 provides ne,ped, ne,sep/ne,ped and Te,ped. The ramp
    width is assumed. Use the Voronov (1997) H I ground-state fit as a D proxy.
    """
    n_ped, sep_fraction, t_ped = (5.9e19, .23, 810.) if shot.shot == "94980" else (4.8e19, .20, 760.)
    distance = .10 * A
    cells = 2000
    depth = distance * (np.arange(cells) + .5) / cells
    fraction = np.clip(depth / width, 0., 1.)
    n = n_ped * (sep_fraction + (1 - sep_fraction) * fraction)
    te = 100 + (t_ped - 100) * fraction
    u = 13.6 / te
    rate = 2.91e-14 * u**.39 * np.exp(-u) / (.232 + u)  # m^3/s
    attenuation = distance * np.mean(n * rate)
    current0, _ = shot.current(rec=0.)
    fresh_inside = np.interp(.9, shot.f, current0)
    rows = []
    for energy in (3., 10., 30., 100., 300., 1000.):
        speed = np.sqrt(2 * elementary_charge * energy / MASS)
        survival = np.exp(-attenuation / speed)
        max_current = fresh_inside + survival * shot.fresh  # R=.5
        rows.append(dict(energy_eV=energy, survival=survival,
                         F90_Nm_if_all_survivors_ionize=MU * shot.omega[18] * max_current))
    needed = {}
    for rec in (.5, .7, .8, .9):
        required = (shot.required[18] - fresh_inside) / (shot.fresh * rec / (1 - rec))
        speed = -attenuation / np.log(required)
        needed[str(rec)] = dict(required_fraction=required, threshold_eV=.5 * MASS * speed**2 / elementary_charge)
    return dict(width_m=width, integrated_frequency_m_s=attenuation, trials=rows, required_at_R=needed)


def transfer(source, target):
    """Use only the other discharge to set apparent transport. No source is added."""
    k = np.arange(6, 19)  # .30 to .90. Exclude pedestal and unresolved axis gradients.
    rho = RHO[k]

    def basis(shot):
        grad = np.gradient(shot.n, shot.s * A)[k]
        wide = []
        for i in k:
            region = slice(i - 2, min(i + 3, 20))  # never include the LCFS point
            wide.append(np.polyfit(A * shot.s[region], shot.n[region], 1)[0])
        scale = MU * shot.omega[k] * 2 * shot.vol.sum() * rho / A
        return dict(D=-scale * grad, D_wide=-scale * np.array(wide), speed=scale * shot.n[k])

    a, b = basis(source), basis(target)
    y = source.target[k]
    ref = target.estimate()["convection_Nm"][k]
    # Fit three nodal values of D at .30, .60 and .90 by linear least squares.
    design = np.array([np.interp(rho, [.30, .60, .90], v) for v in np.eye(3)]).T
    d = np.linalg.lstsq(a["D"][:, None] * design, y, rcond=None)[0]
    constant = (a["D"] @ y) / (a["D"] @ a["D"])
    predictions = {key: b[key] * y / a[key] for key in a}
    predictions.update(reference=ref, D_constant=b["D"] * constant, D_three=b["D"] * (design @ d))
    rows = {}
    for key, predicted in predictions.items():
        j = predicted / (MU * target.omega[k])
        rows[key] = dict(convection_Nm=predicted, RMSE_Nm=rms(predicted - target.target[k]),
                         current_1e21_s=j / Q, extra_source90_1e21_s=(j[-1] - ref[-1] / (MU * target.omega[18])) / Q)
    return dict(from_shot=source.shot, rho=rho, constant_D_m2_s=constant, D_nodes_m2_s=d, models=rows)


def investigate(count=480):
    shots = [Discharge(s, d, count) for s, d in json.loads(INPUT.read_text()).items()]
    if {s.shot for s in shots} != set(CONV_NM):
        raise ValueError("Both JET discharges are required for the transfer test.")
    shared = fit(shots)
    output = {}
    for shot, other in zip(shots, shots[::-1]):
        fitted = fit([shot])
        controls = {
            "reference": {}, "no_return": {"rec": 0.}, "return_90pct": {"rec": .9},
            "return_50mm": {"length": .05}, "gas_50mm": {"gas_depth": .05},
            "both_50mm": {"length": .05, "gas_depth": .05},
            "beam_double": {"beam_factor": 2.}, "double_fresh": {"fresh_factor": 2.},
            "no_pellet_same_gas": {"pellet": "removed"},
            "no_pellet_same_fresh": {"pellet": "reassigned"},
            "anchors": fit([shot], ANCHORS), "profile": fitted, "joint": shared,
            "radial_weight": fit([shot], radial_weight=True), "train": fit([shot], TRAIN),
            "free_beam": fit([shot], beam=True), "common_gas_return_depth": fit([shot], shared_depth=True),
            "train_free_beam": fit([shot], TRAIN, beam=True),
            "fit_no_pellet": fit([shot], pellet="removed"),
            "free_beam_no_pellet": fit([shot], beam=True, pellet="removed"),
            "profile_no_pellet": {**fitted, "pellet": "removed"},
        }
        rows = {name: shot.estimate(**p) for name, p in controls.items()}
        for name in ("reference", "anchors", "profile", "joint", "free_beam", "fit_no_pellet", "free_beam_no_pellet"):
            rows[name]["rotation"] = shot.momentum(controls[name])
        sensitivity = []
        for scale in product((.8, 1.2), repeat=2):
            # Perturb target torque at .90 and .99 separately with the fit held fixed.
            test = fit([shot], ANCHORS, factors=scale)
            sensitivity.append(dict(factors=scale, **test))
        scan = []
        for rec, depth in product((0., .5, .7, .8, .85, .9, .95), (.007, .014, .03, .05, .075, .10)):
            row = shot.estimate(rec=rec, length=depth)
            scan.append(dict(recycling=rec, length_m=depth, RMSE_Nm=row["RMSE_Nm"],
                             F90_Nm=row["convection_Nm"][18], F99_Nm=row["convection_Nm"][-1]))
        output[shot.shot] = dict(shells=count, rho=RHO, scored=SCORE, train=TRAIN,
                                 observed_krad_s=shot.omega / 1000., approx_TRANSP_Nm=shot.target,
                                 current_required_1e21_s=shot.required / Q, volume_m3=shot.vol.sum(),
                                 fresh_1e21_s=shot.fresh / Q, diagnostics=particle_diagnostics(shot),
                                 transfer=transfer(other, shot),
                                 neutral_survival=[neutral_survival(shot, w) for w in (.02, .04, .06)],
                                 scenarios=rows, anchor_sensitivity=sensitivity, scan=scan)
    return output


def serial(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=Path("output/jet_stage3d"))
    parser.add_argument("--shells", type=int, default=480)
    args = parser.parse_args()
    if args.shells < 20:
        parser.error("use at least 20 shells")
    outputs = investigate(args.shells)
    args.directory.mkdir(parents=True, exist_ok=True)
    for shot, data in outputs.items():
        (args.directory / f"{shot}.json").write_text(json.dumps(data, default=serial, allow_nan=False, indent=2) + "\n")
        print(shot, "F90, F99, profile RMS error [N m], return fraction, length [mm]")
        for name, row in data["scenarios"].items():
            p = row["parameters"]
            print(f"{name:26s}", *(round(x, 4) for x in (row["convection_Nm"][18], row["convection_Nm"][-1],
                  row["RMSE_Nm"], p.get("rec", .5), 1000 * p.get("length", .014))))


if __name__ == "__main__":
    main()
