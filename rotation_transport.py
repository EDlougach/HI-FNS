"""Headless finite-volume transport of thermal-ion toroidal momentum."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from scipy.optimize import brentq

from rotation_extensions import BalanceExtensions, BalanceTerms
from scientific_results_export import atomic_output


def _tridiagonal_solve(lower, diagonal, upper, rhs, scale=1.0, storage=0.0):
    """Solve (storage + scale * transport) omega = rhs in linear time."""
    pivots = storage + scale * diagonal
    solution = rhs.copy()
    for i, sub in enumerate(lower, start=1):
        if pivots[i - 1] <= 0.0:
            raise ValueError("Momentum system is singular. Check transport to the outer boundary.")
        weight = scale * sub / pivots[i - 1]
        pivots[i] -= weight * (scale * upper[i - 1])
        solution[i] -= weight * solution[i - 1]
    if pivots[-1] <= 0.0:
        raise ValueError("Momentum system is singular. Check transport to the outer boundary.")
    solution[-1] /= pivots[-1]
    for i in range(len(solution) - 2, -1, -1):
        solution[i] = (solution[i] - scale * upper[i] * solution[i + 1]) / pivots[i]
    return solution


class _Grid:
    def __init__(self, case):
        geometry = case["equilibrium"]
        self.edges = np.asarray(geometry["psi_n_edges"], dtype=float)
        self.centres = self.edges[:-1] + np.diff(self.edges) / 2.0
        self.left_weight = (self.centres[1:] - self.edges[1:-1]) / np.diff(self.centres)
        self.inertia_per_density = np.asarray(geometry["shell_volume_m3"]) * geometry["shell_mean_R2_m2"]
        transport = case["transport"]
        spacing = np.r_[np.diff(self.centres), self.edges[-1] - self.centres[-1]]
        self.diffusion = (
            np.asarray(transport["face_diffusivity_m2_s"][1:])
            * geometry["face_diffusion_geometry_m3"][1:]
            / spacing
        )
        self.pinch = np.asarray(transport["face_pinch_m_s"][1:]) * geometry["face_advection_geometry_m4"][1:]

    def operator(self, density):
        diffusion_density = np.r_[
            self.left_weight * density[:-1] + (1.0 - self.left_weight) * density[1:], density[-1]
        ]
        left_density = density
        right_density = np.r_[density[1:], density[-1]]
        diffusion = self.diffusion * diffusion_density
        left = diffusion + np.maximum(self.pinch, 0.0) * left_density
        right = diffusion - np.minimum(self.pinch, 0.0) * right_density
        return _Transport(left, right)

    def inertia(self, density):
        inertia = self.inertia_per_density * density
        if np.any(inertia <= 0.0):
            raise ValueError("Shell inertia must be positive in floating-point arithmetic.")
        return inertia


class _Transport:
    def __init__(self, left, right):
        self.left = left
        self.right = right
        self.lower = -left[:-1]
        self.diagonal = left + np.r_[0.0, right[:-1]]
        self.upper = -right[:-1]

    def flux(self, omega, edge):
        return np.r_[0.0, self.left * omega - self.right * np.r_[omega[1:], edge]]

    def solve(self, rhs, edge, scale=1.0, storage=0.0):
        rhs = rhs.copy()
        rhs[-1] += scale * self.right[-1] * edge
        return _tridiagonal_solve(self.lower, self.diagonal, self.upper, rhs, scale, storage)


def _sample_inputs(sample):
    density = np.asarray(sample["background"]["thermal_ion_mass_density_kg_m3"], dtype=float)
    edge = float(sample["edge_omega_rad_s"])
    components = sample["beam_sources"].values()
    torque = np.array([math.fsum(shell) for shell in zip(
        *(source["thermal_torque_Nm"] for source in components)
    )])
    return density, edge, torque


def _convection(sample, grid):
    return np.asarray(sample.get("outward_face_convective_momentum_flux_Nm", np.zeros_like(grid.edges)))


def _snapshot(sample, omega, momentum, torque, flux):
    return {
        "time_s": sample["time_s"],
        "edge_omega_rad_s": sample["edge_omega_rad_s"],
        "omega_rad_s": omega.tolist(),
        "shell_angular_momentum_kg_m2_s": momentum.tolist(),
        "total_angular_momentum_kg_m2_s": math.fsum(momentum),
        "beam_sources": sample["beam_sources"],
        "shell_thermal_torque_Nm": torque.tolist(),
        "total_thermal_torque_Nm": math.fsum(torque),
        "outward_face_momentum_flux_Nm": flux.tolist(),
        **({"outward_face_convective_momentum_flux_Nm": sample["outward_face_convective_momentum_flux_Nm"]}
           if "outward_face_convective_momentum_flux_Nm" in sample else {}),
    }


def _advance(grid, old_density, new_density, old_edge, new_edge, old_torque, new_torque, momentum,
             duration, steps, linear_torque, old_convection, new_convection):
    dt = duration / steps
    if dt <= 0.0:
        raise ValueError("Time substep is smaller than the floating-point range.")
    initial_momentum = momentum
    torque_impulse = np.zeros_like(momentum)
    face_impulse = np.zeros(len(momentum) + 1)
    convective_impulse = np.zeros_like(face_impulse)
    for index in range(1, steps + 1):
        fraction = index / steps
        density = (1.0 - fraction) * old_density + fraction * new_density
        edge = (1.0 - fraction) * old_edge + fraction * new_edge
        inertia = grid.inertia(density)
        operator = grid.operator(density)
        torque = old_torque
        midpoint = (index - 0.5) / steps
        if linear_torque:
            torque = (1.0 - midpoint) * old_torque + midpoint * new_torque
        impulse = dt * torque
        convective_step = dt * ((1.0 - midpoint) * old_convection + midpoint * new_convection)
        omega = operator.solve(momentum + impulse - np.diff(convective_step),
                               edge, scale=dt, storage=inertia)
        momentum = inertia * omega
        torque_impulse += impulse
        face_impulse += dt * operator.flux(omega, edge) + convective_step
        convective_impulse += convective_step

    change = momentum - initial_momentum
    outward_impulse = np.diff(face_impulse)
    residual = change - (torque_impulse - outward_impulse)
    budget = {
        "substeps": steps,
        "max_substep_s": dt,
        "shell_applied_impulse_Nm_s": torque_impulse.tolist(),
        "outward_face_impulse_Nm_s": face_impulse.tolist(),
        "outward_face_convective_impulse_Nm_s": convective_impulse.tolist(),
        "shell_momentum_change_kg_m2_s": change.tolist(),
        "shell_budget_residual_Nm_s": residual.tolist(),
        "global_budget_residual_Nm_s": math.fsum(change) - (math.fsum(torque_impulse) - face_impulse[-1]),
    }
    return omega, momentum, budget


def _result(case, grid, snapshot):
    return {
        "format": "hi-fns-rotation-result",
        "schema_version": 1,
        "case_id": case["case_id"],
        "mode": "steady" if len(case["samples"]) == 1 else "transient",
        "provenance": case["provenance"],
        "equilibrium_id": case["equilibrium"]["id"],
        "psi_n_edges": grid.edges.tolist(),
        "psi_n_centres": grid.centres.tolist(),
        "beam_components": case["beam_components"],
        "samples": [snapshot],
        "intervals": [],
    }


def _solve(case, max_step_s):
    grid = _Grid(case)
    samples = case["samples"]
    steady = len(samples) == 1
    density, edge, torque = _sample_inputs(samples[0])
    operator = grid.operator(density)
    inertia = grid.inertia(density)
    convection = _convection(samples[0], grid)
    omega = (operator.solve(torque - np.diff(convection), edge) if steady
             else np.asarray(case["initial_omega_rad_s"], dtype=float))
    momentum = inertia * omega
    flux = operator.flux(omega, edge) + convection
    result = _result(case, grid, _snapshot(samples[0], omega, momentum, torque, flux))
    if steady:
        result["steady_shell_budget_residual_Nm"] = (torque - np.diff(flux)).tolist()

    for previous, sample in zip(samples, samples[1:]):
        old_density, old_edge, old_torque = density, edge, torque
        density, edge, torque = _sample_inputs(sample)
        old_convection, convection = convection, _convection(sample, grid)
        start = float(previous["time_s"])
        stop = float(sample["time_s"])
        duration = stop - start
        if not math.isfinite(duration) or duration <= 0:
            raise ValueError("Sample times must be distinguishable with a finite interval in float precision.")
        steps = 20 if max_step_s is None else max(1, math.ceil(duration / max_step_s))
        omega, momentum, budget = _advance(
            grid, old_density, density, old_edge, edge, old_torque, torque, momentum,
            duration, steps, case["torque_interpolation"] == "linear", old_convection, convection,
        )
        result["intervals"].append({"start_time_s": start, "stop_time_s": stop, **budget})
        flux = grid.operator(density).flux(omega, edge) + convection
        result["samples"].append(_snapshot(sample, omega, momentum, torque, flux))
    return result


def solve_rotation(case, *, max_step_s=None):
    """Validate a v1 case and return steady or time-dependent rotation results."""
    from rotation_case import validate_case

    validate_case(case)
    if max_step_s is not None and (not math.isfinite(max_step_s) or max_step_s <= 0):
        raise ValueError("Maximum time step must be positive and finite.")
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        return _solve(case, max_step_s)


def solve_momentum_balance(case, *, tau_phi_s=None, extensions=BalanceExtensions(), inputs=None):
    """Steady balance. Infer or prescribe mean chi, optionally with extra transport.

    The time is the excess angular momentum above rigid edge corotation
    divided by the signed net torque. The input case is never mutated.
    """
    from rotation_case import validate_case

    validate_case(case)
    transport = case["transport"]
    sample = case["samples"][0]
    if (len(case["samples"]) != 1 or any(transport["face_pinch_m_s"])
            or any(sample.get("outward_face_convective_momentum_flux_Nm", []))):
        raise ValueError("1D momentum balance requires steady diffusion without pinch or convection.")
    if tau_phi_s is not None and (not math.isfinite(tau_phi_s) or tau_phi_s <= 0):
        raise ValueError("Momentum confinement time must be positive and finite.")

    def at_chi(value):
        faces = [value] * len(transport["face_diffusivity_m2_s"])
        return {**case, "transport": {**transport, "face_diffusivity_m2_s": faces}}

    density, edge, torque = _sample_inputs(sample)
    net = math.fsum(torque)
    gross = math.fsum(abs(v) for src in sample["beam_sources"].values() for v in src["thermal_torque_Nm"])
    driven = bool(np.any(torque))
    identifiable = driven and abs(net) > 1e-6 * gross
    grid = _Grid(at_chi(1.0))
    inertia = grid.inertia(density)
    reference_time = None
    if identifiable:
        # Unit diffusivity and zero edge isolate the driven part. Under
        # pure diffusion this entire solution scales as 1/chi.
        response = grid.operator(density).solve(torque, 0.0)
        reference_time = math.fsum(inertia * response) / net
    if extensions.slip_length_m and edge:
        raise ValueError("A slip boundary replaces prescribed edge rotation. Set the edge input to zero.")
    if extensions.active or (inputs is not None and inputs.enclosed_cx_Nm is not None):
        if inputs is None:
            raise ValueError("Extended momentum balance requires geometry and source inputs.")
        faces = transport["face_diffusivity_m2_s"][1:]
        if tau_phi_s is None and (faces[-1] <= 0 or any(v != faces[-1] for v in faces)):
            raise ValueError("Supply one positive mean diffusivity and use the edge/core ratio for its shape.")
        if tau_phi_s is not None and not identifiable:
            raise ValueError("Extended τφ inference needs a resolvable net NBI torque. Specify χφ directly.")
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            terms = BalanceTerms(case["equilibrium"], grid, density, extensions, inputs)
            return _extended_balance(case, grid, terms, torque, inertia, tau_phi_s,
                                     reference_time, identifiable)
    if tau_phi_s is not None:
        if driven and (reference_time is None or not math.isfinite(reference_time) or reference_time <= 0):
            raise ValueError("Cancelling torques or a nonpositive response prevent inference. "
                             "Select 1D momentum balance with explicit χφ.")
        chi = reference_time / tau_phi_s if driven else None
    else:
        faces = transport["face_diffusivity_m2_s"]
        chi = faces[-1]
        if any(v != chi for v in faces[1:]):
            raise ValueError("1D momentum balance requires spatially constant diffusivity.")
    if chi is not None and (not math.isfinite(chi) or chi <= 0):
        raise ValueError("Momentum diffusivity must be positive and finite.")

    # No local drive gives rigid corotation for every positive chi. Use
    # a unit operator internally, leaving the inferred coefficient undefined.
    solution = solve_rotation(at_chi(chi if chi is not None else 1.0))
    row = solution["samples"][0]
    excess = math.fsum(inertia * (np.asarray(row["omega_rad_s"]) - edge))
    solution["momentum_balance"] = {
        "tau_phi_s": tau_phi_s, "diffusivity_m2_s": chi,
        "unit_diffusivity_time_s": reference_time,
        "inertia_kg_m2": math.fsum(inertia),
        "excess_angular_momentum_kg_m2_s": excess,
        "effective_time_s": excess / net if identifiable else None,
    }
    return solution


def _infer_diffusivity(residual, scale):
    """Bracket positive solutions in log space and reject ambiguous closures."""
    samples = scale * np.exp2(np.arange(-14., 14.5, .5))
    values = [residual(chi) for chi in samples]
    roots = [chi for chi, value in zip(samples, values) if value == 0]
    for i, (left, right) in enumerate(zip(values, values[1:])):
        if left * right < 0:
            roots.append(brentq(residual, samples[i], samples[i + 1], xtol=1e-14, rtol=1e-12))
    if len(roots) != 1:
        raise ValueError(f"Found {len(roots)} bracketed χφ solutions for the requested τφ. "
                         "Check the sources and losses or prescribe χφ directly.")
    return roots[0]


def _extended_balance(case, grid, terms, torque, inertia, target, reference_time, identifiable):
    sample = case["samples"][0]
    net = math.fsum(torque)
    rhs = torque - terms.cx
    # Only diffusion couples the last centre to the slip stress. Exhaust
    # crosses the boundary with the edge velocity under either edge law.
    edge_ratio = terms.diffusion[-1] / (terms.diffusion[-1] + terms.slip)
    adv = terms.advection

    def solve(chi):
        left = chi * terms.diffusion + np.maximum(adv, 0.)
        right = chi * (terms.diffusion - terms.pinch) - np.minimum(adv, 0.)
        edge = sample["edge_omega_rad_s"]
        if terms.slip:
            left[-1] = edge_ratio * (chi * terms.slip + adv[-1])
            right[-1] = 0.
        else:
            left[-1] = chi * terms.diffusion[-1]
            right[-1] = left[-1] - adv[-1]
        operator = _Transport(left, right)
        operator.diagonal += terms.exits + terms.drag
        omega = operator.solve(rhs, edge)
        if terms.slip:
            edge = edge_ratio * omega[-1]
        excess = math.fsum(inertia * (omega - edge))
        return omega, edge, excess

    if target is None:
        chi = case["transport"]["face_diffusivity_m2_s"][-1]
    else:
        scale = abs(reference_time) / target or 1.
        chi = _infer_diffusivity(lambda value: solve(value)[2] / net - target, scale)
    omega, edge, excess = solve(chi)
    effective = excess / net if identifiable else None
    if target is not None and not math.isclose(effective, target, rel_tol=1e-7, abs_tol=1e-12):
        raise ValueError("Unable to resolve the requested τφ. Specify χφ directly.")

    outer = np.r_[omega[1:], edge]
    diffusion = chi * terms.diffusion * (omega - outer)
    convection = adv * np.where(adv >= 0, omega, outer)
    convection[-1] = adv[-1] * edge
    pinch = chi * terms.pinch * outer
    cx = terms.cx + terms.drag * omega
    exits = terms.exits * omega
    flux = np.r_[0., diffusion + convection + pinch]
    residual = torque - cx - exits - np.diff(flux)
    budget_scale = max(1., np.sum(abs(torque) + abs(cx) + abs(exits)))
    if not np.all(np.isfinite(residual)) or max(abs(residual)) > 1.e-8 * budget_scale:
        raise ArithmeticError("The steady momentum budget did not close. Check transport scales.")
    row = _snapshot({**sample, "edge_omega_rad_s": float(edge)}, omega, inertia * omega, torque, flux)
    row.update(
        outward_face_diffusive_momentum_flux_Nm=np.r_[0., diffusion].tolist(),
        outward_face_convective_momentum_flux_Nm=np.r_[0., convection].tolist(),
        outward_face_pinch_momentum_flux_Nm=np.r_[0., pinch].tolist(),
        outward_face_particle_rate_s=np.r_[0., terms.current].tolist(),
        enclosed_cx_braking_Nm=np.r_[0., np.cumsum(cx)].tolist(),
        enclosed_exit_torque_Nm=np.r_[0., np.cumsum(exits)].tolist(),
        face_diffusivity_m2_s=(chi * np.r_[terms.core_shape, terms.shape]).tolist(),
        face_pinch_m_s=(chi * np.r_[0., terms.velocity]).tolist(),
    )
    result = _result(case, grid, row)
    result["steady_shell_budget_residual_Nm"] = residual.tolist()
    result["momentum_balance"] = {
        "tau_phi_s": target, "diffusivity_m2_s": float(chi),
        "unit_diffusivity_time_s": None, "inertia_kg_m2": math.fsum(inertia),
        "excess_angular_momentum_kg_m2_s": excess, "effective_time_s": effective,
        "particle_rates": terms.rates, "max_residual_Nm": float(max(abs(residual))),
        "global_residual_Nm": math.fsum(residual),
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--max-step-s", type=float)
    args = parser.parse_args()
    if args.input.resolve() == args.output.resolve():
        parser.error("Use a separate output file.")
    try:
        from jsonschema.exceptions import ValidationError
        from rotation_case import read_case
    except ModuleNotFoundError as error:
        print(f"Rotation input validation dependency is missing: {error.name}.", file=sys.stderr)
        return 2
    try:
        result = solve_rotation(read_case(args.input), max_step_s=args.max_step_s)
        payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
        with atomic_output(args.output) as target:
            target.write(payload.encode("utf-8"))
    except ValidationError as error:
        print(f"{error.json_path}: {error.message}", file=sys.stderr)
        return 2
    except (OSError, ValueError, ArithmeticError) as error:
        print(error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
