"""Headless finite-volume transport of thermal-ion toroidal momentum."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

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
    }


def _advance(grid, old_density, new_density, old_edge, new_edge, old_torque, new_torque, momentum,
             duration, steps, linear_torque):
    dt = duration / steps
    if dt <= 0.0:
        raise ValueError("Time substep is smaller than the floating-point range.")
    initial_momentum = momentum
    torque_impulse = np.zeros_like(momentum)
    face_impulse = np.zeros(len(momentum) + 1)
    for index in range(1, steps + 1):
        fraction = index / steps
        density = (1.0 - fraction) * old_density + fraction * new_density
        edge = (1.0 - fraction) * old_edge + fraction * new_edge
        inertia = grid.inertia(density)
        operator = grid.operator(density)
        torque = old_torque
        if linear_torque:
            midpoint = (index - 0.5) / steps
            torque = (1.0 - midpoint) * old_torque + midpoint * new_torque
        impulse = dt * torque
        omega = operator.solve(momentum + impulse, edge, scale=dt, storage=inertia)
        momentum = inertia * omega
        torque_impulse += impulse
        face_impulse += dt * operator.flux(omega, edge)

    change = momentum - initial_momentum
    outward_impulse = np.diff(face_impulse)
    residual = change - (torque_impulse - outward_impulse)
    budget = {
        "substeps": steps,
        "max_substep_s": dt,
        "shell_applied_impulse_Nm_s": torque_impulse.tolist(),
        "outward_face_impulse_Nm_s": face_impulse.tolist(),
        "shell_momentum_change_kg_m2_s": change.tolist(),
        "shell_budget_residual_Nm_s": residual.tolist(),
        "global_budget_residual_Nm_s": math.fsum(change) - (math.fsum(torque_impulse) - face_impulse[-1]),
    }
    return omega, momentum, budget


def _solve(case, max_step_s):
    grid = _Grid(case)
    samples = case["samples"]
    steady = len(samples) == 1
    density, edge, torque = _sample_inputs(samples[0])
    operator = grid.operator(density)
    inertia = grid.inertia(density)
    omega = operator.solve(torque, edge) if steady else np.asarray(case["initial_omega_rad_s"], dtype=float)
    momentum = inertia * omega
    flux = operator.flux(omega, edge)
    result = {
        "format": "hi-fns-rotation-result",
        "schema_version": 1,
        "case_id": case["case_id"],
        "mode": "steady" if steady else "transient",
        "provenance": case["provenance"],
        "equilibrium_id": case["equilibrium"]["id"],
        "psi_n_edges": grid.edges.tolist(),
        "psi_n_centres": grid.centres.tolist(),
        "beam_components": case["beam_components"],
        "samples": [_snapshot(samples[0], omega, momentum, torque, flux)],
        "intervals": [],
    }
    if steady:
        result["steady_shell_budget_residual_Nm"] = (torque - np.diff(flux)).tolist()

    for previous, sample in zip(samples, samples[1:]):
        old_density, old_edge, old_torque = density, edge, torque
        density, edge, torque = _sample_inputs(sample)
        start = float(previous["time_s"])
        stop = float(sample["time_s"])
        duration = stop - start
        if not math.isfinite(duration) or duration <= 0:
            raise ValueError("Sample times must be distinguishable with a finite interval in float precision.")
        steps = 20 if max_step_s is None else max(1, math.ceil(duration / max_step_s))
        omega, momentum, budget = _advance(
            grid, old_density, density, old_edge, edge, old_torque, torque, momentum,
            duration, steps, case["torque_interpolation"] == "linear",
        )
        result["intervals"].append({"start_time_s": start, "stop_time_s": stop, **budget})
        flux = grid.operator(density).flux(omega, edge)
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
