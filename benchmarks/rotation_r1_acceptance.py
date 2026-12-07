"""Manufactured solutions and source/budget regression tests for rotation."""

import copy
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from jsonschema.exceptions import ValidationError

from rotation_case import read_case
from rotation_transport import main, solve_rotation


FIXTURE = Path(__file__).with_name("examples") / "rotation-synthetic-case-v1.json"


def cylinder(edges, torque_density=0.016, diffusivity=1.0, edge_omega=17.0):
    """Constant lever arm and density with analytic steady diffusion."""
    edges = np.asarray(edges)
    radius = 0.5
    volume = 2 * math.pi**2 * radius**2 * np.diff(edges)
    density = 2e-7
    case = read_case(FIXTURE)
    case["equilibrium"] = dict(
        id="manufactured-periodic-cylinder",
        psi_n_edges=edges.tolist(),
        shell_volume_m3=volume.tolist(),
        shell_mean_R2_m2=[1.0] * len(volume),
        face_diffusion_geometry_m3=(8 * math.pi**2 * edges).tolist(),
        face_advection_geometry_m4=(4 * math.pi**2 * radius * np.sqrt(edges)).tolist(),
    )
    case["transport"] = dict(
        face_diffusivity_m2_s=[diffusivity] * len(edges),
        face_pinch_m_s=[0.0] * len(edges),
    )
    case["initial_omega_rad_s"] = [0.0] * len(volume)
    sample = case["samples"][0]
    sample["edge_omega_rad_s"] = edge_omega
    for name in sample["background"]:
        sample["background"][name] = [sample["background"][name][0]] * len(volume)
    sample["background"]["thermal_ion_mass_density_kg_m3"] = [density] * len(volume)
    sample["beam_sources"]["nbi1.full"]["thermal_torque_Nm"] = (torque_density * volume).tolist()
    sample["beam_sources"]["nbi2.full"]["thermal_torque_Nm"] = [0.0] * len(volume)
    case["samples"] = [sample]
    centres = (edges[:-1] + edges[1:]) / 2
    exact = None
    if diffusivity:
        exact = edge_omega + torque_density * radius**2 * (1 - centres) / (4 * density * diffusivity)
    return case, exact


class RotationTransportTest(unittest.TestCase):
    def test_manufactured_steady_diffusion_on_nonuniform_grids_and_both_signs(self):
        for intervals in (1, 8, 24):
            for source in (0.016, -0.016):
                with self.subTest(intervals=intervals, source=source):
                    case, exact = cylinder(np.linspace(0, 1, intervals + 1)**1.4, torque_density=source)
                    result = solve_rotation(case)
                    sample = result["samples"][0]
                    self.assertEqual(result["mode"], "steady")
                    np.testing.assert_allclose(sample["omega_rad_s"], exact, atol=1e-9, rtol=2e-13)
                    self.assertEqual(sample["outward_face_momentum_flux_Nm"][0], 0.0)
                    self.assertAlmostEqual(sample["outward_face_momentum_flux_Nm"][-1],
                                           sample["total_thermal_torque_Nm"], places=13)
                    np.testing.assert_allclose(result["steady_shell_budget_residual_Nm"], 0, atol=1e-13)

    def test_nonconstant_source_radial_refinement_rediscovers_quadratic_profile(self):
        errors = []
        for intervals in (8, 16, 32):
            edges = np.linspace(0, 1, intervals + 1)
            case, _ = cylinder(edges)
            # If S = 0.032 * psi, the exact profile is edge + 2500 * (1 - psi**2).
            case["samples"][0]["beam_sources"]["nbi1.full"]["thermal_torque_Nm"] = (
                0.032 * (edges[1:] + edges[:-1]) / 2 * case["equilibrium"]["shell_volume_m3"]
            ).tolist()
            actual = solve_rotation(case)["samples"][0]["omega_rad_s"]
            mean_psi_squared = (edges[1:]**2 + edges[1:] * edges[:-1] + edges[:-1]**2) / 3
            exact = 17 + 2500 * (1 - mean_psi_squared)
            errors.append(np.max(np.abs(actual - exact)))
        self.assertGreater(errors[0] / errors[1], 3.8)
        self.assertGreater(errors[1] / errors[2], 3.8)

    def test_decay_has_first_order_time_convergence(self):
        case, _ = cylinder([0, 1], torque_density=0, diffusivity=0.03125, edge_omega=0)
        case["initial_omega_rad_s"] = [1.0]
        case["samples"].append(copy.deepcopy(case["samples"][0]))
        case["samples"][-1]["time_s"] = 1.0
        errors = []
        for max_step in (0.1, 0.05, 0.025):
            data = solve_rotation(case, max_step_s=max_step)
            errors.append(abs(data["samples"][-1]["omega_rad_s"][0] - math.exp(-1)))
            interval = data["intervals"][0]
            self.assertLessEqual(interval["max_substep_s"], max_step)
            self.assertAlmostEqual(interval["global_budget_residual_Nm_s"], 0.0, places=18)
        self.assertGreater(errors[0] / errors[1], 1.9)
        self.assertGreater(errors[1] / errors[2], 1.9)

    def test_transient_conserves_momentum_while_inertia_changes(self):
        case, _ = cylinder([0, 1], torque_density=0, diffusivity=0, edge_omega=0)
        case["initial_omega_rad_s"] = [8.0]
        case["samples"].append(copy.deepcopy(case["samples"][0]))
        case["samples"][-1]["time_s"] = 1.0
        case["samples"][-1]["background"]["thermal_ion_mass_density_kg_m3"] = [4e-7]
        result = solve_rotation(case, max_step_s=0.21)
        first, final = result["samples"]
        self.assertAlmostEqual(final["omega_rad_s"][0], 4.0, places=13)
        self.assertAlmostEqual(final["total_angular_momentum_kg_m2_s"],
                               first["total_angular_momentum_kg_m2_s"], places=18)

    def test_previous_and_linear_sources_use_correct_interval_impulse(self):
        case = read_case(FIXTURE)
        previous = solve_rotation(case, max_step_s=0.007)
        self.assertEqual([row["total_thermal_torque_Nm"] for row in previous["samples"]],
                         [1.0, -1.0, 0.0, 0.0])
        self.assertGreater(previous["samples"][2]["shell_thermal_torque_Nm"][0], 0.0)
        self.assertLess(previous["samples"][2]["shell_thermal_torque_Nm"][-1], 0.0)
        for interval, expected in zip(previous["intervals"], (0.02, -0.02, 0.0)):
            self.assertAlmostEqual(math.fsum(interval["shell_applied_impulse_Nm_s"]), expected, places=15)
            self.assertAlmostEqual(interval["global_budget_residual_Nm_s"], 0, places=15)
            np.testing.assert_allclose(interval["shell_budget_residual_Nm_s"], 0.0, atol=1e-15)
        case["torque_interpolation"] = "linear"
        linear = solve_rotation(case, max_step_s=0.007)
        for interval, expected in zip(linear["intervals"], (0.0, -0.01, 0.0)):
            self.assertAlmostEqual(math.fsum(interval["shell_applied_impulse_Nm_s"]), expected, places=15)

    def test_pure_outward_pinch_respects_upwind_density_and_local_torque(self):
        case, _ = cylinder([0, 0.4, 1], torque_density=0, diffusivity=0)
        case["transport"]["face_pinch_m_s"] = [0.0, 1.0, 1.0]
        source = case["samples"][0]["beam_sources"]["nbi1.full"]
        source["thermal_torque_Nm"] = [1.0, -1.0]
        source["injected_power_MW"] = 0.0
        case["samples"][0]["background"]["thermal_ion_mass_density_kg_m3"] = [2e-7, 4e-7]
        sample = solve_rotation(case)["samples"][0]
        self.assertEqual(sample["total_thermal_torque_Nm"], 0.0)
        np.testing.assert_allclose(sample["outward_face_momentum_flux_Nm"], [0.0, 1.0, 0.0])
        factor = case["equilibrium"]["face_advection_geometry_m4"][1]
        np.testing.assert_allclose(sample["omega_rad_s"], [1 / (factor * 2e-7), 0.0])

    def test_singular_steady_case_and_nonfinite_input_fail_clearly(self):
        case, _ = cylinder([0, 1], diffusivity=0)
        with self.assertRaisesRegex(ValueError, "singular"):
            solve_rotation(case)
        case = read_case(FIXTURE)
        with self.assertRaisesRegex(ValueError, "positive and finite"):
            solve_rotation(case, max_step_s=float("inf"))
        case["samples"][0]["beam_sources"]["nbi1.full"]["thermal_torque_Nm"][0] = float("nan")
        with self.assertRaises(ValidationError):
            solve_rotation(case)

    def test_cli_writes_result_atomically_and_preserves_output_on_invalid_case(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "result.json"
            with patch("sys.argv", ["rotation_transport", str(FIXTURE), str(output)]):
                self.assertEqual(main(), 0)
            valid_bytes = output.read_bytes()
            self.assertEqual(read_case(output)["format"], "hi-fns-rotation-result")
            invalid = Path(directory) / "invalid.json"
            invalid.write_text("{}", encoding="utf-8")
            with patch("sys.argv", ["rotation_transport", str(invalid), str(output)]):
                with patch("sys.stderr"):
                    self.assertEqual(main(), 2)
            self.assertEqual(output.read_bytes(), valid_bytes)
