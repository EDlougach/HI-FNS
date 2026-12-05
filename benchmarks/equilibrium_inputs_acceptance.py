"""End-to-end version 1 profile cases for imported and resolved equilibria."""

import json
from pathlib import Path
import tempfile
import unittest

import beamplasma
import numpy as np

from profile_case import read_case, run_profile_case

EXAMPLE = Path(__file__).with_name("examples") / "ponte-profile-case-v1.json"


def write_geqdsk(path):
    """Circular synthetic LCFS with reversed F and known signed flux."""
    n = 65
    r = np.linspace(0.45, 1.55, n)
    z = np.linspace(-0.55, 0.55, n)
    psi = 0.1 * (1 - ((r[None, :] - 1)**2 + z[:, None]**2) / 0.4**2)
    angles = np.linspace(0, 2 * np.pi, 160, endpoint=False)
    boundary = np.column_stack((1 + 0.4 * np.cos(angles), 0.4 * np.sin(angles))).ravel()
    fields = np.r_[1.1, 1.1, 1, 0.45, 0, 1, 0, 0.1, 0, -1.5, 1e6, np.zeros(9),
                   -1.5 * np.ones(n), np.zeros(3*n), psi.ravel(), np.ones(n)]

    def records(data):
        return ["".join(f"{value:16.9E}" for value in data[i:i+5]) for i in range(0, len(data), 5)]

    rows = [f'{"Synthetic circular equilibrium":48}{0:4d}{n:4d}{n:4d}', *records(fields),
            f"{len(angles):5d}{0:5d}", *records(boundary)]
    path.write_text("\n".join(rows) + "\n", encoding="ascii")


@unittest.skipUnless(hasattr(beamplasma, "force_balance_equilibrium"), "requires Stage 2 BeamPlasma")
class EquilibriumInputsAcceptance(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(EXAMPLE.read_text(encoding="utf-8"))

    def check_point(self, result, provider):
        self.assertEqual(result["status"], "ok", result.get("error"))
        point = result["scientific"]["result"]
        self.assertEqual(point["fidelity"], provider)
        self.assertIsNone(point["scan"])
        np.testing.assert_allclose(point["quantities"]["current.prescribed_total"]["values"],
                                   abs(result["equilibrium_diagnostics"]["signed_current_A"]))
        return result["equilibrium_diagnostics"]

    def test_force_balance_and_target_fit_reach_the_point_solver(self):
        common = {"psi_n": [0, 0.5, 1], "pressure_Pa": [10000, 5000, 0], "grid_size": 65}
        for provider, inputs in (
            ("force_balance_1d", {**common, "f_T_m": [1.01, 1, 0.99]}),
            ("current_fit_1d", {**common, "edge_f_T_m": 0.99, "shell_edges": [0, 0.33, 0.67, 1],
                                "target_j_phi_A_m2": [1.4e6, 1.3e6, 1.2e6]}),
        ):
            with self.subTest(provider=provider):
                self.case.update(equilibrium=provider, equilibrium_input=inputs)
                result = run_profile_case(self.case)
                diagnostics = self.check_point(result, provider)
                self.assertTrue(diagnostics["force_balance_enforced"])
                self.assertLess(diagnostics["lcfs_max_relative_flux_residual"], 0.01)
                if provider == "current_fit_1d":
                    np.testing.assert_allclose(diagnostics["fit_residual_A_m2"], 0, atol=10)

    def test_current_map_retains_pressure_and_resolves_signed_current(self):
        r_edge, z_edge = beamplasma.MillerBoundary(0.65, 0.35, 2.2, -0.4).contour(161)
        inputs = {"r_m": [0.29, 1.01], "z_m": [-0.78, 0.78],
                  "j_phi_A_m2": [[-1e6, -1e6], [-1e6, -1e6]], "grid_size": 33,
                  "lcfs": {"r_m": r_edge.tolist(), "z_m": z_edge.tolist()},
                  "normalization": "preserve", "pressure_Pa": [[8000, 3000], [8000, 3000]]}
        provider = "prescribed_current_2d"
        self.case.update(thermal_mode="prescribed", equilibrium=provider, equilibrium_input=inputs)
        result = run_profile_case(self.case)
        diagnostics = self.check_point(result, provider)
        self.assertLess(diagnostics["signed_current_A"], 0)
        self.assertEqual(result["effective_inputs"]["plasma"]["ip_sign"], -1)
        self.assertEqual(result["effective_inputs"]["equilibrium_input"]["pressure_Pa"], inputs["pressure_Pa"])
        self.assertFalse(diagnostics["pressure_map"]["enters_magnetic_solve"])
        self.assertEqual(diagnostics["boundary_source"], "polygon")
        self.assertEqual(diagnostics["current_scale"], 1)
        inputs["normalization"] = "match_total"
        error = run_profile_case(self.case)["error"]
        self.assertEqual(error["code"], "equilibrium_failed")
        self.assertEqual(error["path"], "equilibrium_input")

    def test_import_uses_case_relative_path_and_file_signs(self):
        self.case["plasma"].update(major_radius=1.0, minor_radius=0.4, elongation=1.0, triangularity=0.0)
        self.case.update(equilibrium="geqdsk", equilibrium_input={"path": "test.geqdsk", "flux_scale": 1})
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            write_geqdsk(folder / "test.geqdsk")
            case = folder / "case.json"
            case.write_text(json.dumps(self.case), encoding="utf-8")
            result = read_case(case)
        diagnostics = self.check_point(result, "geqdsk")
        self.assertEqual(diagnostics["axis_m"], [1, 0])
        self.assertEqual(result["effective_inputs"]["plasma"]["bt_sign"], -1)
        self.assertEqual(result["effective_inputs"]["plasma"]["toroidal_field"], 1.5)
