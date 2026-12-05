"""Reconcile Stage 3 feedback against independent integrals and run a second case."""

from copy import deepcopy
import json
from pathlib import Path
import unittest

import numpy as np
from beamplasma.operating_point import EquilibriumModel

from benchmarks.stage3_roundtrip import next_case
from profile_case import run_profile_case

EXAMPLES = Path(__file__).with_name("examples")


@unittest.skipUnless(hasattr(EquilibriumModel, "profile_step"), "requires Stage 3 BeamPlasma")
class FeedbackAcceptance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case = json.loads((EXAMPLES / "ponte-background-case-v1.json").read_text())
        cls.result = run_profile_case(cls.case)
        if cls.result["status"] != "ok":
            raise AssertionError(cls.result.get("error"))
        cls.feedback = cls.result["feedback"]

    def quantity(self, key):
        return self.result["scientific"]["result"]["quantities"][key]["values"]

    def test_native_birth_heating_and_current_ledgers(self):
        shells = self.feedback["beam_shells"]
        raw = confined = 0.0
        for trace in shells:
            energy = trace["energy_J"]
            traced = sum(trace["traced_raw_birth_s"]) * energy
            self.assertAlmostEqual(traced + trace["transmitted_W"] + trace["intercepted_W"],
                                   trace["injected_W"], places=6)
            raw += sum(trace["solver_raw_birth_s"]) * energy
            confined += sum(trace["solver_post_prompt_birth_s"]) * energy * (1 - trace["cx_loss_power_fraction"])
        np.testing.assert_allclose(raw, self.quantity("power.nbi_captured"), atol=1e-6)
        np.testing.assert_allclose(confined, self.quantity("power.confined_birth"), atol=1e-6)
        radial = self.feedback["radial_sources"]
        weights = radial["volume_weight_m3"]
        np.testing.assert_allclose(np.sum(np.asarray(radial["confined_birth_power_density_W_m3"]) @ weights),
                                   confined, atol=1e-6)
        for channel in ("electron", "ion"):
            actual = np.dot(radial["heating"][channel]["density_W_m3"], weights)
            np.testing.assert_allclose(actual, self.quantity(f"power.nbi_{channel}_heat"), atol=1e-6)
        current = self.feedback["current"]["radial"]
        for key in ("nb", "bs"):
            j = np.asarray(current[f"j_{key}_A_m2"])
            area = current[f"area_{key}_m2"]
            np.testing.assert_allclose(np.dot((j[:-1] + j[1:]) / 2, np.diff(area)), current[f"I_{key}_A"],
                                       atol=1e-6)
        map_ = self.feedback["current"]["map"]
        np.testing.assert_allclose(np.sum(np.asarray(map_["area_weight_m2"]) * map_["j_non_inductive_A_m2"]),
                                   current["I_nb_A"] + current["I_bs_A"], atol=1e-6)

    def test_projection_and_poloidal_variation_in_attenuation(self):
        projection = self.feedback["projection"]
        np.testing.assert_allclose(np.bincount(projection["shell_index"], weights=projection["shell_mean_weight"]),
                                   1.0, atol=1e-12)
        field = self.feedback["field"]
        self.assertEqual(field["axis_order"], ["Z", "R"])
        self.assertEqual(np.shape(field["B_Z_T"]), (len(field["z_m"]), len(field["r_m"])))
        case = deepcopy(self.case)
        for key in ("ne", "Te", "Ti"):
            case["background"][key].reverse()
        reflected = run_profile_case(case)
        self.assertEqual(reflected["status"], "ok", reflected.get("error"))
        changed = reflected["scientific"]["result"]["quantities"]["power.nbi_captured"]["values"]
        self.assertGreater(abs(changed - self.quantity("power.nbi_captured")), 1e3)
        np.testing.assert_allclose(reflected["feedback"]["projection"]["shell_ne_m3"],
                                   projection["shell_ne_m3"], rtol=2e-6)

    def test_roundtrip_and_prescribed_pressure(self):
        result = json.loads(json.dumps(self.result, allow_nan=False))
        second = run_profile_case(next_case(self.case, result))
        self.assertEqual(second["status"], "ok", second.get("error"))
        diagnostics = second["equilibrium_diagnostics"]
        self.assertFalse(diagnostics["pressure_map"]["enters_magnetic_solve"])
        self.assertAlmostEqual(diagnostics["signed_current_A"], 1.5e6)
        self.assertNotEqual(second["feedback"]["field"]["axis_m"], self.feedback["field"]["axis_m"])

    def test_feedback_with_native_1d_input_and_map_validation(self):
        case = json.loads((EXAMPLES / "ponte-profile-case-v1.json").read_text())
        case.update(equilibrium="analytical_miller", feedback=True)
        result = run_profile_case(case)
        self.assertEqual(result["status"], "ok", result.get("error"))
        self.assertIsNone(result["feedback"]["projection"])
        case = deepcopy(self.case)
        case["background"]["valid"] = [[True, True, True], [True, False, True], [True, True, True]]
        case["background"]["ne"][1][1] = None
        rejected = run_profile_case(case)
        self.assertEqual(rejected["error"]["code"], "background_failed")
        self.assertIn("invalid nodes", rejected["error"]["message"])
