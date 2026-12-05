"""Contract checks for the Stage 1 headless operating-point interface."""

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from beamplasma.operating_point import EquilibriumModel
from profile_case import run_profile_case

ROOT = Path(__file__).resolve().parent
EXAMPLE = ROOT / "examples" / "ponte-profile-case-v1.json"


class ProfileCaseAcceptance(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(EXAMPLE.read_text(encoding="utf-8"))

    def quantities(self, result):
        self.assertEqual(result["status"], "ok", result.get("error"))
        return result["scientific"]["result"]["quantities"]

    def test_power_balance_matches_stage_zero_for_all_providers(self):
        reference = json.loads((ROOT / "results" / "stage0-baseline.json").read_text())["cases"]["PONTE"]
        checks = {
            "plasma.electron_temperature_balance": "Te_keV",
            "plasma.ion_temperature_balance": "Ti_keV",
            "power.nbi_electron_heat": "P_e_w",
            "power.nbi_ion_heat": "P_i_w",
            "fusion.dt_thermal_power": "pf_thermal_w",
            "fusion.dt_beam_target_power": "pf_beam_w",
            "fusion.dd_thermal_power": "pf_dd_thermal_w",
        }
        for provider, label in (("reduced_0.5D", "Reduced 0.5D"),
                                ("analytical_miller", "Analytical Miller"),
                                ("calculated_2d", "Calculated 2D")):
            with self.subTest(provider=provider):
                self.case["equilibrium"] = provider
                result = run_profile_case(self.case)
                quantities = self.quantities(result)
                expected = reference["points"][label]
                for identifier, key in checks.items():
                    np.testing.assert_allclose(quantities[identifier]["values"],
                                               expected["operating_point"][key], rtol=1e-7)
                np.testing.assert_allclose(quantities["current.nbi"]["values"],
                                           expected["current"]["I_nb_A"], rtol=1e-7)
                self.assertIsNone(result["scientific"]["result"]["scan"])

    @unittest.skipUnless(hasattr(EquilibriumModel, "prescribed_profile_point"), "requires Stage 1 BeamPlasma")
    def test_prescribed_non_native_profiles_reach_physics(self):
        self.case.update(thermal_mode="prescribed", equilibrium="analytical_miller")
        self.case["profiles"]["Te"] = [5, 4, 4.2, 3, 2, 1]
        self.case["profiles"]["Ti"] = [3, 2.5, 3.2, 2.1, 1.5, 1]
        self.case["profiles"]["ne"][3] *= 0.85
        original = deepcopy(self.case)
        cold = run_profile_case(self.case)
        quantities = self.quantities(cold)
        self.assertEqual(self.case, original)
        self.assertEqual(quantities["plasma.electron_temperature_axis"]["values"], 5)
        self.assertEqual(quantities["plasma.ion_temperature_axis"]["values"], 3)
        profile = quantities["plasma.electron_temperature_profile"]["values"]
        rho = cold["scientific"]["result"]["grids"]["plasma_rho"]["coordinates"][0]["values"]
        np.testing.assert_allclose(profile, np.interp(rho, self.case["profiles"]["rho"],
                                                      self.case["profiles"]["Te"]))
        self.assertAlmostEqual(quantities["balance.injected_power_residual"]["values"], 0, places=6)
        self.assertAlmostEqual(quantities["balance.confined_birth_power_residual"]["values"], 0, places=6)
        self.case["profiles"]["Te"] = [x * 1.3 for x in self.case["profiles"]["Te"]]
        hot = self.quantities(run_profile_case(self.case))
        self.assertNotEqual(hot["power.nbi_electron_heat"]["values"], quantities["power.nbi_electron_heat"]["values"])

    @unittest.skipUnless(hasattr(EquilibriumModel, "prescribed_profile_point"), "requires Stage 1 BeamPlasma")
    def test_calculated_2d_prescribed_thermal_only(self):
        self.case.update(thermal_mode="prescribed", equilibrium="calculated_2d")
        for beam in self.case["beams"]:
            beam["power_MW"] = 0.0
        quantities = self.quantities(run_profile_case(self.case))
        self.assertGreater(quantities["fusion.dt_thermal_power"]["values"], 0)
        self.assertEqual(quantities["fusion.dt_beam_target_power"]["values"], 0)
        self.assertEqual(quantities["current.nbi"]["values"], 0)

    def test_validation_and_cli_error(self):
        for key, value, path in (("rho", [0, .2, .2, .7, .9, 1], "profiles.rho"),
                                 ("units", {"ne": "cm^-3"}, "profiles.units"),
                                 ("Ti", [3, 2, 3, 2, 1, 1], "profiles.Ti")):
            with self.subTest(key=key):
                case = deepcopy(self.case)
                case["profiles"][key] = value
                result = run_profile_case(case)
                self.assertEqual(result["status"], "error")
                self.assertEqual(result["error"]["path"], path)
        self.case["plasma"]["tritium_fraction"] = 0.9
        with tempfile.TemporaryDirectory() as folder:
            source, target = (Path(folder) / name for name in ("source.json", "result.json"))
            source.write_text(json.dumps(self.case), encoding="utf-8")
            process = subprocess.run([sys.executable, "-m", "profile_case", str(source), str(target)],
                                     cwd=ROOT.parent, check=False)
            self.assertEqual(process.returncode, 2)
            result = json.loads(target.read_text(encoding="utf-8"))
            self.assertEqual(result["error"]["path"], "plasma")


if __name__ == "__main__":
    unittest.main()
