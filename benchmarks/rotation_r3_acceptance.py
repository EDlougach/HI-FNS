"""Full-orbit source substitution, signed remap and seed-uncertainty checks."""

import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from rotation_case import read_case
from rotation_orbit_compare import compare_orbits, main, orbit_request
from rotation_transport import solve_rotation


FIXTURE = Path(__file__).with_name("examples") / "rotation-synthetic-case-v1.json"


def synthetic_pair():
    """Invented two-beam reference and full-orbit-style torque tallies."""
    reference = read_case(FIXTURE)
    reference["case_id"] = "synthetic-orbit-comparison"
    reference["samples"] = [reference["samples"][2]]
    export = {
        "format": "hi-fns-full-orbit-torque",
        "schema_version": 1,
        "reference_sha256": orbit_request(reference)["reference_sha256"],
        "backend": "LOCUST",
        "backend_version": "synthetic fixture",
        "orbit_mode": "full_orbit",
        "sign_to_co_current": -1,
        "thermalization_accounting": "separate",
        "setup": {
            "equilibrium_input": "Synthetic axisymmetric geometry",
            "wall_model": "Synthetic wall used to label this fixture",
            "birth_source": "Invented source profiles",
            "collision_model": "Invented channel tallies",
            "prompt_loss_definition": "Invented power lost on first orbit",
        },
        "reference_prompt_loss_power_MW": {"nbi1.full": 0.02, "nbi2.full": 0.1},
        "reference_prompt_loss_source": "Synthetic matched-definition loss estimates",
        "levels": [],
    }
    for name, dt, edges in (("base", 2e-10, [0.0, 0.5, 1.0]),
                            ("refined", 1e-10, [0.0, 0.25, 0.5, 1.0])):
        replicates = []
        for seed, jitter in ((10, -0.10), (11, 0.10)):
            co = np.array([0.75 + jitter, 0.25])
            counter = np.array([-0.25 - jitter, -0.75])
            if name == "refined":
                co = np.r_[0.5 * co[0], 0.5 * co[0], co[1]]
                counter = np.r_[0.5 * counter[0], 0.5 * counter[0], counter[1] - 0.2]
            sources = {}
            for key, torque, loss in (("nbi1.full", co, 0.04), ("nbi2.full", counter, 0.25 + jitter)):
                sources[key] = dict(
                    injected_power_MW=1.5, prompt_loss_power_MW=loss,
                    collisional=(-torque * 0.50).tolist(),
                    return_current=(-torque * 0.25).tolist(),
                    thermalization=(-torque * 0.25).tolist(),
                )
            replicates.append(dict(seed=seed, marker_count=2000 if name == "refined" else 1000,
                                   beam_sources=sources))
        export["levels"].append(dict(id=name, max_orbit_step_s=dt, psi_n_edges=edges, replicates=replicates))
    return reference, export


class RotationOrbitTest(unittest.TestCase):
    def setUp(self):
        self.reference, self.export = synthetic_pair()

    def test_signed_remap_and_reference_case_stay_independent(self):
        original = copy.deepcopy(self.reference)
        report = compare_orbits(self.reference, self.export)
        self.assertEqual(self.reference, original)
        base = report["levels"][0]
        np.testing.assert_allclose(base["full_orbit_cumulative_torque_Nm"]["mean"], [0.0, 0.25, 0.36, 0.0],
                                   atol=1e-14)
        result = solve_rotation(base["substituted_mean_case"])["samples"][0]
        np.testing.assert_allclose(result["omega_rad_s"], base["full_orbit_omega_rad_s"]["mean"], rtol=1e-12)
        self.assertEqual(base["substituted_mean_case"]["transport"], self.reference["transport"])
        self.assertEqual(base["substituted_mean_case"]["equilibrium"], self.reference["equilibrium"])
        self.assertAlmostEqual(base["beams"]["nbi2.full"]["prompt_loss_power_delta_MW"], 0.15)
        self.assertAlmostEqual(base["beams"]["nbi1.full"]["full_orbit_total_torque_Nm"]["mean"], 1.0)
        self.assertAlmostEqual(base["beams"]["nbi2.full"]["full_orbit_total_torque_Nm"]["mean"], -1.0)

    def test_seed_covariance_is_preserved_and_refinement_is_reported(self):
        report = compare_orbits(self.reference, self.export)
        base, fine = report["levels"]
        for beam in base["beams"].values():
            self.assertAlmostEqual(beam["full_orbit_cumulative_torque_Nm"]["standard_error"][-1], 0.1)
            for entry in beam["channels_Nm"].values():
                self.assertLess(entry["max_abs_remap_integral_error_Nm"], 1e-14)
        # Each seed transfers opposing torque perturbations, so combined error is zero.
        np.testing.assert_allclose(base["full_orbit_cumulative_torque_Nm"]["standard_error"], 0, atol=1e-14)
        np.testing.assert_allclose(base["full_orbit_omega_rad_s"]["standard_error"], 0, atol=1e-9)
        self.assertAlmostEqual(fine["full_orbit_cumulative_torque_Nm"]["mean"][-1], -0.2)
        delta = report["refinement_from_first_level"][0]
        self.assertAlmostEqual(delta["max_abs_cumulative_torque_change_Nm"], 0.2)
        self.assertGreater(delta["max_abs_omega_change_rad_s"], 0.0)

    def test_single_seed_carries_unknown_error_and_missing_reference_loss(self):
        self.export["levels"] = self.export["levels"][:1]
        self.export["levels"][0]["replicates"] = self.export["levels"][0]["replicates"][:1]
        del self.export["reference_prompt_loss_power_MW"]
        del self.export["reference_prompt_loss_source"]
        beam = compare_orbits(self.reference, self.export)["levels"][0]["beams"]["nbi2.full"]
        self.assertIsNone(beam["full_orbit_prompt_loss_power_MW"]["standard_error"])
        self.assertIsNone(beam["prompt_loss_power_delta_MW"])

    def test_optional_nubeam_audit_and_inclusive_collisional_torque(self):
        samples = self.reference["samples"][0]
        self.reference["provenance"]["beam_configuration_id"] = "synthetic-beams"
        audit = dict(format="hi-fns-nubeam-import-report", schema_version=1,
                     equilibrium_id=self.reference["equilibrium"]["id"],
                     beam_configuration_id="synthetic-beams",
                     time_s=[samples["time_s"]], target_psi_n_edges=self.reference["equilibrium"]["psi_n_edges"],
                     beams={})
        for item in self.reference["beam_components"]:
            native = np.asarray(samples["beam_sources"][item["id"]]["thermal_torque_Nm"])
            audit["beams"][item["beamline_id"]] = {"remapped_channels_Nm": {
                name: [(factor * native).tolist()]
                for name, factor in (("total", 1), ("collisional", .50), ("return_current", .25),
                                     ("thermalization", .25))
            }}
        self.export["reference_sha256"] = orbit_request(self.reference)["reference_sha256"]
        self.export["thermalization_accounting"] = "included_in_collisional"
        for level in self.export["levels"]:
            for replicate in level["replicates"]:
                for channels in replicate["beam_sources"].values():
                    channels["collisional"] = (np.array(channels["collisional"]) +
                                               channels.pop("thermalization")).tolist()
        report = compare_orbits(self.reference, self.export, nubeam_audit=audit)
        base = report["levels"][0]["beams"]["nbi1.full"]["channels_Nm"]
        self.assertNotIn("thermalization", base)
        np.testing.assert_allclose(base["collisional"]["reference_shell"], [.45, .225, .075])
        audit["beams"]["nbi1"]["remapped_channels_Nm"]["total"][0][0] = 0
        with self.assertRaisesRegex(ValueError, "audit torque does not match"):
            compare_orbits(self.reference, self.export, nubeam_audit=audit)

    def test_rejects_mismatched_cases_powers_and_duplicate_seeds(self):
        changed = copy.deepcopy(self.reference)
        changed["samples"][0]["edge_omega_rad_s"] += 1
        with self.assertRaisesRegex(ValueError, "different reference"):
            compare_orbits(changed, self.export)
        original = copy.deepcopy(self.export)
        self.export["levels"][0]["replicates"][1]["seed"] = 10
        with self.assertRaisesRegex(ValueError, "unique"):
            compare_orbits(self.reference, self.export)
        original["levels"][0]["replicates"][0]["beam_sources"]["nbi1.full"]["injected_power_MW"] = 2
        with self.assertRaisesRegex(ValueError, "Injected power differs"):
            compare_orbits(self.reference, original)

    def test_cli_writes_preparation_and_comparison(self):
        with tempfile.TemporaryDirectory() as directory:
            reference, export, handoff, report = [
                Path(directory) / filename for filename in ("reference.json", "export.json", "handoff.json", "report.json")
            ]
            reference.write_text(json.dumps(self.reference), encoding="utf-8")
            export.write_text(json.dumps(self.export), encoding="utf-8")
            with patch("sys.argv", ["rotation_orbit_compare", "prepare", str(reference), str(handoff)]):
                self.assertEqual(main(), 0)
            self.assertEqual(read_case(handoff)["reference_sha256"], self.export["reference_sha256"])
            with patch("sys.argv", ["rotation_orbit_compare", "compare", str(reference), str(export), str(report)]):
                self.assertEqual(main(), 0)
            self.assertEqual(read_case(report)["format"], "hi-fns-full-orbit-comparison")
