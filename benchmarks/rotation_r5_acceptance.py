"""Fixed-power scan, continuous target range and TRANSP overlay checks."""

import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from netCDF4 import Dataset
import numpy as np

from benchmarks.rotation_r2_acceptance import FIXTURE, write_cdf
from rotation_case import read_case
from rotation_nubeam import import_nubeam
from rotation_scan import main, run_scan
from rotation_scan_reference import read_cdf_reference
from rotation_torque_cache import make_cache, scale_case
from rotation_transport import solve_rotation


def synthetic_study(folder):
    """Create reproducible synthetic inputs for two scenarios and an overlay."""
    template = read_case(FIXTURE)
    template["samples"] = [template["samples"][1]]
    mapping = {
        "format": "hi-fns-nubeam-map",
        "schema_version": 1,
        "run_id": "invented",
        "equilibrium_id": template["equilibrium"]["id"],
        "beam_configuration_id": "synthetic-fixed-beams",
        "sign_to_co_current": -1,
        "source_psi_n_edges": [0.0, 0.5, 1.0],
        "beam_numbers": {"nbi1": 1, "nbi2": 2},
    }
    reference, anchors = None, []
    for label, powers in (("co", (2.0, 0.0)), ("counter", (0.0, 2.0)), ("both", (2.0, 2.0))):
        template["case_id"] = "synthetic-scan-" + label
        path = folder / (label + ".CDF")
        write_cdf(path, powers)
        case, _ = import_nubeam(template, path, mapping)
        if label == "both":
            reference = case
        else:
            anchors.append(case)
    cache = make_cache(anchors)
    source_variant = copy.deepcopy(anchors[1])
    source_variant["case_id"] = "synthetic-counter-stronger"
    source = source_variant["samples"][0]["beam_sources"]["nbi2.total"]
    source["thermal_torque_Nm"] = [1.12 * value for value in source["thermal_torque_Nm"]]
    variant = make_cache([anchors[0], source_variant])
    reference_profile = {
        "format": "hi-fns-rotation-scan-reference",
        "schema_version": 1,
        "id": "Synthetic coupled MMM",
        "scenario_id": "nominal",
        "source": "Invented profile used to check the coupled comparison workflow.",
        "kind": "coupled_mmm",
        "beam_configuration_id": mapping["beam_configuration_id"],
        "total_power_MW": 4.0,
        "counter_fraction": 0.64,
        "psi_n": [0.10, 0.44, 0.85],
        "omega_rad_s": [800000.0, 750000.0, 700000.0],
    }
    documents = dict(case=reference, cache=cache, variant=variant, comparison=reference_profile)
    for name, document in documents.items():
        (folder / f"{name}.json").write_text(json.dumps(document), encoding="utf-8")
    study = {
        "format": "hi-fns-rotation-scan",
        "schema_version": 1,
        "scan_id": "Synthetic 4 MW co/counter study",
        "total_power_MW": 4.0,
        "co_beamline_id": "nbi1",
        "counter_beamline_id": "nbi2",
        "counter_fractions": [0.1, 0.3, 0.5, 0.7, 0.9],
        "targets": [
            {"id": "Mid-radius rotation", "quantity": "omega_rad_s", "psi_n": 0.44,
             "minimum": -500000.0, "maximum": 500000.0},
            {"id": "Mid-radius shear", "quantity": "domega_dpsi_n_rad_s", "psi_n": 0.45,
             "minimum": -4000000.0, "maximum": 4000000.0},
        ],
        "scenarios": [
            {"id": "nominal", "case": "case.json", "cache": "cache.json"},
            {"id": "stronger counter", "case": "case.json", "cache": "variant.json",
             "edge_omega_rad_s": -12000, "diffusivity_scale": 0.9, "pinch_scale": 1.2},
        ],
        "reference_files": ["comparison.json"],
    }
    return study, documents


class RotationScanTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)
        self.study, self.documents = synthetic_study(self.folder)

    def test_interpolated_profiles_match_independent_steady_solves(self):
        report = run_scan(self.study, base_dir=self.folder)
        for scenario, spec, cache in zip(report["scenarios"], self.study["scenarios"], ("cache", "variant")):
            for point in scenario["points"]:
                direct = scale_case(self.documents[cache], self.documents["case"],
                                    power_overrides=point["beam_power_MW"])
                for key, name in (("diffusivity_scale", "face_diffusivity_m2_s"), ("pinch_scale", "face_pinch_m_s")):
                    direct["transport"][name] = [value * spec.get(key, 1) for value in direct["transport"][name]]
                direct["samples"][0]["edge_omega_rad_s"] = spec.get("edge_omega_rad_s", 0)
                expected = solve_rotation(direct)["samples"][0]
                np.testing.assert_allclose(point["omega_rad_s"], expected["omega_rad_s"], atol=1e-8)
                self.assertAlmostEqual(point["cumulative_torque_Nm"][-1], expected["total_thermal_torque_Nm"])
                self.assertAlmostEqual(sum(point["beam_power_MW"].values()), 4)
        nominal = report["scenarios"][0]
        self.assertAlmostEqual(nominal["balanced_counter_fraction"], 0.5)
        balanced = next(point for point in nominal["points"] if point["counter_fraction"] == 0.5)
        self.assertGreater(max(abs(value) for value in balanced["cumulative_torque_Nm"]), 0.4)
        self.assertAlmostEqual(balanced["cumulative_torque_Nm"][-1], 0.0)

    def test_continuous_range_solves_targets_between_scan_points(self):
        study = self.study
        study["reference_files"] = []
        study["targets"] = [{"id": "Rotation", "quantity": "omega_rad_s", "psi_n": 0.44, "maximum": 1e9}]
        report = run_scan(study, base_dir=self.folder)
        points = report["scenarios"][0]["points"]
        self.assertGreater(points[0]["target_values"]["Rotation"], points[-1]["target_values"]["Rotation"])
        expected = 0.42
        weight = (expected - 0.1) / (0.9 - 0.1)
        lo, hi = [row["target_values"]["Rotation"] for row in (points[0], points[-1])]
        study["targets"][0]["maximum"] = (1 - weight) * lo + weight * hi
        nominal = run_scan(study, base_dir=self.folder)["scenarios"][0]
        self.assertAlmostEqual(nominal["target_counter_fraction_range"][0], expected)
        self.assertEqual(nominal["target_counter_fraction_range"][1], 0.9)
        report = run_scan(study, base_dir=self.folder)
        scenario_intervals = [row["target_counter_fraction_range"] for row in report["scenarios"]]
        expected_window = [max(row[0] for row in scenario_intervals), min(row[1] for row in scenario_intervals)]
        np.testing.assert_allclose(report["robust_counter_fraction_range"], expected_window)
        np.testing.assert_allclose(report["robust_counter_power_range_MW"], np.array(expected_window) * 4)

    def test_reference_is_scored_at_its_actual_power_and_flags_disagreement(self):
        report = run_scan(self.study, base_dir=self.folder)
        reference, = report["scenarios"][0]["references"]
        self.assertEqual(reference["counter_fraction"], 0.64)
        self.assertTrue(any(row["counter_fraction"] == 0.64 for row in report["scenarios"][1]["points"]))
        self.assertFalse(reference["targets_met"])
        self.assertTrue(reference["native_targets_met"])
        self.assertIsNotNone(report["robust_counter_fraction_range"])
        self.assertIn("Mid-radius rotation", reference["targets_outside_native_envelope"])
        self.assertGreater(reference["target_delta"]["Mid-radius rotation"], 1e5)

    def test_infeasible_target_and_inconsistent_reference_are_visible(self):
        self.study["targets"][0]["minimum"] = 1e9
        self.study["targets"][0]["maximum"] = None
        self.assertIsNone(run_scan(self.study, base_dir=self.folder)["robust_counter_fraction_range"])
        self.documents["comparison"]["total_power_MW"] = 5
        (self.folder / "comparison.json").write_text(json.dumps(self.documents["comparison"]))
        with self.assertRaisesRegex(ValueError, "unmatched scenario, power"):
            run_scan(self.study, base_dir=self.folder)

    def test_cdf_reference_reads_separate_clocks_and_signed_profile(self):
        path = self.folder / "archive.CDF"
        write_cdf(path, (1.0, 3.0))
        with Dataset(path, "r+") as data:
            omega = data.createVariable("OMEGA", "f8", ("X", "t_profile"))
            omega.units = "RAD/SEC"
            omega[:] = [[1500.0, 1500.0], [200.0, 200.0]]
        mapping = {
            "format": "hi-fns-rotation-scan-reference-map",
            "schema_version": 1,
            "id": "Archive fixture",
            "scenario_id": "nominal",
            "source": "Synthetic CDF archive",
            "kind": "coupled_mmm",
            "beam_configuration_id": "synthetic-fixed-beams",
            "time_s": 0.02,
            "psi_n": [0.25, 0.75],
            "omega_sign_to_co_current": -1,
            "co_beam_number": 1,
            "counter_beam_number": 2,
        }
        profile = read_cdf_reference(path, mapping)
        self.assertEqual(profile["total_power_MW"], 4.0)
        self.assertEqual(profile["counter_fraction"], 0.75)
        np.testing.assert_allclose(profile["omega_rad_s"], [-1500, -200])
        with Dataset(path, "r+") as data:
            other = data.createVariable("PINJ03", "f8", ("t_power",))
            other.units = "WATTS"
            other[:] = [1e6, 1e6, 1e6]
        with self.assertRaisesRegex(ValueError, "additional injection"):
            read_cdf_reference(path, mapping)

    def test_cli_writes_replayable_result_without_overwriting_inputs(self):
        study_path, result_path = [self.folder / name for name in ("study.json", "result.json")]
        study_path.write_text(json.dumps(self.study))
        with patch("sys.argv", ["rotation_scan", "run", str(study_path), str(result_path)]):
            self.assertEqual(main(), 0)
        result = read_case(result_path)
        self.assertEqual(result["format"], "hi-fns-rotation-scan-result")
        self.assertEqual(len(result["scenarios"]), 2)
        case_path = self.folder / "case.json"
        previous = case_path.read_bytes()
        with patch("sys.argv", ["rotation_scan", "run", str(study_path), str(case_path)]):
            with patch("sys.stderr"):
                self.assertEqual(main(), 2)
        self.assertEqual(case_path.read_bytes(), previous)
