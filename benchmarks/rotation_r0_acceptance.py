"""Regression checks for the rotation R0 case format and synthetic source."""

import copy
import math
from pathlib import Path
import tempfile
import unittest

from jsonschema.exceptions import ValidationError

from benchmarks.rotation_r0 import read_case, validate_case


FIXTURE = Path(__file__).with_name("examples") / "rotation-synthetic-case-v1.json"


class RotationCaseTest(unittest.TestCase):
    def setUp(self):
        self.case = read_case(FIXTURE)

    def test_synthetic_source_signs_and_cancellation(self):
        validate_case(self.case)
        totals = [
            [math.fsum(shell) for shell in zip(
                *(source["thermal_torque_Nm"] for source in sample["beam_sources"].values())
            )]
            for sample in self.case["samples"]
        ]
        for total, expected in zip(map(math.fsum, totals), (1.0, -1.0, 0.0, 0.0)):
            self.assertAlmostEqual(total, expected)
        self.assertGreater(totals[2][0], 0)
        self.assertLess(totals[2][-1], 0)

    def test_wrong_version_negative_diffusion_and_bad_direction_are_rejected(self):
        for row, key, value in (
            (self.case, "schema_version", 2),
            (self.case["transport"], "face_diffusivity_m2_s", [1.0, -1.0, 1.0, 1.0]),
            (self.case["beam_components"][0], "direction", "forward"),
        ):
            with self.subTest(key=key):
                original = row[key]
                row[key] = value
                with self.assertRaises(ValidationError):
                    validate_case(self.case)
                row[key] = original

    def test_wrong_lengths_unsorted_grid_and_out_of_order_time_are_rejected(self):
        for row, key, value in (
            (self.case["equilibrium"], "psi_n_edges", [0.0, 0.64, 0.25, 1.0]),
            (self.case["equilibrium"], "shell_volume_m3", [1.0, 2.0]),
            (self.case["samples"][1], "time_s", self.case["samples"][0]["time_s"]),
            (self.case["samples"][0]["beam_sources"]["nbi1.full"], "thermal_torque_Nm", [0.6]),
        ):
            with self.subTest(key=key):
                original = row[key]
                row[key] = value
                with self.assertRaises(ValueError):
                    validate_case(self.case)
                row[key] = original

    def test_component_identities_are_required_and_unique(self):
        for duplicate in (True, False):
            with self.subTest(duplicate=duplicate):
                case = copy.deepcopy(self.case)
                if duplicate:
                    case["beam_components"].append(case["beam_components"][0])
                else:
                    del case["samples"][0]["beam_sources"]["nbi1.full"]
                with self.assertRaises(ValueError):
                    validate_case(case)

    def test_strict_json_rejects_nonfinite_values_and_duplicate_keys(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "case.json"
            for payload in ('{"x": NaN}', '{"x": 1e500}', '{"x": 1, "x": 2}'):
                with self.subTest(payload=payload):
                    path.write_text(payload, encoding="utf-8")
                    with self.assertRaises(ValueError):
                        read_case(path)
