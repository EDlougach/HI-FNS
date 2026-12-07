"""Controlled calibration and common-input replay checks for Stage R4."""

import copy
import math
from pathlib import Path
import tempfile
import unittest

from netCDF4 import Dataset
import numpy as np

from rotation_case import read_case
from rotation_replay import fit_native, score_replay
from rotation_transport import solve_rotation


FIXTURE = Path(__file__).with_name("examples") / "rotation-synthetic-case-v1.json"
DIFFUSION_SCALE = 1.4
PINCH_SCALE = 2.0
STEP = 0.002


def synthetic_case():
    case = read_case(FIXTURE)
    case["provenance"]["beam_configuration_id"] = "synthetic-fixed-NBI"
    return case


def reference_profile(case):
    model = copy.deepcopy(case)
    model["transport"]["face_diffusivity_m2_s"] = [
        DIFFUSION_SCALE * x for x in case["transport"]["face_diffusivity_m2_s"]
    ]
    model["transport"]["face_pinch_m_s"] = [PINCH_SCALE * x for x in case["transport"]["face_pinch_m_s"]]
    return solve_rotation(model, max_step_s=STEP)


def observations(case, role, shot_id):
    profile = reference_profile(case)
    return {
        "format": "hi-fns-rotation-observations",
        "schema_version": 1,
        "role": role,
        "machine": "synthetic",
        "shot_id": shot_id,
        "source": "Controlled numerical fixture with known diffusivity and pinch scales.",
        "case_id": case["case_id"],
        "profiles": [
            {
                "time_s": sample["time_s"],
                "points": [
                    {"psi_n": psi, "omega_rad_s": omega, "sigma_rad_s": 1000.0}
                    for psi, omega in zip(profile["psi_n_centres"], sample["omega_rad_s"])
                ],
            }
            for sample in profile["samples"]
        ],
        "spinup_traces": [{
            "id": "early-co-response",
            "psi_n": profile["psi_n_centres"][0],
            "points": [
                {"time_s": sample["time_s"], "omega_rad_s": sample["omega_rad_s"][0]}
                for sample in profile["samples"][:2]
            ],
        }],
    }


def write_mmm_cdf(path, case):
    profile = reference_profile(case)
    sample_rows = case["samples"]
    psi = np.asarray(profile["psi_n_centres"])
    times = [sample["time_s"] for sample in sample_rows]
    volume = 1e6 * np.asarray(case["equilibrium"]["shell_volume_m3"])
    offset = 300 + 200 * psi
    omega = np.array([sample["omega_rad_s"] for sample in profile["samples"]])
    omega[1:] += offset
    with Dataset(path, "w", format="NETCDF3_CLASSIC") as dataset:
        for name, count in (("t_profile", len(times)), ("t_power", len(times)), ("X", len(psi))):
            dataset.createDimension(name, count)

        def quantity(name, units, dims, values):
            var = dataset.createVariable(name, "f8", dims)
            var.units = units
            var[:] = values

        quantity("TIME3", "SECONDS", ("t_profile",), times)
        quantity("TIME", "seconds", ("t_power",), times)
        quantity("DVOL", "CM**3", ("t_profile", "X"), [volume] * len(times))
        quantity("OMEGA", "RAD/SEC", ("X", "t_profile"), omega.T)
        for key, name, scale, unit in (
            ("electron_density_m3", "NE", 1e-6, "N/CM**3"),
            ("electron_temperature_keV", "TE", 1000, "EV"),
            ("ion_temperature_keV", "TI", 1000, "EV"),
        ):
            values = np.asarray([sample["background"][key] for sample in sample_rows]) * scale
            quantity(name, unit, ("t_profile", "X"), values)
        for i, line in enumerate(("nbi1", "nbi2"), 1):
            sources = [sample["beam_sources"][line + ".full"] for sample in sample_rows]
            density = np.array([row["thermal_torque_Nm"] for row in sources]) / volume
            quantity(f"PINJ{i:02d}", "WATTS", ("t_power",),
                     [row["injected_power_MW"] * 1e6 for row in sources])
            for label, fraction in (("TQTOT", 1), ("TQCOL", 0.50), ("TQJB", 0.25), ("TQTH", 0.25)):
                quantity(f"{label}{i:02d}", "Nt-M/CM3", ("t_profile", "X"), fraction * density)

    return {
        "format": "hi-fns-mmm-replay-map",
        "schema_version": 1,
        "transport_model": "MMM",
        "omega_sign_to_co_current": 1,
        "predictive_rotation_evidence": "Synthetic PT_SOLVER replay for software verification",
        "lcfs_rotation_evidence": "Synthetic common prescribed LCFS rotation",
        "background_relative_tolerance": 1e-8,
        "initial_omega_tolerance_rad_s": 1e-8,
        "psi_n_centres": psi.tolist(),
        "edge_omega_rad_s": [row["edge_omega_rad_s"] for row in sample_rows],
        "nubeam_map": {
            "format": "hi-fns-nubeam-map",
            "schema_version": 1,
            "run_id": "synthetic-mmm",
            "equilibrium_id": case["equilibrium"]["id"],
            "beam_configuration_id": case["provenance"]["beam_configuration_id"],
            "sign_to_co_current": 1,
            "source_psi_n_edges": case["equilibrium"]["psi_n_edges"],
            "beam_numbers": {"nbi1": 1, "nbi2": 2},
        },
    }


class RotationReplayTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        training = synthetic_case()
        cls.calibration = fit_native(training, observations(training, "calibration", "cal"), max_step_s=STEP)

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.case = synthetic_case()
        # The held-out case has a different torque trace and its own diagnostic reference.
        self.case["case_id"] = "synthetic-holdout"
        for sample in self.case["samples"]:
            for source in sample["beam_sources"].values():
                source["thermal_torque_Nm"] = [value * 0.8 for value in source["thermal_torque_Nm"]]
        self.measured = observations(self.case, "held_out", "test")
        self.cdf = Path(temporary.name) / "mmm.CDF"
        self.manifest = write_mmm_cdf(self.cdf, self.case)

    def score(self):
        return score_replay(self.case, self.measured, self.calibration, self.cdf, self.manifest, max_step_s=STEP)

    def test_native_fit_recovers_the_known_scales(self):
        self.assertAlmostEqual(self.calibration["diffusivity_scale"], DIFFUSION_SCALE, places=6)
        self.assertAlmostEqual(self.calibration["pinch_scale"], PINCH_SCALE, places=6)
        self.assertEqual(self.calibration["fit_points"], 9)

    def test_shared_holdout_scores_omega_shear_and_spinup(self):
        # Add a valid but radially uncovered chord. The two models use the same nine retained points.
        self.measured["profiles"][1]["points"].insert(0, {"psi_n": 0.02, "omega_rad_s": 123.0})
        report = self.score()
        native = report["metrics"]["native"]
        mmm = report["metrics"]["mmm"]
        self.assertEqual(report["skipped_points"], {"initialization_time": 3, "outside_common_coverage": 1})
        self.assertEqual(native["omega_rad_s"]["count"], 9)
        self.assertLess(native["omega_rad_s"]["rmse"], 1e-6)
        self.assertAlmostEqual(mmm["domega_dpsi_n_rad_s"]["bias"], 200.0, places=8)
        self.assertAlmostEqual(mmm["omega_rad_s"]["bias"], np.mean(300 + 200 * np.array(self.manifest["psi_n_centres"])))
        self.assertAlmostEqual(mmm["omega_rad_s"]["standardized_rmse"], mmm["omega_rad_s"]["rmse"] / 1000)
        self.assertAlmostEqual(report["spinup"][0]["native_t50_error_s"], 0.0, places=12)
        self.assertLess(report["spinup"][0]["mmm_t50_error_s"], 0.0)
        self.assertEqual(report["common_input_audit"]["max_initial_omega_difference_rad_s"], 0.0)

    def test_omega_sign_can_be_converted_independently_of_torque(self):
        expected = self.score()["metrics"]["mmm"]
        with Dataset(self.cdf, "r+") as data:
            data["OMEGA"][:] *= -1
        self.manifest["omega_sign_to_co_current"] = -1
        self.assertEqual(self.score()["metrics"]["mmm"], expected)

    def test_rejects_calibration_shot_leakage_and_changed_basis(self):
        self.measured["shot_id"] = "cal"
        with self.assertRaisesRegex(ValueError, "cannot be scored as held out"):
            self.score()
        self.measured["shot_id"] = "test"
        self.case["transport"]["face_pinch_m_s"][1] *= 2
        with self.assertRaisesRegex(ValueError, "changes the frozen transport basis"):
            self.score()

    def test_rejects_different_torque_background_and_initial_rotation(self):
        original = copy.deepcopy(self.case)
        self.case["samples"][1]["beam_sources"]["nbi2.full"]["thermal_torque_Nm"][0] += 0.1
        with self.assertRaisesRegex(ValueError, "does not share"):
            self.score()
        self.case = original
        with Dataset(self.cdf, "r+") as data:
            data["TE"][0, 0] *= 2
        with self.assertRaisesRegex(ValueError, "common background"):
            self.score()
        self.manifest = write_mmm_cdf(self.cdf, self.case)
        with Dataset(self.cdf, "r+") as data:
            data["OMEGA"][0, 0] = 100
        with self.assertRaisesRegex(ValueError, "initial rotation differs"):
            self.score()

    def test_rejects_boundary_mismatch_and_unconstrained_fit(self):
        self.manifest["edge_omega_rad_s"][0] += 1
        with self.assertRaisesRegex(ValueError, "LCFS rotation history"):
            self.score()
        self.case["transport"]["face_pinch_m_s"] = [0.0] * 4
        with self.assertRaisesRegex(ValueError, "do not separately constrain"):
            fit_native(self.case, observations(self.case, "calibration", "cal"), max_step_s=STEP)

    def test_steady_cancellation_scores_without_initial_exclusion(self):
        self.case["samples"] = [self.case["samples"][2]]
        self.measured = observations(self.case, "torque_cancellation", "mixed")
        self.measured["spinup_traces"] = []
        self.manifest = write_mmm_cdf(self.cdf, self.case)
        report = self.score()
        self.assertEqual(report["metrics"]["native"]["omega_rad_s"]["count"], 3)
        self.assertIsNone(report["common_input_audit"]["max_initial_omega_difference_rad_s"])
        self.assertTrue(math.isclose(report["metrics"]["native"]["omega_rad_s"]["rmse"], 0.0, abs_tol=1e-6))
