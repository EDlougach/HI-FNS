"""Verify the weighted orbit exchange, invariants and residence moments."""

import json
from pathlib import Path
import unittest

import numpy as np

try:
    from beamplasma.kinetic import COLUMNS, WEIGHT_BASIS
    from beamplasma.orbits import OrbitField, evaluate_handoff, integrate_orbit
except ImportError:
    OrbitField = None

from profile_case import run_profile_case

MASS = 3.3436e-27
CHARGE = 1.602176634e-19
B = 2.0


def uniform_field():
    return {"r_m": [0.65, 1.55], "z_m": [-0.55, 0.55], "axis_order": ["Z", "R"],
            "sample_location": "nodes", "field_valid": [[True, True], [True, True]],
            "B_R_T": [[0, 0], [0, 0]], "B_phi_T": [[0, 0], [0, 0]], "B_Z_T": [[B, B], [B, B]],
            "lcfs": {"r_m": [0.7, 1.5, 1.5, 0.7, 0.7], "z_m": [-0.5, -0.5, 0.5, 0.5, -0.5]}}


@unittest.skipUnless(OrbitField is not None, "requires Stage 4 BeamPlasma")
class OrbitAcceptance(unittest.TestCase):
    def test_uniform_field_invariants_and_gc_fo_agreement(self):
        field = OrbitField(uniform_field())
        v = np.array([4e5, 0, 5e5])
        x = np.array([1.1, 0, 0])
        duration = 4e-7
        _, fo, _, event, error = integrate_orbit(field, x, v, MASS, CHARGE, duration, "fo")
        self.assertEqual(event, "survived_horizon")
        self.assertLess(error, 2e-6)
        canonical = MASS * (fo[0] * fo[4] - fo[1] * fo[3]) + CHARGE * B * (fo[0]**2 + fo[1]**2) / 2
        np.testing.assert_allclose(canonical / canonical[0], 1, atol=1e-8, rtol=0)
        centre = fo[:3] + MASS / (CHARGE * B) * np.cross(fo[3:].T, [0, 0, 1]).T
        _, gc, _, event, error = integrate_orbit(field, x, v, MASS, CHARGE, duration, "gc")
        self.assertEqual(event, "survived_horizon")
        self.assertLess(error, 1e-10)
        np.testing.assert_allclose(centre[:, -1], gc[:3, -1], atol=2e-7, rtol=0)

    def test_weighted_loss_and_moment_closure(self):
        duration = 4e-7
        component = {"component_id": "component.1", "species": "D", "mass_kg": MASS, "charge_C": CHARGE,
                     "energy_J": MASS * 5e5**2 / 2, "raw_birth_rate_s": 9e10,
                     "markers": [[1.1, 0, 0, 0, 0, 5e5, 1, 3e10],
                                 [1.1, 0, 0.45, 0, 0, 5e5, 1, 6e10]]}
        feedback = {"field": uniform_field(),
                    "kinetic_handoff": {"format": "beamplasma-kinetic-births", "schema_version": 1,
                                        "columns": list(COLUMNS), "weight_basis": WEIGHT_BASIS,
                                        "components": [component]}}
        for model in ("gc", "fo"):
            result = evaluate_handoff(feedback, model=model, duration_s=duration, bins=8)
            row, = result["components"]
            self.assertEqual(row["event_rate_s"]["lcfs_crossing"], 6e10)
            self.assertEqual(row["event_rate_s"]["survived_horizon"], 3e10)
            np.testing.assert_allclose(row["lost_power_W"], 6e10 * component["energy_J"])
            expected = 3e10 * duration + 6e10 * 1e-7
            grid = result["moment_grid"]
            volume = np.asarray(grid["volume_m3"])
            np.testing.assert_allclose(np.sum(volume * grid["density_m3"]), expected)
            np.testing.assert_allclose(np.sum(volume * grid["pressure_parallel_Pa"]), expected * MASS * 5e5**2)

    def test_profile_case_capture_and_sampling_convergence(self):
        case = json.loads((Path(__file__).with_name("examples") / "ponte-background-case-v1.json").read_text())
        stats, terminal_stats = [], []
        for cap in (4, 32, 10000):
            case["kinetic_handoff"] = {"max_markers_per_component": cap}
            result = run_profile_case(case)
            self.assertEqual(result["status"], "ok", result.get("error"))
            feedback = result["feedback"]
            rows = feedback["kinetic_handoff"]["components"]
            self.assertEqual([row["component_id"] for row in rows], ["component.1", "component.2"])
            marker = np.asarray(rows[0]["markers"])
            weights = marker[:, -1]
            np.testing.assert_allclose(weights.sum(), rows[0]["raw_birth_rate_s"], rtol=1e-12)
            captured = result["scientific"]["result"]["quantities"]["power.nbi_captured"]["values"]
            np.testing.assert_allclose(sum(row["raw_birth_rate_s"] * row["energy_J"] for row in rows), captured)
            np.testing.assert_allclose(np.sum(marker[:, 3:6]**2, axis=1) * rows[0]["mass_kg"] / 2,
                                       rows[0]["energy_J"], rtol=1e-12)
            stats.append(np.average(marker[:, 0], weights=weights))
            orbit = evaluate_handoff(json.loads(json.dumps(feedback, allow_nan=False)),
                                     model="gc", duration_s=1e-8, bins=8)
            row = orbit["components"][0]
            self.assertGreater(row["residence_particles"], 0)
            terminal_stats.append(np.average([outcome[2] for outcome in row["marker_outcomes"]],
                                             weights=weights))
        self.assertLess(abs(stats[1] - stats[2]), abs(stats[0] - stats[2]))
        self.assertLess(abs(stats[1] - stats[2]), .005)
        self.assertLess(abs(terminal_stats[1] - terminal_stats[2]),
                        abs(terminal_stats[0] - terminal_stats[2]))
