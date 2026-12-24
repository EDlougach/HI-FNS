"""Numerical and physical checks for the Stage 3D JET diagnostic."""

import json
import unittest

import numpy as np

from benchmarks.jet_stage3d import (
    ANCHORS, INPUT, MU, Q, SCORE, TEST, TRAIN, Discharge, density_from_current,
    fit, neutral_survival, particle_diagnostics, transfer,
)


class ParticleTransportTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.shots = [Discharge(s, d, 480) for s, d in json.loads(INPUT.read_text()).items()]

    def test_stage3c_and_published_trace(self):
        for shot in self.shots:
            expected = {"94980": (1.224306, 4.44, 11.26037, 18.58306),
                        "96713": (1.325801, 4.72, 17.11289, 16.58966)}[shot.shot]
            self.assertAlmostEqual(shot.estimate()["convection_Nm"][18], expected[0], places=6)
            self.assertEqual(shot.target[18], expected[1])
            np.testing.assert_allclose(shot.required * MU * shot.omega, shot.target)
            for name, error in zip(("fixed_chi", "fixed_tau"), expected[2:]):
                row = shot.momentum({})[name]
                self.assertAlmostEqual(row["RMSE_krad_s"], error, places=4)
                self.assertLess(row["max_residual_Nm"], 1e-9)

    def test_mass_and_exponential_integral(self):
        for shot in self.shots:
            base = shot.current(rec=0.)[0]
            for length in (.014, .05, .1):
                for rec in (.5, .9):
                    j, rates = shot.current(length=length, rec=rec)
                    self.assertAlmostEqual(j[-1] / shot.fresh, 1 / (1 - rec))
                    np.testing.assert_allclose(j[-1], sum(rates[k] for k in
                        ("beam_s", "recycled_s", "gas_s", "pellet_s")), rtol=1.e-12)
                    # Integral of rho exp[-(1-rho)/length] for the a=1 m replay.
                    def integral(r):
                        return (r - length) * np.exp((r - 1) / length) + length * np.exp(-1 / length)
                    np.testing.assert_allclose((j - base) / rates["recycled_s"],
                                               integral(shot.f) / integral(1.), atol=2e-5)

    def test_inverse_controls_and_held_out_radii(self):
        self.assertFalse((TRAIN & TEST).any())
        self.assertTrue(np.array_equal(TRAIN | TEST, SCORE))
        self.assertFalse((TRAIN & ANCHORS).any())
        for shot in self.shots:
            row = shot.estimate(**fit([shot], ANCHORS))
            np.testing.assert_allclose(row["convection_Nm"][ANCHORS], shot.target[ANCHORS], atol=1e-7)
            blind = shot.estimate(**fit([shot], TRAIN, beam=True))
            self.assertLess(blind["holdout_Nm"], shot.estimate()["holdout_Nm"])
            self.assertGreater(row["RMSE_Nm"], 0.5)

    def test_forward_diffusion_and_radial_drift(self):
        f = np.linspace(0., 1., 501)
        # Uniform volume source in V=1, A_eff=2*rho and a=1. J=4*rho^2.
        n = density_from_current(f, 4 * f**2, 1., 2., .5)
        np.testing.assert_allclose(n, 2 + 2 * (1 - f**2), atol=2e-13, rtol=0)
        for drift in (-.2, .2):
            n = density_from_current(f, np.zeros_like(f), 1., 2., .5, drift)
            np.testing.assert_allclose(n, 2 * np.exp((f - 1) * drift / .5))

    def test_effective_diffusivity_and_cross_shot_transfer(self):
        for shot, source in zip(self.shots, self.shots[::-1]):
            diag = particle_diagnostics(shot)
            np.testing.assert_allclose(sum(diag["source90_1e21_s"].values()) +
                                       diag["deficit90_1e21_s"], shot.required[18] / Q)
            self.assertGreater(diag["fraction_return_inside90"], 0.)
            self.assertLess(diag["fraction_return_inside90"], .001)
            tables = transfer(source, shot)
            self.assertNotEqual(tables["from_shot"], shot.shot)
            models = tables["models"]
            self.assertLess(models["D"]["RMSE_Nm"], models["D_constant"]["RMSE_Nm"])
            self.assertGreater(models["D"]["extra_source90_1e21_s"], 3.)
            self.assertEqual(len(tables["rho"]), 13)

    def test_neutral_survival_and_pellet_accounting(self):
        for shot in self.shots:
            neutral = neutral_survival(shot)
            survival = np.array([x["survival"] for x in neutral["trials"]])
            self.assertTrue((np.diff(survival) > 0).all())
            self.assertTrue(np.all((survival > 0) & (survival < 1)))
            as_run = shot.current()[1]
            removed = shot.current(pellet="removed")[1]
            replaced = shot.current(pellet="reassigned")[1]
            np.testing.assert_allclose(removed["gas_s"], as_run["gas_s"])
            np.testing.assert_allclose(replaced["fresh_s"], as_run["fresh_s"])
            self.assertEqual(removed["pellet_s"], 0.)
            self.assertEqual(replaced["pellet_s"], 0.)


if __name__ == "__main__":
    unittest.main()
