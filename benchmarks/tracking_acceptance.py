"""Numerical checks for deterministic beam-ion tracking."""

from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np
from beamplasma import MillerBoundary, MillerEquilibrium
from beamplasma.operating_point import EquilibriumModel
from hotjass import physics

from benchmarks.preset_scan import desktop_model


@unittest.skipUnless(find_spec("beamplasma.tracking") is not None, "requires BeamPlasma tracking")
class TrackingAcceptance(unittest.TestCase):
    def test_drag_and_cycle_allocation(self):
        from beamplasma.tracking import drag_bins, phase_measure

        _, dt, electron, ion = drag_bins(100, 2, 1e20, 4, "D").T
        expected = physics.thermalization_time(1e20, 4, 100, "D") - physics.thermalization_time(1e20, 4, 2, "D")
        self.assertAlmostEqual(dt.sum(), expected)
        self.assertAlmostEqual(electron.sum() + ion.sum(), 98)
        distance, phase = phase_measure(np.array([0., 1., 3.]), 2.5, 7.)
        np.testing.assert_allclose(distance, [2.5, 4.5])
        self.assertEqual(phase, 0.5)

    def test_mirror_reverses_pitch_and_passing_retains_sign(self):
        from beamplasma.tracking import _path

        eq = MillerEquilibrium(MillerBoundary(.65, .35, 2.2, -.4), 1.5e6, 1.5)
        passing, kind = _path(eq, .85, 0, np.array([0., 1., 0.]))
        self.assertEqual(kind, "passing")
        self.assertTrue(np.all(passing[:, 2] > 0))
        trapped, kind = _path(eq, .85, 0, np.array([np.sqrt(.99), .1, 0.]))
        self.assertEqual(kind, "trapped")
        self.assertTrue((trapped[:, 2] < 0).any() and (trapped[:, 2] > 0).any())
        self.assertTrue(np.all(trapped[:, 4] > 0))
        refined, refined_kind = _path(eq, .85, 0, np.array([np.sqrt(.99), .1, 0.]), nodes=512)
        self.assertEqual(refined_kind, kind)
        np.testing.assert_allclose(trapped[:, 4].sum(), refined[:, 4].sum(), rtol=.03)

    def test_pencil_beam_ledgers_at_solved_capture(self):
        from beamplasma.tracking import KEV_J, track_beam

        base = desktop_model(Path(__file__).resolve().parents[1] / "hi_fns_app.py", "PONTE")
        for provider in ("analytical_miller", "calculated_2d"):
            with self.subTest(provider=provider):
                model = EquilibriumModel(base, provider)
                op = model.operating_point()
                self.assertTrue(op.feasible)
                background = (op.rho_profile, op.ne_profile_m3, op.Te_profile_keV,
                              op.Ti_profile_keV, op.n_fuel_profile_m3)
                args = (base.plasma, base.beams[0], provider, background, [op.f_capture[0]])
                result = track_beam(*args, checkpoint=lambda: True, publish=lambda _: None)
                ledger, volume = result["ledger"], result["volume"]
                self.assertNotIn("pending", result["outcomes"])
                self.assertEqual(ledger["unresolved_W"], 0)
                self.assertAlmostEqual(ledger["retained_W"],
                                       sum(ledger[key] for key in ("electron_W", "ion_W", "thermalization_W")),
                                       places=5)
                raw = np.sum(result["fields"]["raw_birth"] * volume)
                np.testing.assert_allclose(raw * base.beams[0].beam_energy_keV * KEV_J,
                                           op.P_capt_w, rtol=1e-12)
                np.testing.assert_allclose(np.sum(result["fields"]["density"] * volume), result["phase_space"].sum())
                np.testing.assert_allclose(np.sum(result["radial_heat"] * result["shell_volume"], axis=1),
                                           [ledger["electron_W"], ledger["ion_W"]])
                stopped = track_beam(*args, checkpoint=lambda: False, publish=lambda _: None)
                self.assertTrue(np.all(stopped["outcomes"] == "pending"))
                self.assertEqual(stopped["ledger"]["electron_W"], 0)
