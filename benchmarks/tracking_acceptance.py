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

    def test_gc_projection_uses_observed_transits_and_reversals(self):
        from beamplasma.tracking import _gc_projection

        angle = np.linspace(0, 2.1 * np.pi, 700)
        points = np.column_stack((1 + .2 * np.cos(angle), .4 * np.sin(angle)))
        samples = np.column_stack((points, np.zeros((len(points), 2)), np.ones(len(points))))
        kind, projection = _gc_projection(samples, points[0], (1., 0.))
        self.assertEqual(kind, "passing")
        self.assertLess(len(projection), len(samples))
        self.assertIsNone(_gc_projection(samples[:20], points[0], (1., 0.))[0])
        samples[90:180, 4] = -1
        kind, projection = _gc_projection(samples[:200], points[0], (1., 0.))
        self.assertEqual(kind, "trapped")
        self.assertEqual(len(projection), 182)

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
                np.testing.assert_allclose(result["raw_rate_s"].sum(), raw)
                np.testing.assert_allclose(result["radial_j_phi"] @ result["shell_volume"],
                                           np.sum(result["fields"]["j_phi"] * volume))
                for kind, orbits in result["orbits"].items():
                    self.assertLessEqual(len(orbits), 4)
                    for orbit in orbits:
                        self.assertEqual(result["outcomes"][orbit["marker"] - 1], kind)
                        self.assertLessEqual(len(orbit["rz_m"]), 512)
                np.testing.assert_allclose(raw * base.beams[0].beam_energy_keV * KEV_J,
                                           op.P_capt_w, rtol=1e-12)
                np.testing.assert_allclose(np.sum(result["fields"]["density"] * volume), result["phase_space"].sum())
                for row, key in zip(result["radial_moments"], ("density", "p_parallel", "p_perp")):
                    np.testing.assert_allclose(row @ result["shell_volume"], np.sum(result["fields"][key] * volume))
                np.testing.assert_allclose(np.sum(result["radial_heat"] * result["shell_volume"], axis=1),
                                           [ledger["electron_W"], ledger["ion_W"]])
                stopped = track_beam(*args, checkpoint=lambda: False, publish=lambda _: None)
                self.assertTrue(np.all(stopped["outcomes"] == "pending"))
                self.assertEqual(stopped["ledger"]["electron_W"], 0)

    def test_controlled_sampling_and_drift_energy_ledger(self):
        from dataclasses import replace
        from beamplasma.tracking import track_beam

        base = desktop_model(Path(__file__).resolve().parents[1] / "hi_fns_app.py", "PONTE")
        beam = replace(base.beams[0], beam_width_m=.08, beam_height_m=.06)
        model = EquilibriumModel(base, "analytical_miller")
        op = model.operating_point()
        background = (op.rho_profile, op.ne_profile_m3, op.Te_profile_keV,
                      op.Ti_profile_keV, op.n_fuel_profile_m3)
        common = dict(checkpoint=lambda: True, publish=lambda _: None, ray_count=3,
                      drift_horizon_fraction=1e-6)
        coarse = track_beam(base.plasma, beam, model.provider, background, [op.f_capture[0]],
                            step_m=.3, **common)
        fine = track_beam(base.plasma, beam, model.provider, background, [op.f_capture[0]],
                          step_m=.15, **common)
        self.assertEqual(fine["ray_count"], 3)
        self.assertGreater(len(fine["markers"]), len(coarse["markers"]))
        self.assertGreater(fine["radial_moments"][0].sum(), 0)
        np.testing.assert_allclose(fine["radial_j_phi"] @ fine["shell_volume"],
                                   np.sum(fine["fields"]["j_phi"] * fine["volume"]))
        self.assertTrue(np.all(np.isfinite(fine["radial_parallel_flux"])))
        ledger = fine["ledger"]
        self.assertGreater(ledger["horizon_W"], 0)
        self.assertAlmostEqual(ledger["retained_W"],
                               sum(ledger[key] for key in ("electron_W", "ion_W", "thermalization_W",
                                                           "lcfs_W", "horizon_W", "unresolved_W")), places=5)

    def test_hybrid_worker_reports_direct_fallbacks(self):
        from beamplasma.tracking import track_beam

        base = desktop_model(Path(__file__).resolve().parents[1] / "hi_fns_app.py", "PONTE")
        model = EquilibriumModel(base, "analytical_miller")
        op = model.operating_point()
        background = (op.rho_profile, op.ne_profile_m3, op.Te_profile_keV,
                      op.Ti_profile_keV, op.n_fuel_profile_m3)
        args = (base.plasma, base.beams[0], model.provider, background, [op.f_capture[0]])
        options = dict(checkpoint=lambda: True, publish=lambda _: None, ray_count=1,
                       step_m=.3, drift_horizon_s=1e-8)
        direct = track_beam(*args, **options)
        hybrid = track_beam(*args, hybrid_gc=True, **options)
        tracking = hybrid["gc_tracking"]
        self.assertEqual(direct["gc_tracking"]["method"], "direct_gc")
        self.assertEqual(tracking["method"], "hybrid_gc")
        self.assertEqual(tracking["averaged_markers"], 0)
        self.assertGreater(tracking["fallback_reasons"].get("partial-cycle", 0), 0)
        self.assertEqual(sum(tracking["fallback_reasons"].values()),
                         np.count_nonzero(np.isin(hybrid["outcomes"], ("horizon", "lcfs", "thermal"))))
        np.testing.assert_array_equal(direct["outcomes"], hybrid["outcomes"])
        np.testing.assert_allclose(direct["radial_j_phi"], hybrid["radial_j_phi"], rtol=1e-11, atol=1e-12)

    def test_fraction_scales_each_marker_at_birth(self):
        from types import SimpleNamespace
        from beamplasma.track_drifts import drift_track

        unit = np.array([0., 0., 1.])
        zeros = np.zeros(3)
        field = SimpleNamespace(dr=100., dz=100., magnetic=lambda _: unit,
                                guiding_field=lambda _: (1., unit, zeros, zeros),
                                signed_distance=lambda _: 1.)
        model = SimpleNamespace(equilibrium=SimpleNamespace(rho=lambda r, z: r / 2),
                                volume_radius=lambda rho: rho)
        background = ([0., 1.], [1e20, 3e20], [4., 4.], [2., 2.], [0., 0.])
        for r, energy in ((1.5, 100.), (1.5, 50.), (0.5, 100.)):
            with self.subTest(r=r, energy=energy):
                marker = (r, 0., 0., 0., 1.)
                spec = SimpleNamespace(Eb_keV=energy, species="D")
                density = (1 + r) * 1e20
                slowdown = (physics.thermalization_time(density, 4., energy, "D")
                            - physics.thermalization_time(density, 4., 2., "D"))
                for fraction in (0., .25, 1.):
                    progress, diagnostics = [], {}
                    samples, outcome, remaining, _ = drift_track(
                        field, model, marker, spec, background, None, horizon_fraction=fraction,
                        progress=lambda *update: progress.append(update), diagnostics=diagnostics)
                    elapsed = sum(s[7] for s in samples)
                    np.testing.assert_allclose(elapsed, fraction * slowdown, rtol=2e-6)
                    self.assertAlmostEqual(diagnostics["elapsed_s"], elapsed)
                    self.assertEqual(diagnostics["accepted_steps"], len(samples))
                    self.assertEqual(diagnostics["rhs_calls"] == 0, fraction == 0)
                    np.testing.assert_allclose(diagnostics["terminal_kinetic_keV"], remaining, rtol=2e-5)
                    if fraction == 1:
                        self.assertIn(outcome, ("thermal", "horizon"))
                        np.testing.assert_allclose(remaining, 2., rtol=2e-5)
                    else:
                        self.assertEqual(outcome, "horizon")
                    if fraction == 0:
                        self.assertFalse(samples)
                        self.assertFalse(progress)
                        self.assertEqual(remaining, energy)
                    else:
                        self.assertTrue(any(stage == "integrating" and 0 < time < limit
                                            for stage, time, limit in progress))
                        self.assertEqual(progress[-1][0], "sampling")
