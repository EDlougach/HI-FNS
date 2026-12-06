"""Portable beam profiles retain signed current and pressure through a feedback preview."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import numpy as np

from beam_feedback import (ARRAYS, CURRENT_FRAME, _remap, _smooth, load_profiles, save_profiles,
                           tracked_profiles)


class BeamFeedbackAcceptance(unittest.TestCase):
    def setUp(self):
        self.raw = dict(
            source=dict(kind="operating_point", device="Test machine", equilibrium="Analytical Miller",
                        axis_m=[1, 0], ip_A=-1e6, bt_T=2, current_frame=CURRENT_FRAME),
            rho_volume_edges=np.array([0, .5, 1]), psi_n_edges=np.array([0, .25, 1]),
            volume_m3=np.array([2, 6]), area_m2=np.array([1, 2]),
            p_parallel_Pa=np.array([10, 4]), p_perpendicular_Pa=np.array([3, 5]),
            j_fast_A_m2=np.array([-5, 2]), j_nb_A_m2=np.array([-2.5, 1]),
            shielding=np.array([.5, .5]),
        )

    def test_round_trip_and_malformed_file(self):
        with TemporaryDirectory() as work:
            path = Path(work) / "profiles.json"
            save_profiles(path, self.raw)
            loaded, settings = load_profiles(path)
            self.assertIsNone(settings)
            self.assertEqual(loaded["source"], self.raw["source"])
            for key in ARRAYS:
                np.testing.assert_array_equal(loaded[key], self.raw[key])

            record = json.loads(path.read_text())
            record["raw"]["area_m2"][0] = 0
            path.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "must be positive"):
                load_profiles(path)

    def test_remap_and_smoothing_conserve_extensive_totals(self):
        target = dict(psi_n_edges=np.array([0, .1, .7, 1]), volume_m3=np.array([1, 2, 3]),
                      area_m2=np.array([.2, .5, .7]))
        centres = (target["psi_n_edges"][:-1] + target["psi_n_edges"][1:]) / 2
        for key, measure in (("p_parallel_Pa", "volume_m3"), ("j_nb_A_m2", "area_m2")):
            remapped = _remap(self.raw, target, key, measure)
            smoothed = _smooth(remapped, centres, target[measure], .15)
            np.testing.assert_allclose(remapped @ target[measure], self.raw[key] @ self.raw[measure])
            np.testing.assert_allclose(smoothed @ target[measure], self.raw[key] @ self.raw[measure])

    def test_completed_fixed_surface_and_gc_exports_preserve_the_source(self):
        model = SimpleNamespace(
            plasma=SimpleNamespace(ip_sign=-1, plasma_current=1e6, bt_sign=1, toroidal_field=2),
            equilibrium=SimpleNamespace(axis=(1, 0)),
            trace=SimpleNamespace(edges=np.array([0, .5, 1])),
            volume_radius=lambda rho: rho,
            plasma_volume=lambda: 8,
            current_surfaces=SimpleNamespace(enclosed_poloidal_area=lambda rho: 3 * rho**2),
        )
        result = SimpleNamespace(model=model, device="Test machine", equilibrium_name="Analytical Miller")
        current = SimpleNamespace(rho=[0, 1], shielding=[.5, .5])
        for horizon, kind in ((None, "fixed_surface"), (.05, "gc")):
            with self.subTest(kind=kind), TemporaryDirectory() as work:
                radial = dict(
                    radial_edges=[0, .5, 1], drift_horizon_fraction=horizon, shell_volume=[2, 6],
                    radial_moments=np.array([[1, 2], [3, 4], [5, 6]]), radial_j_phi=np.array([-5, 2]),
                )
                path = Path(work) / "tracked-beam-profiles.json"
                save_profiles(path, tracked_profiles(result, [radial], current))
                recorded, _ = load_profiles(path)
                self.assertEqual(recorded["source"]["kind"], kind)
                self.assertEqual(recorded["source"].get("horizon_fraction"), horizon)
                np.testing.assert_array_equal(recorded["j_fast_A_m2"], [-5, 2])
                np.testing.assert_array_equal(recorded["j_nb_A_m2"], [-2.5, 1])

    def test_zero_horizon_cannot_be_used_as_a_gc_source(self):
        point = SimpleNamespace(model=object())
        current = SimpleNamespace(rho=[0, 1], shielding=[.5, .5])
        with self.assertRaisesRegex(ValueError, "nonzero horizon"):
            tracked_profiles(point, [{"radial_edges": [0, 1], "drift_horizon_fraction": 0}], current)
