"""Checks for the matched Stage 5 JET surface replay."""

import unittest

import numpy as np

from benchmarks import jet_surface as jet


class JetSurfaceTest(unittest.TestCase):
    def test_mapped_source_and_surface_average(self):
        for shot in jet.km.b.SHOTS:
            with self.subTest(shot=shot):
                model = jet.kinetic(shot, np.r_[0., jet.km.field(shot)])
                surface = model["surface_average"]
                np.testing.assert_allclose(surface["rho_volume"], jet.VOL, atol=1e-12)
                np.testing.assert_allclose(model["source_radius"], jet.TOR, atol=1e-7)
                np.testing.assert_allclose(surface["pressure_field_m_s"], 0., atol=1e-7)
                self.assertAlmostEqual(surface["prescribed_m_s"][0], 0.)
                self.assertGreater(surface["prescribed_m_s"][60], 0.)
                self.assertGreater(jet.TE[shot][0], jet.TE[shot][10])

    def test_transport_controls(self):
        for shot in jet.km.b.SHOTS:
            with self.subTest(shot=shot):
                runs = jet.transport(shot)
                base = runs["reference"]
                self.assertAlmostEqual(runs["edge"]["edge"], jet.km.b.PROFILES[shot]["omega_krad_s"][-1])
                self.assertLess(runs["tau_half"]["omega"][60], base["omega"][60])
                self.assertGreater(runs["tau_double"]["omega"][60], base["omega"][60])
                self.assertLess(base["residual"], 1e-7)
                self.assertNotEqual(base["omega"][60], runs["pinch_05"]["omega"][60])
                fields = jet.fields_for(shot, runs)
                np.testing.assert_allclose(fields["measured"][1:], jet.km.field(shot))
                self.assertLess(fields["pressure"][60], 0.)
                self.assertGreater(fields["transport"][60], 0.)

    def test_surface_orbit_archive(self):
        for shot in jet.km.b.SHOTS:
            with self.subTest(shot=shot):
                rows = jet.read_orbits(jet.ARCHIVE/(shot+"-orbits.json"))
                self.assertEqual(len(rows), len(jet.orbit_plan()))
                self.assertLess(max(row["energy_error"] for row in rows), .01)
                self.assertLess(max(row["momentum_error"] for row in rows), .002)
                for r in (0., .1, .4, .6, .8):
                    samples = [row for row in rows if row["radius"] == r and row["transits"] == 6
                               and row["power"] == 9 and row["angles"] == 12 and row["field"] == "transport"]
                    self.assertEqual({row["seed"] for row in samples}, {32, 75, 211})


if __name__ == "__main__":
    unittest.main()
