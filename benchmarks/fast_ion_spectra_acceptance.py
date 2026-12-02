"""Conservation and support tests for the reduced fast-ion spectra."""

from dataclasses import replace
import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fast_ion_moments_acceptance import preset
from benchmarks.nbi_out_acceptance import configure_custom
from fast_ion_moments import FastIonMomentSettings, bin_fast_ion_spectrum, calculate_fast_ion_moments
from hotjass import physics
from hotjass_results import from_hotjass


def values(spectrum, key):
    return np.asarray(spectrum.quantities[key].values, dtype=float)


def audit(model, *, density=None, angular="birth_pitch_scattering"):
    op = model.operating_point(n_e=density) if density is not None else model.operating_point()
    science = from_hotjass(model, op)
    return calculate_fast_ion_moments(science, FastIonMomentSettings(angular), retain_residence=True)


class FastIonSpectrumTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        model = preset("TCV")
        configure_custom(model)
        cls.delayed = audit(model)
        cls.no_loss = audit(preset("T-15MD"))

    def check_conservation(self, diag, spectrum, scope="total", index=None, radial=None):
        prefix = f"reconstructed.{scope}"
        if radial is not None:
            prefix += ".profile"
        keys = (("population_bin", "population" if radial is None else "density"),
                ("stored_energy_bin", "stored_energy" if radial is None else "energy_density"),
                ("pressure_parallel_bin", "pressure_parallel_integral" if radial is None else "pressure_parallel"),
                ("pressure_perpendicular_bin", "pressure_perpendicular_integral" if radial is None else "pressure_perpendicular"),
                ("pressure_kinetic_bin", "pressure_kinetic_integral" if radial is None else "pressure_kinetic"))
        expected = []
        for binned, source in keys:
            moment = diag.quantities[f"{prefix}.{source}"].values
            if index is not None:
                moment = moment[index]
            if radial is not None:
                moment = moment[radial]
            np.testing.assert_allclose(sum(values(spectrum, binned)), moment, rtol=5e-14)
            expected.append(moment)

        edges = np.asarray(spectrum.grids["energy_edge"].coordinates[0].values)
        for tag, moment in zip(("population", "stored_energy"), expected):
            width = np.diff(edges)
            np.testing.assert_allclose(np.dot(values(spectrum, f"{tag}_per_keV"), width), moment, rtol=5e-14)
            cumulative = values(spectrum, f"cumulative_{tag}")
            self.assertTrue(np.all(np.diff(cumulative) >= 0))
            np.testing.assert_allclose(cumulative[-1], moment, rtol=5e-14)
            if moment > 0:
                self.assertEqual(values(spectrum, f"cumulative_{tag}_fraction")[-1], 1.0)
        np.testing.assert_allclose(values(spectrum, "stored_energy_bin"),
                                   values(spectrum, "pressure_perpendicular_bin")
                                   + 0.5 * values(spectrum, "pressure_parallel_bin"), rtol=5e-15)
        valid = values(spectrum, "stored_energy_bin") > 0
        np.testing.assert_allclose(2*values(spectrum, "pitch_second_moment")[valid]
                                   * values(spectrum, "stored_energy_bin")[valid],
                                   values(spectrum, "pressure_parallel_bin")[valid], rtol=5e-15)
        if not np.all(valid):
            self.assertTrue(np.all(np.isnan(values(spectrum, "pitch_second_moment")[~valid])))

    def test_native_samples_and_moments_share_one_calculation(self):
        for diag in (self.no_loss, self.delayed):
            with self.subTest(delayed=diag.snapshot.models["delayed_orbit"]):
                with patch("fast_ion_moments.physics.thermalization_time", wraps=physics.thermalization_time) as tau:
                    original = calculate_fast_ion_moments(diag.snapshot, diag.settings)
                    calls = tau.call_count
                    tau.reset_mock()
                    retained = calculate_fast_ion_moments(diag.snapshot, diag.settings, retain_residence=True)
                    self.assertEqual(tau.call_count, calls)
                    self.assertEqual(original.quantities, retained.quantities)
                    bin_fast_ion_spectrum(retained)
                    self.assertEqual(tau.call_count, calls)
                with self.assertRaisesRegex(ValueError, "retain_residence"):
                    bin_fast_ion_spectrum(original)

                s = diag.residence
                np.testing.assert_allclose(sum(s.time_weights), 1.0, rtol=2e-15)
                np.testing.assert_array_equal(s.energy_keV, s.injection_energy_keV[:, None, None] * s.speed_ratio**2)
                mask = np.isfinite(s.energy_keV)
                np.testing.assert_allclose(s.stored_energy_density[mask],
                                           (s.population_density * s.energy_keV * (1e3*physics.E_CHARGE))[mask],
                                           rtol=5e-15)
                np.testing.assert_allclose(np.sum(s.population_density, axis=-1),
                                           diag.quantities["reconstructed.component.profile.density"].values,
                                           rtol=3e-15)
                np.testing.assert_allclose(np.sum(s.stored_energy_density, axis=-1),
                                           diag.quantities["reconstructed.component.profile.energy_density"].values,
                                           rtol=3e-15)
                product = np.multiply(s.stored_energy_density, s.pitch_second_moment,
                                      out=np.zeros_like(s.stored_energy_density),
                                      where=s.stored_energy_density > 0)
                for key, contrib in (("pressure_parallel", 2*product),
                                      ("pressure_perpendicular", s.stored_energy_density - product)):
                    np.testing.assert_allclose(np.sum(contrib, axis=-1),
                                               diag.quantities[f"reconstructed.component.profile.{key}"].values,
                                               rtol=3e-15)
                grid = diag.grids["deposition_rho"]
                np.testing.assert_array_equal(s.radial_volume_weights_m3, grid.measures[0].weights)
                self.assertFalse(s.population_density.flags.writeable)
                if "delayed_speed" in diag.grids:
                    np.testing.assert_array_equal(s.speed_ratio, diag.grids["delayed_speed"].coordinates[0].values)
                    np.testing.assert_array_equal(s.survival, diag.snapshot.quantities["component.delayed_survival"].values)
                    self.assertEqual(s.normalized_time[0], 0)
                    self.assertEqual(s.normalized_time[-1], 1)
                else:
                    self.assertTrue(np.all(s.normalized_time > 0))
                    self.assertTrue(np.all(s.normalized_time < 1))

    def test_grouping_and_rebinning_conserve_both_moments(self):
        for diag in (self.no_loss, self.delayed):
            for request in ([2, 20, 200], np.linspace(0, 100, 301)):
                total = bin_fast_ion_spectrum(diag, bin_edges_keV=request)
                edges = np.asarray(total.grids["energy_edge"].coordinates[0].values)
                self.assertTrue(np.all(np.isin(diag.residence.injection_energy_keV, edges)))
                self.check_conservation(diag, total)
                for tag, entities in (("component", diag.snapshot.beam_components), ("beamline", diag.snapshot.beamlines)):
                    for index, entity in enumerate(entities):
                        self.check_conservation(diag, bin_fast_ion_spectrum(diag, scope=tag, entity=entity.id,
                                                                            bin_edges_keV=request),
                                                scope=tag, index=index)
                for key in ("population_bin", "stored_energy_bin", "pressure_parallel_bin"):
                    species = [values(bin_fast_ion_spectrum(diag, scope="species", entity=s, bin_edges_keV=request), key)
                               for s in ("H", "D", "T")]
                    np.testing.assert_allclose(sum(species), values(total, key), rtol=5e-14)
                radial = 55
                self.check_conservation(diag, bin_fast_ion_spectrum(diag, radial_index=radial,
                                                                   bin_edges_keV=request), radial=radial)

    def test_delayed_zero_endpoint_and_injection_boundaries(self):
        m = self.delayed
        s = m.residence
        j, k = np.unravel_index(np.argmax(s.population_density[..., 0] * (s.energy_keV[..., 0] == 0)),
                                s.energy_keV.shape[:2])
        self.assertGreater(s.population_density[j, k, 0], 0)
        spectrum = bin_fast_ion_spectrum(m, scope="component", entity=m.snapshot.beam_components[j].id,
                                         radial_index=int(k), bin_edges_keV=[1, 200])
        zero, final = values(spectrum, "cumulative_population")[[0, -1]]
        self.assertEqual(zero, s.population_density[j, k, 0])
        self.assertEqual(values(spectrum, "cumulative_stored_energy")[0], 0)
        edges = np.asarray(spectrum.grids["energy_edge"].coordinates[0].values)
        left_at_cutoff = np.where(edges == s.injection_energy_keV[j])[0][0]
        self.assertAlmostEqual(final / sum(s.population_density[j, k]), 1.0, places=14)
        np.testing.assert_array_equal(values(spectrum, "population_bin")[left_at_cutoff:], 0)
        np.testing.assert_array_equal(values(spectrum, "stored_energy_bin")[left_at_cutoff:], 0)
        cutoff = s.injection_energy_keV[j]
        request = [np.nextafter(cutoff, 0), cutoff, np.nextafter(cutoff, np.inf)]
        coalesced = bin_fast_ion_spectrum(m, bin_edges_keV=request)
        self.assertIn(cutoff, coalesced.grids["energy_edge"].coordinates[0].values)
        self.assertNotIn(request[0], coalesced.grids["energy_edge"].coordinates[0].values)
        self.assertNotIn(request[-1], coalesced.grids["energy_edge"].coordinates[0].values)

    def test_flat_physics_cx_and_hydrogen_spectrum(self):
        model = preset("TCV")
        configure_custom(model)
        model.plasma.profile_averaging = False
        model.plasma.cx_model = "manual_n0"
        model.plasma.cx_n0_over_ne = 1e-7
        model.beams[1].species, model.beams[1].energy_fractions = "H", (0.6, 0.4, 0.0)
        diag = audit(model)
        self.assertTrue(diag.snapshot.feasible)
        self.assertIn("Flat solved", diag.assumptions["background"])
        self.assertNotEqual(diag.snapshot.quantities["component.cx_loss_fraction"].values,
                            diag.snapshot.quantities["component.cx_particle_loss_fraction"].values)
        self.check_conservation(diag, bin_fast_ion_spectrum(diag))
        self.assertGreater(values(bin_fast_ion_spectrum(diag, scope="species", entity="H"),
                                  "cumulative_population")[-1], 0)

    def test_zero_and_missing_support(self):
        absent = next(s for s in ("H", "D", "T") if all(b.species != s for b in self.no_loss.snapshot.beam_components))
        zero = bin_fast_ion_spectrum(self.no_loss, scope="species", entity=absent)
        np.testing.assert_array_equal(values(zero, "cumulative_population"), 0)
        self.assertEqual(zero.quantities["cumulative_population_fraction"].availability, "not_applicable")
        self.assertEqual(zero.quantities["pitch_second_moment"].availability, "not_applicable")

        model = preset("TCV")
        for beam in model.beams:
            beam.power_MW = 0.0
        idle = audit(model)
        self.assertTrue(idle.snapshot.feasible)
        zero_total = bin_fast_ion_spectrum(idle)
        np.testing.assert_array_equal(values(zero_total, "population_bin"), 0)
        np.testing.assert_array_equal(values(zero_total, "stored_energy_bin"), 0)
        self.assertIsNone(zero_total.quantities["cumulative_stored_energy_fraction"].values)

        native = self.delayed.snapshot
        angular_missing = dict(native.quantities)
        del angular_missing["component.birth_pitch"]
        missing_pitch = calculate_fast_ion_moments(replace(native, quantities=angular_missing), self.delayed.settings,
                                                  retain_residence=True)
        pitch = bin_fast_ion_spectrum(missing_pitch)
        self.assertGreater(values(pitch, "cumulative_stored_energy")[-1], 0)
        self.assertTrue(np.isnan(values(pitch, "pitch_second_moment")).all())

        survival_missing = dict(native.quantities)
        q = survival_missing["component.delayed_survival"]
        p = np.array(q.values, dtype=float)
        short = int(np.argmin(self.delayed.residence.injection_energy_keV))
        p[short, :, :] = np.nan
        survival_missing[q.id] = replace(q, values=tuple(tuple(tuple(row) for row in block) for block in p))
        missing = calculate_fast_ion_moments(replace(native, quantities=survival_missing), self.delayed.settings,
                                            retain_residence=True)
        spectrum = bin_fast_ion_spectrum(missing)
        self.assertEqual(spectrum.quantities["population_bin"].availability, "partial")
        self.assertIsNone(spectrum.quantities["cumulative_population"].values)
        self.assertTrue(np.isfinite(values(spectrum, "population_bin")[-1]))
        self.assertIsNone(spectrum.quantities["cumulative_population_fraction"].values)

        m = audit(preset("PONTE"), density=1e19)
        spectrum = bin_fast_ion_spectrum(m)
        self.assertEqual(spectrum.quantities["population_bin"].availability, "infeasible")
        self.assertIn("n_thermal", spectrum.quantities["population_bin"].reason)

    def test_selection_validation(self):
        for bad in ([2, 1], [1, 1], [float("nan")], [-1], [[1]]):
            with self.assertRaisesRegex(ValueError, "Spectrum edges"):
                bin_fast_ion_spectrum(self.no_loss, bin_edges_keV=bad)
        with self.assertRaisesRegex(ValueError, "Unknown spectrum selection"):
            bin_fast_ion_spectrum(self.no_loss, scope="species", entity="X")
        with self.assertRaisesRegex(ValueError, "deposition grid"):
            bin_fast_ion_spectrum(self.no_loss, radial_index=-1)
