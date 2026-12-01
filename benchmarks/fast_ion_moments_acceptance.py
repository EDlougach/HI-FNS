"""Headless reduced fast-ion moment tests on solved and manufactured snapshots."""

from dataclasses import replace
import unittest

import numpy as np

from benchmarks.nbi_out_acceptance import configure_custom
from benchmarks.preset_scan import MACHINES, ROOT, desktop_model
from fast_ion_moments import FastIonMomentSettings, calculate_fast_ion_moments
from hotjass import physics
from hotjass_results import from_hotjass
from scientific_results import Coordinate, Grid, IntegrationMeasure


KEV = 1e3 * physics.E_CHARGE


def preset(name):
    return desktop_model(ROOT / "hi_fns_app.py", name)


def values(moments, key):
    return np.asarray(moments.quantities[key].values, dtype=float)


def profile(moments, name, scope="total"):
    return values(moments, f"reconstructed.{scope}.profile.{name}")


def scalar(moments, name):
    return moments.quantities[f"reconstructed.total.{name}"].values


class FastIonMomentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        model = preset("TCV")
        configure_custom(model)
        cls.mixed = (model, model.operating_point())
        cls.mixed_result = from_hotjass(*cls.mixed)

    def verify_identity(self, moments):
        for scope in ("component", "total"):
            w = profile(moments, "energy_density", scope)
            par, perp = (profile(moments, f"pressure_{axis}", scope) for axis in ("parallel", "perpendicular"))
            np.testing.assert_allclose(w, perp + par / 2, rtol=2e-15, atol=1e-20)
        energy = scalar(moments, "stored_energy")
        ppar = scalar(moments, "pressure_parallel_integral")
        pperp = scalar(moments, "pressure_perpendicular_integral")
        np.testing.assert_allclose(energy, pperp + ppar / 2, rtol=2e-15)
        np.testing.assert_allclose(scalar(moments, "pressure_kinetic_integral"), 2/3 * energy, rtol=2e-15)

    def test_six_native_presets_and_ITER_temperature_effect(self):
        max_local, max_integrated = 0.0, 0.0
        for name, _ in MACHINES:
            with self.subTest(preset=name):
                model = preset(name)
                point = model.operating_point()
                science = from_hotjass(model, point)
                out = calculate_fast_ion_moments(science)
                self.assertIs(out.snapshot, science)
                self.assertIs(out.grids["deposition_rho"], science.grids["deposition_rho"])
                np.testing.assert_allclose(profile(out, "density"), point.nb_profile_m3, rtol=3e-15)
                np.testing.assert_allclose(scalar(out, "density"), point.nb0_m3, rtol=3e-15)
                self.assertEqual(out.quantities["native.beta_total"].values, point.beta_t)
                self.assertEqual(out.quantities["native.pressure_total"].values, point.pressure_pa)
                w = scalar(out, "stored_energy")
                native = science.quantities["energy.fast_stored"].values
                self.assertEqual(out.quantities["native.stored_energy"].values, native)
                self.assertEqual(out.quantities["difference.stored_energy.absolute"].values, abs(w - native))
                self.assertAlmostEqual(out.quantities["difference.stored_energy.relative"].values, (w - native)/native)
                self.verify_identity(out)
                max_local = max(max_local, np.max(np.abs(profile(out, "energy_pressure_residual"))))
                max_integrated = max(max_integrated, abs(scalar(out, "integrated_energy_pressure_residual")))
                np.testing.assert_allclose(scalar(out, "beta_kinetic"), physics.compute_beta_t(
                    scalar(out, "pressure_kinetic"), model.plasma.toroidal_field))
                print(f"{name}: W native {native/1e3:.6f} kJ, common moments {w/1e3:.6f} kJ, "
                      f"delta {100*(w-native)/native:.6f}%", flush=True)
                if name == "ITER":
                    self.assertTrue(all(b.beam_energy_keV == 1000 for _, b in model.beam_components()))
                    self.assertAlmostEqual(w/1e3, 8387.96, delta=0.1)
                    self.assertAlmostEqual((w - native)/1e3, 787.45, delta=0.1)
                    self.assertAlmostEqual(scalar(out, "population") * point.avg_fast_energy_keV * KEV,
                                           native, delta=2e-8)

        print(f"Six-preset max identity residuals: {max_local:.9g} J/m³ local, "
              f"{max_integrated:.9g} J integrated.", flush=True)

    def test_mixed_TCV_population_weighting_and_native_delayed_lifetime(self):
        model, point = self.mixed
        out = calculate_fast_ion_moments(self.mixed_result)
        self.assertIn("Native uniform-time", out.numerical.method)
        # Native survival quadrature takes precedence over the optional no-loss quadrature setting.
        other = calculate_fast_ion_moments(self.mixed_result, FastIonMomentSettings(energy_points=5))
        self.assertEqual(scalar(out, "stored_energy"), scalar(other, "stored_energy"))
        self.assertGreater(point.P_delayed_loss_w, 0)
        np.testing.assert_allclose(profile(out, "density"), point.nb_profile_m3, rtol=3e-15)
        expected = []
        component_means = []
        for j, (_, beam) in enumerate(model.beam_components()):
            tau = [physics.thermalization_time(n, t, beam.beam_energy_keV, beam.species)
                   if n > 0 and t > 1e-4 else 0 for n, t in zip(point.ne_profile_m3, point.Te_profile_keV)]
            probability = np.array(point.beam_survival_P[j])
            t = np.linspace(0, 1, probability.shape[-1])
            expected.append(tau * np.trapezoid(probability, t, axis=-1))
            s, u = probability, np.asarray(point.beam_survival_u[j])
            e_ratio = (np.trapezoid(s * u**2, t, axis=-1) / np.trapezoid(s, t, axis=-1)
                       / np.trapezoid(u**2, t, axis=-1))
            nb = profile(out, "density", "component")[j]
            rho = point.rho_profile
            avg = physics.profile_volume_average(nb * e_ratio, rho) / physics.profile_volume_average(nb, rho)
            component_means.append(physics.average_fast_energy_keV(point.Te_keV, beam.beam_energy_keV, beam.species)
                                   * avg)
        np.testing.assert_allclose(profile(out, "effective_lifetime", "component"), expected, rtol=3e-15)
        counts = values(out, "reconstructed.component.population")
        energy = values(out, "reconstructed.component.stored_energy")
        self.assertAlmostEqual(sum(energy), scalar(out, "stored_energy"))
        self.assertAlmostEqual(sum(counts)/scalar(out, "population"), 1.0, places=14)
        self.assertAlmostEqual(sum(energy)/(KEV*sum(counts)), scalar(out, "mean_energy"))
        line_counts = values(out, "reconstructed.beamline.population")
        line_energy = values(out, "reconstructed.beamline.stored_energy")
        for i, line in enumerate(out.snapshot.beamlines):
            group = [j for j, beam in enumerate(out.snapshot.beam_components) if beam.beamline_id == line.id]
            self.assertAlmostEqual(line_counts[i] / sum(counts[group]), 1.0, places=14)
            self.assertAlmostEqual(line_energy[i], sum(energy[group]))
        reweight = np.dot(counts, component_means) * KEV - out.quantities["native.stored_energy"].values
        self.assertAlmostEqual(reweight, 922.06, delta=0.1)
        self.assertAlmostEqual(sum(energy), 7215.59, delta=0.1)
        self.verify_identity(out)

    def test_signed_multi_energy_HDT_with_physics_CX_and_delayed_survival(self):
        model = preset("TCV")
        configure_custom(model)
        model.beams[1].species, model.beams[1].energy_fractions = "H", (0.6, 0.4, 0.0)
        model.plasma.cx_model = "manual_n0"
        model.plasma.cx_n0_over_ne = 1e-7
        point = model.operating_point()
        science = from_hotjass(model, point)
        self.assertTrue(point.feasible)
        self.assertGreater(point.P_delayed_loss_w, 0)
        self.assertNotEqual(point.f_cx_loss, point.cx_f_particle)
        self.assertEqual([b.species for b in science.beam_components], ["D", "D", "H", "H"])
        self.assertGreater(min(science.quantities["species.thermal_fraction"].values), 0)
        out = calculate_fast_ion_moments(science, FastIonMomentSettings("birth_pitch_scattering"))
        self.verify_identity(out)
        np.testing.assert_allclose(profile(out, "density"), point.nb_profile_m3, rtol=3e-15)
        ratio = np.divide(profile(out, "density", "component"), profile(out, "effective_lifetime", "component"),
                          out=np.zeros_like(point.beam_birth_profiles_m3s),
                          where=profile(out, "effective_lifetime", "component") > 0)
        active = profile(out, "effective_lifetime", "component") > 0
        np.testing.assert_allclose(ratio[active], np.asarray(point.beam_birth_profiles_m3s)[active], rtol=2e-15)

    def test_angular_models_use_the_same_residence_weights(self):
        profiles = {}
        for angular in ("isotropic", "parallel_only", "birth_pitch_scattering"):
            profiles[angular] = calculate_fast_ion_moments(self.mixed_result, FastIonMomentSettings(angular))
            self.verify_identity(profiles[angular])
        iso, parallel, scatter = profiles.values()
        for other in (parallel, scatter):
            np.testing.assert_array_equal(profile(iso, "energy_density"), profile(other, "energy_density"))
            np.testing.assert_array_equal(profile(iso, "density"), profile(other, "density"))
        np.testing.assert_allclose(profile(iso, "pressure_parallel"), profile(iso, "pressure_perpendicular"))
        np.testing.assert_array_equal(profile(parallel, "pressure_perpendicular"), 0)
        np.testing.assert_array_equal(profile(parallel, "pressure_parallel"), 2 * profile(iso, "energy_density"))
        self.assertGreater(np.max(np.abs(profile(scatter, "pressure_parallel") - profile(iso, "pressure_parallel"))), 1)
        # Independently calculate one composition-dependent pitch moment with the
        # exact surviving energy weights from the native speed/time samples.
        model, point = self.mixed
        j = 0
        k = int(np.argmax(point.beam_birth_profiles_m3s[j]))
        energy = model.beam_components()[j][1].beam_energy_keV
        speed, prob = np.asarray(point.beam_survival_u[j][k]), np.asarray(point.beam_survival_P[j][k])
        z = model.plasma.effective_charge
        ne1, nc1 = physics.compute_charge_neutrality(1.0, z)
        comp = self.mixed_result.quantities["species.thermal_fraction"].values
        zh = (np.dot(comp, (1, 0.5, 1/3)) * point.n_fuel_profile_m3[k] / point.ne_profile_m3[k]
              + nc1/ne1 * physics.Z_IMPURITY**2/12)
        ab = physics.beam_mass_number("D")
        c = (14.8*ab*point.Te_profile_keV[k]*zh**(2/3)/energy)**1.5
        memory = (speed**3*(1+c)/(speed**3+c))**(z/(ab*zh))
        m2 = 1/3 + (point.beam_pitch_profiles[j][k]**2 - 1/3)*memory
        q = prob*speed**2
        expected = np.trapezoid(q*m2) / np.trapezoid(q)
        self.assertAlmostEqual(profile(scatter, "pressure_parallel", "component")[j,k] /
                               (2*profile(scatter, "energy_density", "component")[j,k]), expected, places=14)

    def test_flat_zero_and_infeasible_snapshots(self):
        model = preset("TCV")
        configure_custom(model)
        model.plasma.profile_averaging = False
        for delayed in (1, 0):
            model.plasma.delayed_loss_factor = delayed
            point = model.operating_point()
            out = calculate_fast_ion_moments(from_hotjass(model, point))
            self.assertTrue(point.feasible)
            self.assertIn("Flat solved", out.assumptions["background"])
            self.assertIsNone(out.quantities["native.density_profile"].values)
            np.testing.assert_allclose(scalar(out, "density"), point.nb0_m3, rtol=3e-15)
            self.verify_identity(out)
        for beam in model.beams:
            beam.power_MW = 0.0
        point = model.operating_point()
        self.assertTrue(point.feasible)
        out = calculate_fast_ion_moments(from_hotjass(model, point))
        self.assertEqual(scalar(out, "stored_energy"), 0.0)
        self.assertEqual(out.quantities["reconstructed.total.mean_energy"].availability, "not_applicable")
        self.assertEqual(out.quantities["difference.stored_energy.relative"].availability, "not_applicable")
        model = preset("PONTE")
        point = model.operating_point(n_e=1e19)
        self.assertFalse(point.feasible)
        out = calculate_fast_ion_moments(from_hotjass(model, point))
        q = out.quantities["reconstructed.total.stored_energy"]
        self.assertIsNone(q.values)
        self.assertEqual(q.availability, "infeasible")
        self.assertEqual(q.reason, point.infeasible_reason)

    def test_missing_pitch_and_survival_are_reported_separately(self):
        for field in ("component.birth_pitch", "component.delayed_survival"):
            quantities = dict(self.mixed_result.quantities)
            del quantities[field]
            out = calculate_fast_ion_moments(replace(self.mixed_result, quantities=quantities),
                                             FastIonMomentSettings("birth_pitch_scattering"))
            self.assertIsNone(scalar(out, "pressure_parallel"))
            if field == "component.birth_pitch":
                self.assertGreater(scalar(out, "stored_energy"), 0)
                self.assertIn("birth pitch", out.quantities["reconstructed.total.pressure_parallel"].reason)
            else:
                self.assertIsNone(scalar(out, "stored_energy"))
                self.assertIn("survival", out.quantities["reconstructed.total.stored_energy"].reason)
        with self.assertRaises(ValueError):
            FastIonMomentSettings("unknown")
        with self.assertRaises(ValueError):
            FastIonMomentSettings(energy_points=0)

    def test_radial_and_energy_convergence_without_renormalization(self):
        model = preset("ITER")
        op = model.operating_point()
        science = from_hotjass(model, op)
        tau = physics.thermalization_time(1e20, 2.0, 1000, "D")
        volume = model.plasma_volume()

        def evaluate(nodes, energy_points):
            rho = np.linspace(0, 1, nodes)
            trapezoid = np.ones(nodes)/(nodes - 1)
            trapezoid[[0,-1]] *= 0.5
            grids = dict(science.grids)
            for name in ("plasma_rho", "deposition_rho"):
                coordinate = Coordinate(name, "1", (name,), tuple(rho))
                measure = IntegrationMeasure("plasma_volume", "m^3", (name,), weights=tuple(2*rho*volume*trapezoid))
                grids[name] = Grid(name, (name,), (nodes,), (coordinate,), "samples", (measure,))
            quantities = dict(science.quantities)
            for name, v in (("plasma.electron_density_profile", (1e20,)*nodes),
                            ("plasma.electron_temperature_profile", (2.0,)*nodes),
                            ("plasma.thermal_fuel_density_profile", (1e20,)*nodes),
                            ("component.birth_rate_density", (tuple(1 - rho**2), tuple(1 - rho**2)))):
                quantities[name] = replace(quantities[name], values=v, sample_status=None, availability="available")
            result = replace(science, grids=grids, quantities=quantities)
            out = calculate_fast_ion_moments(result, FastIonMomentSettings(energy_points=energy_points))
            np.testing.assert_array_equal(profile(out, "effective_lifetime", "component"), tau)
            return scalar(out, "population"), scalar(out, "mean_energy")

        radial = [abs(evaluate(n, 64)[0]/(tau*volume) - 1) for n in (17, 33, 65)]
        self.assertAlmostEqual(radial[0]/radial[1], 4)
        self.assertAlmostEqual(radial[1]/radial[2], 4)
        truth = evaluate(65, 512)[1]
        energy = [abs(evaluate(65, n)[1] - truth) for n in (8, 24, 64)]
        self.assertGreater(energy[0], energy[1])
        self.assertGreater(energy[1], energy[2])
        self.assertLess(energy[2], 1e-3)
        print(f"Radial population relative error: {radial}; energy quadrature errors [keV]: {energy}", flush=True)
