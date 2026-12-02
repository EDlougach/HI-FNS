"""Headless assertions for the scientific results interface and v0.9.0 adapter."""

from dataclasses import fields, replace
import subprocess
import sys
import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.preset_scan import MACHINES, ROOT, desktop_model
from hotjass_results import COMPONENT_FIELDS, CURRENT_FIELDS, DEPOSITION_FIELDS, OP_SCALARS, PROFILE_FIELDS, from_hotjass
from scientific_results import RESULTS_SCHEMA_VERSION


def preset(name):
    return desktop_model(ROOT / "hi_fns_app.py", name)


def same_values(actual, expected):
    np.testing.assert_array_equal(np.asarray(actual, dtype=float), np.asarray(expected, dtype=float))


class ScientificResultsTests(unittest.TestCase):
    def adapt(self, model, point, **options):
        with patch.object(model, "operating_point", side_effect=AssertionError("unexpected solve")), \
             patch.object(model, "density_scan", side_effect=AssertionError("unexpected scan")), \
             patch.object(model, "current_drive", side_effect=AssertionError("unexpected current calculation")):
            return from_hotjass(model, point, **options)

    def test_records_import_with_only_stdlib(self):
        subprocess.run(
            [sys.executable, "-B", "-S", "-c",
             "from scientific_results import Coordinate, Grid, Quantity; "
             "g = Grid('rz', ('R', 'Z'), (2, 1), "
             "(Coordinate('R', 'm', ('R',), (1., 2.)), Coordinate('Z', 'm', ('Z',), (0.,))), 'cells'); "
             "assert g.shape == (2, 1)"],
            cwd=ROOT, check=True,
        )

    def assert_native_fields(self, result, point, current):
        quantities = result.quantities
        fields_seen = {"rho_profile", "deposition_rho", "beam_survival_u", "beam_survival_P",
                       "feasible", "infeasible_reason"}
        for field, id_, _ in OP_SCALARS:
            fields_seen.add(field)
            self.assertEqual(quantities[id_].source, f"OperatingPoint.{field}")
            expected = getattr(point, field)
            if np.isfinite(expected):
                self.assertEqual(quantities[id_].values, expected)
        for group, prefix in ((COMPONENT_FIELDS, "component."), (PROFILE_FIELDS, ""),
                              (DEPOSITION_FIELDS, "component.")):
            for field, name, *_ in group:
                fields_seen.add(field)
                expected = getattr(point, field)
                if expected and field != "beam_pitch_profiles":
                    same_values(quantities[prefix + name].values, expected)
        self.assertEqual(fields_seen, {field.name for field in fields(point)})

        if current is None:
            return
        self.assertEqual({field[0] for field in CURRENT_FIELDS} | {"rho"}, {field.name for field in fields(current)})
        for field, id_, *_ in CURRENT_FIELDS:
            raw = getattr(current, field)
            expected = raw
            if field == "eta_cd_per_beam" and quantities[id_].sample_status is not None:
                expected = [value if status == "available" else None
                            for value, status in zip(raw, quantities[id_].sample_status)]
            same_values(quantities[id_].values, expected)

    def test_six_presets_and_native_integrals(self):
        peak_birth_residual = peak_current_residual = 0.0
        for name, _ in MACHINES:
            with self.subTest(preset=name):
                model = preset(name)
                point = model.operating_point()
                self.assertTrue(point.feasible)
                current = model.current_drive(point)
                result = self.adapt(model, point, current=current, run_id=name)
                self.assertEqual(result.schema_version, RESULTS_SCHEMA_VERSION)
                self.assertEqual(result.backend_version, "0.9.0")
                self.assertEqual(result.numerical.convergence, "not_reported")
                self.assert_native_fields(result, point, current)
                q = result.quantities
                self.assertAlmostEqual(q["balance.stationary_thermal_power_residual"].values, 0.0, delta=1e-5)
                self.assertAlmostEqual(q["balance.injected_power_residual"].values, 0.0, delta=1e-7)
                self.assertAlmostEqual(q["balance.confined_birth_power_residual"].values, 0.0, delta=1e-7)
                self.assertAlmostEqual(sum(q["beamline.nbi_electron_heat"].values), point.P_e_w, delta=1e-7)
                self.assertAlmostEqual(sum(q["beamline.nbi_ion_heat"].values), point.P_i_w, delta=1e-7)
                birth_error = max(abs(value) for value in q["component.birth_profile_residual"].values)
                current_error = abs(q["balance.current_residual"].values)
                peak_birth_residual = max(peak_birth_residual, birth_error)
                peak_current_residual = max(peak_current_residual, current_error)
                self.assertLess(birth_error, 1e-7)
                self.assertLess(current_error, 1e-8)
                weight = result.grids["plasma_rho"].measures[0].weights
                np.testing.assert_allclose(np.dot(q["fusion.thermal_power_density"].values, weight),
                                           point.pf_thermal_w + point.pf_dd_thermal_w, rtol=1e-14, atol=1e-9)
                np.testing.assert_allclose(np.dot(q["fusion.beam_target_power_density"].values, weight),
                                           point.pf_beam_w + point.pf_dd_beam_w, rtol=1e-14, atol=1e-9)
                self.assertAlmostEqual(sum(q["species.nbi_injected"].values), point.P_NB_total_w, delta=1e-7)
                self.assertIsNot(result.grids["plasma_rho"], result.grids["deposition_rho"])
                self.assertIsNot(result.grids["plasma_rho"], result.grids["current_rho"])
                for grid in ("plasma_rho", "deposition_rho", "current_rho"):
                    self.assertAlmostEqual(sum(result.grids[grid].measures[0].weights), model.plasma_volume())
        print(f"Six presets: max birth profile residual {peak_birth_residual:.3g} W, "
              f"max current closure {peak_current_residual:.3g} A", flush=True)

    def test_signed_multi_energy_and_delayed_survival(self):
        model = preset("TCV")
        p = model.plasma
        p.bt_sign, p.ip_sign, p.q0 = -1, -1, 0.83
        p.hydrogen_fraction, p.deuterium_fraction, p.tritium_fraction = 0.125, 0.625, 0.25
        p.delayed_loss_factor, p.cm_energy_correction = 1.0, True
        p.rotation_model, p.manual_v_phi_m_s = "manual", -2000
        model.beams[0].energy_fractions = (0, 0.6, 0.4)
        model.beams[0].beam_width_m, model.beams[0].beam_height_m = 0.02, 0.03
        model.beams[0].vertical_angle_deg = 6.0
        model.beams[1].species, model.beams[1].power_MW = "H", 0.0
        for profiled in (True, False):
            with self.subTest(profile_averaging=profiled):
                p.profile_averaging = profiled
                point = model.operating_point()
                self.assertTrue(point.feasible)
                self.assertGreater(point.P_delayed_loss_w, 0)
                current = model.current_drive(point)
                result = self.adapt(model, point, current=current)
                q = result.quantities
                self.assert_native_fields(result, point, current)
                self.assertEqual([part.energy_harmonic for part in result.beam_components], [2, 3, 1])
                self.assertEqual([part.source_index for part in result.beam_components], [0, 1, 2])
                self.assertEqual([part.beamline_id for part in result.beam_components],
                                 ["beamline.1", "beamline.1", "beamline.2"])
                self.assertEqual(q["plasma.toroidal_field"].values, -p.toroidal_field)
                self.assertEqual(q["plasma.plasma_current"].values, -p.plasma_current)
                self.assertEqual(q["component.nbi_efficiency"].sample_status[-1], "not_applicable")
                self.assertEqual(q["beamline.capture_fraction"].sample_status[1], "not_applicable")
                self.assertEqual(q["beamline.nbi_current"].values[1], 0.0)
                self.assertEqual(q["rotation.velocity"].values, -2000.0)
                self.assertEqual(q["power.delayed_orbit_loss"].values, point.P_delayed_loss_w)
                self.assertAlmostEqual(sum(q["component.nbi_electron_heat"].values), point.P_e_w, delta=1e-7)
                self.assertAlmostEqual(sum(q["component.nbi_ion_heat"].values), point.P_i_w, delta=1e-7)
                self.assertAlmostEqual(sum(q["beamline.delayed_orbit_loss"].values), point.P_delayed_loss_w, delta=1e-7)
                same_values(q["component.delayed_particle_loss_rate"].values,
                            np.asarray(q["component.confined_birth_rate"].values) * point.f_delayed_loss_N)
                speed = result.grids["delayed_speed"]
                self.assertEqual(speed.shape, (3, 121, 64))
                same_values(speed.coordinates[0].values, point.beam_survival_u)
                same_values(q["component.delayed_survival"].values, point.beam_survival_P)
                self.assertEqual(q["component.birth_pitch"].sample_status[2][0], "no_birth_support")
                self.assertIsNone(q["component.birth_pitch"].values[2][0])
                if profiled:
                    self.assertNotEqual(q["current.bootstrap_profile_integral"].values, current.I_bs_A)
                else:
                    self.assertNotIn("plasma_rho", result.grids)
                    self.assertEqual(q["plasma.ion_temperature_profile"].availability, "not_computed")
                    self.assertEqual(q["current.bootstrap"].values, 0.0)
                self.assertIsNone(q["power.nbi_ion_heat_density"].values)
        self.assertEqual(result.effective_inputs["plasma"]["q0"], 0.83)
        model.plasma.q0 = 1.0
        self.assertEqual(result.effective_inputs["plasma"]["q0"], 0.83)
        with self.assertRaisesRegex(ValueError, "does not align"):
            self.adapt(model, point, current=current)

    def test_current_profile_integrals_and_signed_residuals(self):
        for name in ("T-15MD", "PONTE", "TCV"):
            with self.subTest(preset=name):
                model = preset(name)
                if name == "TCV":
                    model.plasma.q0 = 20
                point = model.operating_point()
                current = model.current_drive(point)
                result = self.adapt(model, point, current=current)
                q = result.quantities
                weights = np.asarray(result.grids["current_rho"].measures[1].weights)
                expected = np.asarray(current.j_fast_per_beam)
                total = expected.sum(axis=0)
                np.testing.assert_allclose(q["current.unshielded_density"].values, total, atol=1e-10)
                np.testing.assert_allclose(q["current.unshielded_current"].values, total @ weights)
                for i, line in enumerate(model.beams):
                    indices = [j for j, (beamline, _) in enumerate(model.beam_components()) if beamline == i]
                    profile = expected[indices].sum(axis=0)
                    np.testing.assert_allclose(q["beamline.unshielded_current_density"].values[i], profile)
                    np.testing.assert_allclose(q["beamline.unshielded_current"].values[i], profile @ weights)
                np.testing.assert_allclose(expected * np.asarray(current.shielding), current.j_nb_per_beam)
                for ref, scalar, j in (("bootstrap", current.I_bs_A, current.j_bs),
                                       ("assumed_total", current.I_p_A, q["current.assumed_total_density"].values)):
                    prefix = f"current.{ref}_profile"
                    integral = np.asarray(j) @ weights
                    self.assertAlmostEqual(q[f"{prefix}_integral"].values, integral)
                    self.assertAlmostEqual(q[f"{prefix}_residual"].values, integral - scalar)
                    self.assertAlmostEqual(q[f"{prefix}_relative_residual"].values, (integral - scalar)/abs(scalar))
                self.assertIsNone(q["current.inductive_density"].values)
                if name == "T-15MD":
                    self.assertAlmostEqual(q["current.bootstrap_profile_residual"].values, -20132.59156, places=3)
                elif name == "PONTE":
                    self.assertLess(q["current.inductive_remainder"].values, 0)
                    self.assertGreater(q["current.non_inductive_fraction"].values, 1)
                else:
                    self.assertEqual(q["plasma.assumed_q0_input"].values, 20)
                    self.assertEqual(q["current.assumed_profile_exponent"].values, 0)
                    self.assertAlmostEqual(q["current.effective_axis_q"].values, 2.6914, places=4)

    def test_flat_bootstrap_relative_residual_has_no_denominator(self):
        model = preset("TCV")
        model.plasma.profile_averaging = False
        op = model.operating_point()
        result = self.adapt(model, op, current=model.current_drive(op))
        q = result.quantities
        self.assertEqual(q["current.bootstrap_profile_residual"].values, 0)
        self.assertEqual(q["current.bootstrap_profile_relative_residual"].availability, "not_applicable")
        self.assertIsNone(q["current.bootstrap_profile_relative_residual"].values)

    def test_scan_and_infeasible_partial_outputs(self):
        model = preset("PONTE")
        grid = (model.plasma.n_e_min, model.plasma.central_density)
        scan = model.density_scan(grid)
        self.assertEqual(tuple(scan["valid_mask"]), (False, True))
        op = model.operating_point(n_e=grid[0])
        self.assertFalse(op.feasible)
        result = self.adapt(model, op, scan=scan)
        self.assertFalse(result.feasible)
        self.assertEqual(result.infeasible_reason, op.infeasible_reason)
        self.assertEqual(result.effective_inputs["operating_density_m3"], grid[0])
        q = result.quantities
        self.assertEqual(q["power.nbi_captured"].values, op.P_capt_w)
        self.assertEqual(q["fusion.total_power"].availability, "infeasible")
        self.assertIsNone(q["power.delayed_orbit_loss"].values)
        self.assertEqual(q["current.bootstrap"].availability, "infeasible")
        self.assertEqual(result.scan.feasible, (False, True))
        self.assertEqual(result.scan.grid.coordinates[0].values, grid)
        self.assertEqual(result.scan.quantities["scan.Te"].sample_status, ("infeasible", "available"))
        self.assertIsNone(result.scan.quantities["scan.Te"].values[0])
        self.assertEqual(result.scan.quantities["scan.tau_S"].provenance, "approximate")
        self.assertEqual(result.scan.quantities["scan.P_useful"].unit, "MW")
        self.assertEqual(result.scan.quantities["scan.Te"].values[1], scan["Te"][1])

    def test_feasible_out_of_domain_and_unavailable_fusion(self):
        model = preset("TCV")
        point = model.operating_point()
        outside = replace(point, Ti0_keV=500, Ti_profile_keV=[500.0] * len(point.rho_profile))
        result = self.adapt(model, outside)
        self.assertTrue(result.feasible)
        self.assertEqual(result.applicability, "outside_range")
        self.assertEqual(result.quantities["fusion.total_power"].values, point.pf_total_w)
        self.assertEqual(result.quantities["current.nbi"].availability, "not_computed")
        unavailable = replace(outside, pf_total_w=float("nan"))
        invalid = self.adapt(model, unavailable).quantities["fusion.total_power"]
        self.assertEqual(invalid.availability, "non_finite")
        self.assertEqual(invalid.applicability, "outside_range")
        self.assertIsNone(invalid.values)

    def test_zero_injection_keeps_genuine_zero_and_undefined_ratios(self):
        model = preset("TCV")
        for beam in model.beams:
            beam.power_MW = 0.0
        op = model.operating_point()
        self.assertTrue(op.feasible)
        result = self.adapt(model, op, current=model.current_drive(op))
        q = result.quantities
        self.assertEqual(q["power.confined_birth"].values, 0.0)
        self.assertEqual(q["current.nbi"].values, 0.0)
        self.assertEqual(q["current.nbi_efficiency"].availability, "not_applicable")
        self.assertIsNone(q["fusion.nbi_gain"].values)

    def test_malformed_delayed_coordinate_pair(self):
        model = preset("TCV")
        point = model.operating_point()
        malformed = replace(point, beam_survival_u=[[[0, 1]]])
        with self.assertRaisesRegex(ValueError, "must be paired"):
            self.adapt(model, malformed)


if __name__ == "__main__":
    unittest.main(verbosity=2)
