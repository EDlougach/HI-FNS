"""Verify native rotation using the PONTE operating point and an optional Tk display."""

import json
import os
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
from jsonschema import Draft202012Validator

import hi_fns_app
from benchmarks.preset_scan import desktop_model
from hi_fns_app import HIJassApp, Result
from rotation_extensions import BalanceExtensions
from operating_point_model import operating_point_model
from hotjass_results import from_hotjass
from operating_point_rotation import (MomentumBalanceSettings, NativeRotationSettings, manual_rotation_profile, project_velocity,
                                      solve_combined_rotation, solve_operating_point_rotation, solve_parra_rotation,
                                      solve_transient_combined_rotation, theta_averaged_velocity, toroidal_mach)

ROOT = Path(__file__).resolve().parents[1]


def ponte_model(powers=(1.5, 1.0)):
    base = desktop_model(ROOT / "hi_fns_app.py", "PONTE")
    for beam, power, co_current in zip(base.beams, powers, (True, False)):
        beam.power_MW, beam.co_current = power, co_current
    base.plasma.p_ecrh_MW = 0.4
    base.plasma.p_icrh_MW = 0.3
    return base


class OperatingPointRotationAcceptance(unittest.TestCase):
    def test_balance_transport_and_export_on_all_equilibria(self):
        for provider in ("reduced_0.5D", "analytical_miller", "calculated_2d"):
            with self.subTest(provider=provider):
                model = operating_point_model(ponte_model((1.5, 0.)), provider)
                op = model.operating_point()
                settings = MomentumBalanceSettings(1.3, None, -400.)
                solution = solve_operating_point_rotation(model, op, settings)
                info = solution["momentum_balance"]
                self.assertAlmostEqual(info["effective_time_s"], 1.3 * op.tau_Ei_s)
                self.assertGreater(info["diffusivity_m2_s"], 0)
                explicit = MomentumBalanceSettings(None, info["diffusivity_m2_s"], -400.)
                check = solve_operating_point_rotation(model, op, explicit)
                np.testing.assert_allclose(solution["samples"][0]["omega_rad_s"], check["samples"][0]["omega_rad_s"])
                for result, params in ((solution, settings), (check, explicit)):
                    data = from_hotjass(model, op, rotation_settings=params, rotation_profile=result)
                    q = data.quantities
                    self.assertEqual(data.models["rotation"], params.mode)
                    self.assertAlmostEqual(q["rotation.momentum_diffusivity"].values, info["diffusivity_m2_s"])
                    np.testing.assert_allclose(q["rotation.profile.outward_momentum_flux"].values,
                                               q["rotation.profile.cumulative_torque_net"].values, atol=1e-9)
                    self.assertEqual(q["rotation.profile.angular_velocity"].values[-1], -400.)
                    if provider == "reduced_0.5D":
                        self.assertIn("rotation_volume_fraction", data.grids)
                        self.assertNotIn("rotation_psi_n", data.grids)

    @unittest.skipUnless(os.environ.get("DISPLAY"), "Tk test requires a display or xvfb-run")
    def test_balance_desktop_modes(self):
        with tempfile.TemporaryDirectory() as folder, patch.object(hi_fns_app, "SETTINGS_PATH",
                                                                  Path(folder) / "settings.json"):
            app = HIJassApp()
            try:
                app.update()
                with patch.object(app, "_run"):
                    app._apply_preset("JET")
                app.tv_op.set("Rotation")
                app._on_result_tab_shown("Rotation")
                app._set_entry("models.tau_phi_over_tauEi", 1.2)
                app._set_entry("rotation.edge_omega_rad_s", 2000.)
                app._set_entry("rotation.edge_er_V_m", -900.)
                validator = Draft202012Validator(json.loads(
                    (ROOT / "docs/examples/machine-config-v1.schema.json").read_text()))
                scan = hi_fns_app.HotJassModel.density_scan
                for label, mode in (("1D Momentum balance (τφ)", "balance_1d_tau"),
                                    ("1D Momentum balance (χφ)", "balance_1d_chi")):
                    app.rotation_model_var.set(label)
                    document = app._config_document()
                    validator.validate(document)
                    self.assertEqual(app._decode_config(document)[1]["rotation_model"], label)
                    with patch.object(hi_fns_app.HotJassModel, "density_scan",
                                      lambda m, n_e=None: scan(m, [m.plasma.central_density] if n_e is None else n_e)):
                        app._run()
                        self._wait_for_run(app)
                    self.assertEqual(app.equilibrium_var.get(), hi_fns_app.DEFAULT_EQUILIBRIUM)
                    self.assertIsNotNone(app.last_result.rotation_profile, app.last_result.rotation_error)
                    data = app._scientific_result(app.last_result)
                    self.assertEqual(data.models["rotation"], mode)
                    self.assertIn("χφ =", app.rotation_readout.cget("text"))
                    self.assertEqual(len(app.rotation_fig.axes), 4)
                    self.assertEqual(data.quantities["rotation.edge_angular_velocity"].values, 2000.)
                    self.assertNotIn("R–Z map", app.rotation_plot_selector.cget("values"))
                    if mode == "balance_1d_tau":
                        self.assertAlmostEqual(data.quantities["rotation.confinement_time"].values,
                                               1.2 * app.last_result.op.tau_Ei_s)
                        app._set_entry("rotation.diffusivity_m2_s", 2.5)
                    else:
                        self.assertEqual(data.quantities["rotation.momentum_diffusivity"].values, 2.5)
            finally:
                self._close_app(app)

    def test_extended_transport_closure_and_export(self):
        ext = BalanceExtensions(chi_edge_over_core=2., pinch_multiplier=.125, particle_convection=True,
                                recycling=.5, pellet_fraction=.25, layer_fraction=.5,
                                slip_length_m=.01, cx_edge_rate_s=4.)
        for provider in ("reduced_0.5D", "analytical_miller", "calculated_2d"):
            with self.subTest(provider=provider):
                model = operating_point_model(ponte_model((1.5, 0.)), provider)
                op = model.operating_point()
                settings = MomentumBalanceSettings(extensions=ext)
                result = solve_operating_point_rotation(model, op, settings)
                info = result["momentum_balance"]
                self.assertAlmostEqual(info["effective_time_s"], op.tau_Ei_s)
                explicit = MomentumBalanceSettings(None, info["diffusivity_m2_s"], extensions=ext)
                check = solve_operating_point_rotation(model, op, explicit)
                row = result["samples"][0]
                np.testing.assert_allclose(row["omega_rad_s"], check["samples"][0]["omega_rad_s"])
                q = from_hotjass(model, op, rotation_settings=settings, rotation_profile=result).quantities
                profile = lambda name: np.array(q["rotation.profile." + name].values)
                self.assertGreater(q["rotation.edge_angular_velocity"].values, 0.)
                self.assertAlmostEqual(profile("face_diffusivity")[-1] / profile("face_diffusivity")[0], 2.)
                self.assertLess(min(profile("face_pinch")), 0.)
                self.assertEqual(profile("pinch_flux")[-1], 0.)
                np.testing.assert_allclose(profile("outward_momentum_flux"), profile("diffusive_flux")
                                           + profile("convective_flux") + profile("pinch_flux"), atol=1e-9)
                np.testing.assert_allclose(profile("cumulative_torque_net"), profile("outward_momentum_flux")
                                           + profile("enclosed_cx_braking") + profile("enclosed_exit_torque"), atol=1e-8)
                self.assertLess(max(abs(profile("shell_residual"))), 1e-8)
                rates = info["particle_rates"]
                self.assertAlmostEqual(rates["net_particle_time_s"], 2 * op.tau_E_s)
                self.assertAlmostEqual(rates["recycled_s"] / rates["gross_s"], .5)
                self.assertAlmostEqual(profile("outward_particle_rate")[-1] / rates["gross_s"], .5)

    @unittest.skipUnless(os.environ.get("DISPLAY"), "Tk test requires a display or xvfb-run")
    def test_transport_controls_and_record(self):
        with tempfile.TemporaryDirectory() as folder, patch.object(hi_fns_app, "SETTINGS_PATH",
                                                                  Path(folder) / "settings.json"):
            app = HIJassApp()
            try:
                app.update()
                with patch.object(app, "_run"):
                    app._apply_preset("JET")
                app.tv_op.set("Rotation")
                app._on_result_tab_shown("Rotation")
                app.rotation_model_var.set("1D Momentum balance (χφ)")
                app.particle_convection_var.set(True)
                for key, value in {"slip_length_m": .01, "chi_edge_over_core": 2, "pinch_multiplier": .125,
                                   "pinch_peak_rho": .65, "recycling": .5, "layer_fraction": .5, "cx_braking_Nm": 2}.items():
                    app._set_entry("momentum." + key, value)
                app._set_entry("diagnostics.confinement_multiplier", 1.5)
                document = app._config_document()
                Draft202012Validator(json.loads(
                    (ROOT / "docs/examples/machine-config-v1.schema.json").read_text())).validate(document)
                app._new_machine()
                self.assertFalse(app.particle_convection_var.get())
                app._apply_config_inputs(*app._decode_config(document))
                self.assertEqual(app._config_document(), document)
                app._set_entry("momentum.cx_edge_rate_s", 1)
                self.assertFalse(app._run())
                self.assertIn("one thermal CX", app.status.cget("text"))
                app._set_entry("momentum.cx_edge_rate_s", 0)
                scan = hi_fns_app.HotJassModel.density_scan
                with patch.object(hi_fns_app.HotJassModel, "density_scan",
                                  lambda m, n_e=None: scan(m, [m.plasma.central_density] if n_e is None else n_e)):
                    self.assertTrue(app._run(), app.status.cget("text"))
                    self._wait_for_run(app)
                result = app.last_result
                self.assertIsNotNone(result.rotation_profile, result.rotation_error)
                self.assertIn("Transport", app.rotation_plot_selector.cget("values"))
                app.rotation_plot_selector.set("Transport")
                app._render_rotation(result)
                self.assertEqual(len(app.rotation_fig.axes), 4)
                data = app._scientific_result(result)
                self.assertAlmostEqual(data.quantities["rotation.particles.net_particle_time"].values,
                                       1.5 * result.op.tau_E_s)
                self.assertAlmostEqual(data.quantities["rotation.profile.enclosed_cx_braking"].values[-1], 2.)
                record = str(Path(folder) / "record.json")
                with patch.object(hi_fns_app.filedialog, "asksaveasfilename", return_value=record):
                    app._export_json()
                with patch.object(app, "_run"), patch.object(hi_fns_app.filedialog, "askopenfilename", return_value=record):
                    app._apply_preset("PONTE")
                    app._import_json()
                self.assertTrue(app.particle_convection_var.get())
                self.assertEqual(float(app.entries["momentum.recycling"].get()), .5)
                self.assertEqual(float(app.entries["momentum.pinch_peak_rho"].get()), .65)
                self.assertEqual(float(app.entries["momentum.slip_length_m"].get()), .01)
            finally:
                self._close_app(app)

    def test_manual_ti_shape_on_nonuniform_thermal_mass_grid(self):
        plasma = ponte_model().plasma
        point = SimpleNamespace(feasible=True, rho_profile=[0, .2, .65, 1],
                                n_fuel_profile_m3=[9e19, 7e19, 2e19, 1e19],
                                Ti_profile_keV=[9, 6, 3, 1], Te_profile_keV=[5, 4, 2, .5],
                                Te_keV=3., Ti_keV=4.)
        # Independent trapezoid weights for 2 rho d rho on this grid.
        weights = np.array([0, .2 * .65, .65 * .8, .35]) * point.n_fuel_profile_m3
        for mean in (-12000., 0., 12000.):
            point.v_phi_m_s = mean
            profile = manual_rotation_profile(plasma, point)
            self.assertAlmostEqual(np.average(profile.velocity_m_s, weights=weights), mean)
            self.assertAlmostEqual(profile.mean_ti_keV, np.average(point.Ti_profile_keV, weights=weights))
            np.testing.assert_allclose(profile.velocity_m_s / point.Ti_profile_keV,
                                       mean / profile.mean_ti_keV)
            np.testing.assert_array_equal(np.sign(profile.mach), np.full(4, np.sign(mean)))
        point.Ti_profile_keV = [0.] * 4
        with self.assertRaisesRegex(ValueError, "positive mass-weighted"):
            manual_rotation_profile(plasma, point)
        point.n_fuel_profile_m3 = [0.] * 4
        with self.assertRaisesRegex(ValueError, "positive thermal fuel mass"):
            manual_rotation_profile(plasma, point)

    def test_manual_profiles_in_scientific_results(self):
        for provider in ("reduced_0.5D", "analytical_miller", "calculated_2d"):
            with self.subTest(provider=provider):
                base = ponte_model()
                base.plasma.rotation_model = "manual"
                base.plasma.manual_v_phi_m_s = -13000.
                base.plasma.profile_averaging = True
                model = operating_point_model(base, provider)
                op = model.operating_point()
                result = from_hotjass(model, op)
                q = result.quantities
                v = np.asarray(q["rotation.profile.toroidal_velocity"].values)
                w = np.asarray(result.grids["plasma_rho"].measures[0].weights) * op.n_fuel_profile_m3
                self.assertAlmostEqual(np.average(v, weights=w), -13000.)
                self.assertEqual(q["rotation.velocity"].values, -13000.)
                self.assertEqual(q["rotation.velocity_axis"].values, v[0])
                self.assertLess(v[0], -13000.)
                np.testing.assert_allclose(v / v[0], np.asarray(op.Ti_profile_keV) / op.Ti_profile_keV[0])
                self.assertEqual(q["rotation.profile.toroidal_mach_number"].grid_ids, ("plasma_rho",))
        base.plasma.profile_averaging = False
        result = from_hotjass(base, base.operating_point())
        q = result.quantities
        self.assertEqual(q["rotation.profile.toroidal_velocity"].values, (-13000., -13000.))
        np.testing.assert_allclose(q["rotation.profile.toroidal_mach_number"].values,
                                   q["rotation.toroidal_mach_number"].values)

    def test_geometric_theta_average_of_circular_surfaces(self):
        from beamplasma import MillerBoundary, MillerEquilibrium

        equilibrium = MillerEquilibrium(MillerBoundary(1.0, 0.4, 1.0, 0.0), 1e6, 1.0)
        velocity = theta_averaged_velocity(equilibrium, [0.0, 0.25, 1.0], [20.0, -15.0, 5.0])
        np.testing.assert_allclose(velocity, [20.0, -15.0, 5.0], atol=1e-10)

    def test_signed_beam_torque_and_projection_on_resolved_equilibria(self):
        for provider in ("analytical_miller", "calculated_2d"):
            with self.subTest(provider=provider):
                model = operating_point_model(ponte_model(), provider)
                point = model.operating_point()
                solution = solve_operating_point_rotation(model, point, NativeRotationSettings())
                row = solution["samples"][0]
                torque = {beam["direction"]: np.array(row["beam_sources"][beam["id"]]["thermal_torque_Nm"])
                          for beam in solution["beam_components"]}
                self.assertGreater(torque["co"].sum(), 0)
                self.assertLess(torque["counter"].sum(), 0)
                np.testing.assert_allclose(row["shell_thermal_torque_Nm"], torque["co"] + torque["counter"])
                self.assertLess(np.max(np.abs(solution["steady_shell_budget_residual_Nm"])), 1e-9)
                self.assertTrue(np.all(np.isfinite(row["omega_rad_s"])))
                radius, height, flux = Result(ok=True, model=model).poloidal_flux_grid
                velocity = project_velocity(model.equilibrium, solution, radius[None, :], height[:, None])
                np.testing.assert_array_equal(velocity.mask, flux.mask)
                self.assertGreater(float(np.ma.max(np.ma.abs(velocity))), 0)

    def test_zero_beam_power_respects_edge_boundary(self):
        model = operating_point_model(ponte_model((0, 0)), "analytical_miller")
        point = model.operating_point()
        settings = NativeRotationSettings(edge_omega_rad_s=-123.0)
        row = solve_operating_point_rotation(model, point, settings)["samples"][0]
        self.assertEqual(row["total_thermal_torque_Nm"], 0)
        np.testing.assert_allclose(row["omega_rad_s"], settings.edge_omega_rad_s, atol=1e-9)

    def test_parra_intrinsic_on_both_equilibria(self):
        for provider in ("analytical_miller", "calculated_2d"):
            with self.subTest(equilibrium=provider):
                base = ponte_model((0, 0))
                model = operating_point_model(base, provider)
                point = model.operating_point()
                solution = solve_parra_rotation(model, point)
                row = solution["samples"][0]
                psi = [*solution["psi_n_centres"], 1.0]
                omega = [*row["omega_rad_s"], row["edge_omega_rad_s"]]
                velocity = theta_averaged_velocity(model.equilibrium, psi, omega)
                ti = np.asarray(row["ion_temperature_keV"])
                np.testing.assert_allclose(velocity, -18_000 * (ti - ti[-1]) /
                                           (base.plasma.plasma_current / 1e6))
                self.assertLess(velocity[0], 0)
                self.assertEqual(velocity[-1], 0)
        model.beams[0].power_MW = 1
        with self.assertRaisesRegex(ValueError, "both NBI powers"):
            solve_parra_rotation(model, point)

    def test_combined_rotation_preserves_beam_torque_and_counts_edge_once(self):
        for powers, edge in (((1.5, 1.0), -200.0), ((0, 0), 0.0)):
            with self.subTest(powers=powers):
                model = operating_point_model(ponte_model(powers), "analytical_miller")
                point = model.operating_point()
                settings = NativeRotationSettings(edge_omega_rad_s=edge)
                native = solve_operating_point_rotation(model, point, settings)["samples"][0]
                result = solve_combined_rotation(model, point, settings)
                row = result["samples"][0]
                np.testing.assert_allclose(row["shell_thermal_torque_Nm"], native["shell_thermal_torque_Nm"])
                np.testing.assert_allclose(row["beam_response_omega_rad_s"], [*native["omega_rad_s"], edge])
                np.testing.assert_allclose([*row["omega_rad_s"], row["edge_omega_rad_s"]],
                                           np.add(row["beam_response_omega_rad_s"], row["intrinsic_omega_rad_s"]))
                self.assertEqual(row["edge_omega_rad_s"], edge)
                self.assertLess(row["intrinsic_omega_rad_s"][0], 0)
                if not any(powers):
                    intrinsic = solve_parra_rotation(model, point)
                    np.testing.assert_allclose(row["omega_rad_s"], intrinsic["samples"][0]["omega_rad_s"][1:])

    def test_transient_combined_uses_the_same_initial_total_and_boundary(self):
        from benchmarks.rotation_r1_acceptance import cylinder
        import copy

        case, _ = cylinder([0, 1], torque_density=0.0, diffusivity=0.0, edge_omega=23.0)
        case["initial_omega_rad_s"] = [9.0]
        case["samples"].append(copy.deepcopy(case["samples"][0]))
        case["samples"][1]["time_s"] = 2.0
        result = solve_transient_combined_rotation(case, [[-3.0], [-5.0]])
        self.assertAlmostEqual(result["samples"][0]["omega_rad_s"][0], 9.0)
        self.assertAlmostEqual(result["samples"][1]["omega_rad_s"][0], 7.0)
        self.assertEqual(result["samples"][1]["edge_omega_rad_s"], 23.0)
        self.assertEqual(case["initial_omega_rad_s"], [9.0])
        self.assertEqual(len(result["beam_response_intervals"]), 1)

    def test_toroidal_mach_uses_thermal_sound_speed_and_keeps_direction(self):
        from hotjass.physics import beam_mass_kg
        from scipy.constants import elementary_charge

        plasma = ponte_model((0, 0)).plasma
        plasma.hydrogen_fraction, plasma.deuterium_fraction, plasma.tritium_fraction = 0, 1, 0
        point = SimpleNamespace(Te_keV=3, Ti_keV=1, rho_profile=[0, 1],
                                Te_profile_keV=[3, 0], Ti_profile_keV=[1, 0])
        speed = np.sqrt(4000 * elementary_charge / beam_mass_kg("D"))
        self.assertAlmostEqual(float(toroidal_mach(plasma, point, -speed / 2)), -0.5)
        mach = toroidal_mach(plasma, point, [speed / 2, 0, speed], [0, 0.5, 1])
        np.testing.assert_allclose(mach, [0.5, 0, np.nan])

    def test_electric_field_with_beams_off_co_and_counter(self):
        for provider in ("analytical_miller", "calculated_2d"):
            for direction in (0, 1, -1):
                with self.subTest(provider=provider, direction=direction):
                    base = ponte_model((1.5 * abs(direction), 0))
                    base.beams[0].co_current = direction >= 0
                    model = operating_point_model(base, provider)
                    point = model.operating_point()
                    solution = solve_operating_point_rotation(model, point, NativeRotationSettings())
                    field = solution["radial_electric_field"]
                    row = solution["samples"][0]
                    self.assertEqual(np.sign(row["total_thermal_torque_Nm"]), direction)
                    self.assertEqual(np.sign(np.mean(row["omega_rad_s"])), direction)
                    self.assertLess(np.median(field["pressure_V_m"]), 0)
                    np.testing.assert_allclose(field["poloidal_flow_V_m"], 0)
                    coefficient = np.asarray(field["toroidal_coefficient_V_s_m"])
                    np.testing.assert_allclose(field["toroidal_flow_V_m"],
                                               coefficient * np.r_[row["omega_rad_s"], 0])
                    if direction:
                        self.assertGreater(field["beam_torque_power_W"], 0)
                    else:
                        np.testing.assert_allclose(field["total_V_m"], field["pressure_V_m"])
                        self.assertEqual(field["beam_torque_power_W"], 0)
                        edge_er = field["total_V_m"][-1] + 500
                        settings = NativeRotationSettings(edge_er_V_m=edge_er, poloidal_velocity_m_s=200)
                        result = solve_combined_rotation(model, point, settings)
                        combined = result["radial_electric_field"]
                        combined_row = result["samples"][0]
                        edge_omega = combined_row["edge_omega_rad_s"]
                        self.assertNotEqual(edge_omega, 0)
                        self.assertGreater(np.max(np.abs(combined["poloidal_flow_V_m"])), 0)
                        self.assertAlmostEqual(combined["total_V_m"][-1], edge_er)
                        np.testing.assert_allclose(
                            combined["total_V_m"],
                            np.asarray(combined["pressure_V_m"]) + combined["poloidal_flow_V_m"]
                            + combined["toroidal_flow_V_m"],
                        )
                        np.testing.assert_allclose(combined["toroidal_flow_V_m"],
                                                   coefficient * np.r_[combined_row["omega_rad_s"], edge_omega])

    @unittest.skipUnless(os.environ.get("DISPLAY"), "Tk test requires a display or xvfb-run")
    def test_desktop_run_and_native_config_round_trip(self):
        with tempfile.TemporaryDirectory() as folder, patch.object(hi_fns_app, "SETTINGS_PATH",
                                                                  Path(folder) / "settings.json"):
            app = HIJassApp()
            try:
                app.update()
                with patch.object(app, "_run"):
                    app._apply_preset("PONTE")
                tabs = list(app.tv_op._tab_dict)
                self.assertEqual(tabs[tabs.index("Current") + 1], "Rotation")
                app.rotation_model_var.set("Native 1D")
                app._set_entry("beam0.power_MW", 1.5)
                app._set_entry("beam1.power_MW", 1.0)
                app.beam_dir_var_0.set("co")
                app.beam_dir_var_1.set("counter")
                app._set_entry("rotation.diffusivity_m2_s", 1.6)
                app._set_entry("rotation.edge_er_V_m", -1000)
                app._set_entry("rotation.poloidal_velocity_m_s", 20)
                document = app._config_document()
                validator = Draft202012Validator(json.loads(
                    (ROOT / "docs/examples/machine-config-v1.schema.json").read_text()))
                validator.validate(document)
                entries, controls, *_ = app._decode_config(document)
                self.assertEqual(controls["rotation_model"], "Native 1D")
                self.assertEqual(float(entries["rotation.diffusivity_m2_s"]), 1.6)
                self.assertEqual(float(entries["rotation.edge_er_V_m"]), -1000)
                self.assertEqual(float(entries["rotation.poloidal_velocity_m_s"]), 20)
                document["inputs"]["rotation"].pop("edge_er_V_m")
                document["inputs"]["rotation"].pop("poloidal_velocity_m_s")
                validator.validate(document)
                self.assertEqual(app._decode_config(document)[0]["rotation.edge_er_V_m"], "")
                legacy = json.loads((ROOT / "docs/examples/new-machine-draft.json").read_text())
                self.assertEqual(float(app._decode_config(legacy)[0]["rotation.diffusivity_m2_s"]), 1.0)
                app.tv_op.set("Rotation")
                app._on_result_tab_shown("Rotation")
                app._run()
                self._wait_for_run(app)
                self.assertEqual(app.equilibrium_var.get(), "Analytical Miller")
                validator.validate(app._config_document())
                self.assertIsNotNone(app.last_result.rotation_profile, app.last_result.rotation_error)
                self.assertEqual(len(app.rotation_fig.axes), 4)
                radial = app.rotation_fig.axes[1].lines[0]
                scientific = app._scientific_result(app.last_result)
                self.assertEqual(scientific.models["rotation"], "native_1d")
                quantity = scientific.quantities["rotation.profile.theta_averaged_toroidal_velocity"]
                np.testing.assert_allclose(radial.get_ydata(), quantity.values)
                self.assertGreater(np.max(np.abs(quantity.values)), 0)
                self.assertIn("diffusivity = 1.6", app.assump_box.get("1.0", "end"))
                references = app._active_reference_keys(app.last_result.model, native_rotation=True)
                self.assertIn("rotation_native", references["Native 1D toroidal rotation"])
                self.assertIn("Edge rotation inferred", app.assump_box.get("1.0", "end"))
                app.rotation_plot_selector.set("Radial electric field")
                app._render_rotation(app.last_result)
                field_ax, = app.rotation_fig.axes
                self.assertEqual([line.get_label() for line in field_ax.lines[:4]],
                                 ["Ion pressure gradient", "Toroidal flow", "Poloidal flow", "Total"])
                field_quantity = scientific.quantities["rotation.profile.electric_field_total"]
                np.testing.assert_allclose(field_ax.lines[3].get_ydata() * 1000, field_quantity.values)
                self.assertAlmostEqual(field_quantity.values[-1], -1000)
                app.rotation_plot_selector.set("Mach number")
                app._render_rotation(app.last_result)
                mach = scientific.quantities["rotation.profile.toroidal_mach_number"]
                np.testing.assert_allclose(app.rotation_fig.axes[0].lines[0].get_ydata(),
                                           np.asarray(mach.values, dtype=float))
                self.assertEqual(scientific.quantities["rotation.peak_absolute_toroidal_mach_number"].values,
                                 np.nanmax(np.abs(np.asarray(mach.values, dtype=float))))
                self.assertIn("Peak |Mφ|", app.rotation_readout.cget("text"))
                app.rotation_plot_selector.set("R–Z map")
                app._render_rotation(app.last_result)
                app.rotation_canvas.draw()
                self.assertEqual(len(app.rotation_fig.axes), 4)
                velocity_ax, torque_ax = app.rotation_fig.axes[:2]
                self.assertEqual(velocity_ax.get_title(), "Toroidal velocity")
                self.assertEqual(torque_ax.get_title(), "Enclosed net beam torque")
                torque = torque_ax.collections[0].get_array()
                velocity = velocity_ax.collections[0].get_array()
                np.testing.assert_array_equal(np.ma.getmaskarray(torque), np.ma.getmaskarray(velocity))
                solution = app.last_result.rotation_profile
                r, z, _ = app.last_result.poloidal_flux_grid
                psi = app.last_result.model.equilibrium.rho(r[None, :], z[:, None])**2
                enclosed = np.r_[0, np.cumsum(solution["samples"][0]["shell_thermal_torque_Nm"])]
                np.testing.assert_allclose(torque.compressed(),
                                           np.interp(psi[np.isfinite(psi)], solution["psi_n_edges"], enclosed))
                self.assertEqual(len([line for line in torque_ax.lines if line.get_gid() == "psi-contour"]), 4)
                equilibrium = app.last_result.model.equilibrium
                lines = app.rotation_fig.axes[0].lines
                contours = [line for line in lines if line.get_gid() == "psi-contour"]
                self.assertEqual(len(contours), 4)
                for level, line in zip((0.2, 0.4, 0.6, 0.8), contours):
                    self.assertEqual((line.get_color(), line.get_linestyle()), ("black", "--"))
                    np.testing.assert_allclose(line.get_xydata(), np.asarray(equilibrium.surface(np.sqrt(level))).T)
                axis = next(line for line in lines if line.get_gid() == "magnetic-axis")
                np.testing.assert_allclose(axis.get_xydata()[0], equilibrium.axis)
            finally:
                self._close_app(app)

    @unittest.skipUnless(os.environ.get("DISPLAY"), "Tk test requires a display or xvfb-run")
    def test_manual_desktop_profile_and_signed_mean_round_trip(self):
        with tempfile.TemporaryDirectory() as folder, patch.object(hi_fns_app, "SETTINGS_PATH",
                                                                  Path(folder) / "settings.json"):
            app = HIJassApp()
            try:
                app.update()
                with patch.object(app, "_run"):
                    app._apply_preset("JET")
                app.rotation_model_var.set("Manual v_phi")
                app._set_entry("models.manual_v_phi_m_s", -18000)
                entries, controls, *_ = app._decode_config(app._config_document())
                self.assertEqual(controls["rotation_model"], "Manual v_phi")
                self.assertEqual(float(entries["models.manual_v_phi_m_s"]), -18000.)
                app.tv_op.set("Rotation")
                app._on_result_tab_shown("Rotation")
                app._run()
                self._wait_for_run(app)
                q = app._scientific_result(app.last_result).quantities
                self.assertIn("Thermal mass mean", app.rotation_readout.cget("text"))
                ax, = app.rotation_fig.axes
                np.testing.assert_allclose(ax.lines[0].get_ydata() * 1000,
                                           q["rotation.profile.toroidal_velocity"].values)
                np.testing.assert_allclose(ax.lines[1].get_ydata(), -18.)
                app.rotation_plot_selector.set("Mach number")
                app._render_rotation(app.last_result)
                plotted = app.rotation_fig.axes[0].lines[0].get_ydata()
                np.testing.assert_allclose(plotted, np.asarray(q["rotation.profile.toroidal_mach_number"].values,
                                                              dtype=float), equal_nan=True)
            finally:
                self._close_app(app)

    @staticmethod
    def _close_app(app):
        # Prevent scheduled CustomTkinter callbacks from running in the next test.
        for callback in app.tk.call("after", "info"):
            app.tk.call("after", "cancel", callback)
        app.destroy()

    def _wait_for_run(self, app):
        end = time.monotonic() + 40
        while app._running and time.monotonic() < end:
            app.update()
            time.sleep(0.02)
        self.assertFalse(app._running, "The operating point did not finish")
        self.assertEqual(app.status.cget("text"), "Done", app.assump_box.get("1.0", "end"))


if __name__ == "__main__":
    unittest.main()
