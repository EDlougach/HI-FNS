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
from operating_point_model import operating_point_model
from operating_point_rotation import (NativeRotationSettings, project_velocity,
                                      solve_combined_rotation, solve_operating_point_rotation, solve_parra_rotation,
                                      theta_averaged_velocity, toroidal_mach)

ROOT = Path(__file__).resolve().parents[1]


def ponte_model(powers=(1.5, 1.0)):
    base = desktop_model(ROOT / "hi_fns_app.py", "PONTE")
    for beam, power, co_current in zip(base.beams, powers, (True, False)):
        beam.power_MW, beam.co_current = power, co_current
    base.plasma.p_ecrh_MW = 0.4
    base.plasma.p_icrh_MW = 0.3
    return base


class OperatingPointRotationAcceptance(unittest.TestCase):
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
