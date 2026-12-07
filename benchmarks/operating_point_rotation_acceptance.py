"""Verify native rotation using the PONTE operating point and an optional Tk display."""

import json
import os
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch

import numpy as np
from jsonschema import Draft202012Validator

import hi_fns_app
from benchmarks.preset_scan import desktop_model
from hi_fns_app import HIJassApp, Result
from operating_point_model import operating_point_model
from operating_point_rotation import NativeRotationSettings, project_velocity, solve_operating_point_rotation

ROOT = Path(__file__).resolve().parents[1]


def ponte_model(powers=(1.5, 1.0)):
    base = desktop_model(ROOT / "hi_fns_app.py", "PONTE")
    for beam, power, co_current in zip(base.beams, powers, (True, False)):
        beam.power_MW, beam.co_current = power, co_current
    base.plasma.p_ecrh_MW = 0.4
    base.plasma.p_icrh_MW = 0.3
    return base


class OperatingPointRotationAcceptance(unittest.TestCase):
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
                document = app._config_document()
                validator = Draft202012Validator(json.loads(
                    (ROOT / "docs/examples/machine-config-v1.schema.json").read_text()))
                validator.validate(document)
                entries, controls, *_ = app._decode_config(document)
                self.assertEqual(controls["rotation_model"], "Native 1D")
                self.assertEqual(float(entries["rotation.diffusivity_m2_s"]), 1.6)
                legacy = json.loads((ROOT / "docs/examples/new-machine-draft.json").read_text())
                self.assertEqual(float(app._decode_config(legacy)[0]["rotation.diffusivity_m2_s"]), 1.0)
                app.tv_op.set("Rotation")
                app._on_result_tab_shown("Rotation")
                app._run()
                self._wait_for_run(app)
                self.assertEqual(app.equilibrium_var.get(), "Analytical Miller")
                validator.validate(app._config_document())
                self.assertIsNotNone(app.last_result.rotation_profile, app.last_result.rotation_error)
                self.assertEqual(len(app.rotation_fig.axes), 3)
                app.rotation_plot_selector.set("R–Z map")
                app._render_rotation(app.last_result)
                app.rotation_canvas.draw()
                self.assertEqual(len(app.rotation_fig.axes), 2)
                self.assertIn("Toroidal velocity", app.rotation_fig.axes[1].get_ylabel())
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
