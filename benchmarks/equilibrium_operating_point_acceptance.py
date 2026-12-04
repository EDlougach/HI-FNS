"""Regression checks for the BeamPlasma operating-point route."""

import queue
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from matplotlib.figure import Figure

from benchmarks.preset_scan import desktop_model
from fast_ion_moments import calculate_fast_ion_moments
from hi_fns_app import DEFAULT_EQUILIBRIUM, FAST_ION_DEFAULTS, PARTICLE_DEFAULTS, HIJassApp, Result
from hotjass import physics
from hotjass_results import from_hotjass

from beamplasma.operating_point import EquilibriumModel


class EquilibriumOperatingPointAcceptance(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1] / "hi_fns_app.py"
        self.model = desktop_model(path, "PONTE")

    def run_point(self, selection):
        worker = SimpleNamespace(_result_queue=queue.Queue())
        HIJassApp._worker(worker, self.model, "PONTE", "Operating point", "PONTE",
                          PARTICLE_DEFAULTS, FAST_ION_DEFAULTS, selection)
        result = worker._result_queue.get_nowait()
        self.assertTrue(result.ok, result.error)
        self.assertTrue(result.op.feasible, result.op.infeasible_reason)
        return result

    def test_selected_model_changes_the_point_and_preserves_every_scan_series(self):
        baseline = self.run_point(DEFAULT_EQUILIBRIUM)
        self.assertIs(baseline.model, self.model)
        for label in ("Analytical Miller", "Calculated 2D"):
            with self.subTest(label=label):
                result = self.run_point(label)
                for key, values in baseline.scan.items():
                    np.testing.assert_array_equal(result.scan[key], values, err_msg=key)
                op = result.op
                self.assertNotAlmostEqual(result.volume_m3, baseline.volume_m3)
                self.assertNotAlmostEqual(op.P_e_w + op.P_i_w, baseline.op.P_e_w + baseline.op.P_i_w)
                self.assertAlmostEqual(op.P_NB_total_w, op.P_shine_w + op.P_orbit_loss_w
                                       + op.P_cx_loss_w + op.P_delayed_loss_w + op.P_e_w + op.P_i_w)
                for birth, (_, beam), capture, orbit, cx in zip(
                    op.beam_birth_profiles_m3s, self.model.beam_components(),
                    op.f_capture, op.f_orbit_loss, op.f_cx_loss,
                ):
                    integrated = physics.profile_volume_average(birth, np.asarray(op.deposition_rho))
                    watts = integrated * result.volume_m3 * beam.beam_energy_keV * 1e3 * physics.E_CHARGE
                    self.assertAlmostEqual(watts, beam.power_MW * 1e6 * capture * (1 - orbit) * (1 - cx))
                current = result.model.current_drive(op)
                self.assertTrue(np.all(np.isfinite(current.q)))
                self.assertAlmostEqual(current.I_p_A, current.I_nb_A + current.I_bs_A + current.I_ind_A)
                scientific = from_hotjass(result.model, op, current=current, scan=result.scan)
                self.assertEqual(scientific.backend, "beamplasma")
                self.assertEqual(scientific.models["scan_geometry"], "reduced_0.5D")
                wall = result.first_wall_profile
                self.assertTrue(np.all(wall["phi"] >= wall["J"]))
                self.assertAlmostEqual(wall["closure"], 1.0, delta=0.02)
                calculate_fast_ion_moments(scientific, retain_residence=True)

    def test_thermal_only_fusion_closes_on_equilibrium_volume(self):
        for beam in self.model.beams:
            beam.power_MW = 0.0
        self.model.plasma.p_ecrh_MW = 0.4
        self.model.plasma.p_icrh_MW = 0.3
        self.model.plasma.profile_averaging = True
        result = self.run_point("Calculated 2D")
        op = result.op
        self.assertEqual(op.P_capt_w, 0.0)
        self.assertEqual(op.pf_beam_w, 0.0)
        thermal = physics.profile_volume_average(op.pf_thermal_profile_wm3, np.asarray(op.rho_profile))
        self.assertAlmostEqual(result.volume_m3 * thermal, op.pf_thermal_w + op.pf_dd_thermal_w)
        self.assertEqual(result.model.current_drive(op).I_nb_A, 0.0)

    def test_poloidal_plot_uses_the_equilibrium_that_produced_the_data(self):
        for label, provider in (("Analytical Miller", "analytical_miller"), ("Calculated 2D", "calculated_2d")):
            with self.subTest(model=label):
                result = Result(ok=True, model=EquilibriumModel(self.model, provider), equilibrium=label)
                fig = Figure()
                ax = fig.add_subplot()
                HIJassApp._draw_plasma_cross_section(ax, result)
                expected_r, expected_z = result.model.equilibrium.boundary.contour()
                boundary = ax.lines[-1]
                np.testing.assert_array_equal(boundary.get_xdata(), expected_r)
                np.testing.assert_array_equal(boundary.get_ydata(), expected_z)
                axis = next(line for line in ax.lines if line.get_gid() == "magnetic-axis")
                np.testing.assert_allclose(axis.get_xydata()[0], result.model.equilibrium.axis)
                contours = [line for line in ax.lines if line.get_gid() == "psi-contour"]
                self.assertEqual(len(contours), 4)
                for line, level in zip(contours, (0.2, 0.4, 0.6, 0.8)):
                    np.testing.assert_allclose(
                        line.get_xydata(), np.asarray(result.model.equilibrium.surface(np.sqrt(level))).T)
                if label == "Calculated 2D":
                    np.testing.assert_array_equal(ax.collections[0].get_array(), result.poloidal_flux_grid[2])
                    self.assertEqual(fig.axes[-1].get_gid(), "plasma-flux-colorbar")

    def test_reduced_geometry_shows_boundary_and_axis(self):
        ax = Figure().add_subplot()
        HIJassApp._draw_plasma_cross_section(ax, Result(ok=True, model=self.model))
        self.assertEqual(ax.get_title(), DEFAULT_EQUILIBRIUM)
        self.assertEqual(len(ax.lines), 2)
        self.assertFalse(ax.collections)


if __name__ == "__main__":
    unittest.main()
