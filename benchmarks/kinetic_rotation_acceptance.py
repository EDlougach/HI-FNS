"""Collisionless rotation physics, desktop and export acceptance checks."""

import json
import os
import shutil
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from jsonschema import Draft202012Validator

import hi_fns_app
from benchmarks import operating_point_rotation_acceptance as desktop
from benchmarks.sorokina_density import CASES, X, comparison, ensemble, integrator
from benchmarks.sorokina_rotation import A, B0, ER, POSITIONS, R0, VT, backtrack, reduced
from hot_jass_config import export_hot_jass_config
from hotjass_results import from_hotjass
from operating_point_model import operating_point_model
from operating_point_rotation import solve_operating_point_rotation
from rotation_kinetic import KineticProfiles, KineticRotationSettings
from benchmarks import sorokina_temperature as thermal
from scientific_results_export import scientific_document

ROOT = Path(__file__).resolve().parents[1]


class KineticRotationAcceptance(unittest.TestCase):
    def test_homogeneous_control_and_reversal(self):
        x = [-1., -.8, 0., .8, 1.]
        base = reduced(x)
        zero = reduced(x, edge_er_V_m=0.)
        reverse = reduced(x, edge_er_V_m=-ER)
        flip = reduced(x, bt_sign=-1)
        for key in ("vphi_m_s", "vz_m_s", "exb_phi_m_s", "exb_z_m_s"):
            np.testing.assert_array_equal(zero[key], 0.)
            self.assertEqual(base[key][2], 0.)
            np.testing.assert_allclose(reverse[key], -np.asarray(base[key]))
            sign = -1 if key in ("vz_m_s", "exb_z_m_s") else 1
            np.testing.assert_allclose(flip[key], sign*np.asarray(base[key]))
        self.assertGreater(base["vphi_m_s"][1], 0.)
        self.assertLess(base["vphi_m_s"][-2], 0.)
        self.assertLess(base["exb_phi_m_s"][1], 0.)
        np.testing.assert_allclose(base["trapped_fraction"][:3], 0.)
        self.assertAlmostEqual(base["trapped_fraction"][-1], np.sqrt(2*A/(R0+A)))

    def test_density_gradient_separates_current_and_common_flow(self):
        for bad in (-.01, 1.01, True, "1", np.nan, None):
            with self.assertRaises(ValueError):
                KineticRotationSettings(0., bad)
        flat = reduced(X)
        off = reduced(X, peaked_fraction=1., edge_er_V_m=0.)
        on = reduced(X, peaked_fraction=1.)
        mixed = reduced(X, peaked_fraction=.3)
        g = (1-X**2)**2
        np.testing.assert_allclose(on["source_density"], g)
        for component in ("phi", "z"):
            key = component + "_"
            a, b = off["flux"], on["flux"]
            np.testing.assert_allclose(a[key+"plus"], -np.array(a[key+"minus"]))
            np.testing.assert_array_equal(a[key+"sum"], 0.)
            np.testing.assert_allclose(a[key+"difference"], b[key+"difference"])
            np.testing.assert_allclose(b[key+"sum"], 2*g*np.array(flat["flux"][key+"plus"]))
            np.testing.assert_allclose(b[key+"difference"], np.subtract(b[key+"plus"], b[key+"minus"]))
            np.testing.assert_allclose(b[key+"field"], .5*np.add(b[key+"plus"], b[key+"minus"]))
        for name, flux in mixed["flux"].items():
            np.testing.assert_allclose(flux, .3*np.array(on["flux"][name])+.7*np.array(flat["flux"][name]))
        at = 8  # x = 0.6
        self.assertGreater(off["flux"]["phi_plus"][at], on["flux"]["phi_plus"][at])
        self.assertGreater(on["flux"]["phi_plus"][at], 0.)
        self.assertLess(on["flux"]["phi_minus"][at], off["flux"]["phi_minus"][at])
        # An outward-positive Eᵣ = (Ti/e) d ln n / dr cancels the positive-ion
        # response locally. At x=.6 the edge coefficient is −70 kV/m.
        cancel = reduced([.6], peaked_fraction=1., edge_er_V_m=-70000.)
        self.assertAlmostEqual(cancel["vphi_m_s"][0], 0., places=8)
        self.assertAlmostEqual(cancel["vz_m_s"][0], 0., places=8)

    def test_gradient_edge_and_scientific_metadata(self):
        edge = reduced([.6, .99, 1.], peaked_fraction=1.)
        self.assertEqual(edge["velocity_supported"], [True, False, False])
        self.assertEqual(edge["vphi_m_s"][1:], [None, None])
        self.assertIsNone(edge["gradient_parameter"][-1])
        self.assertEqual(edge["flux"]["phi_plus"][-1], 0.)
        json.dumps(edge, allow_nan=False)
        model = operating_point_model(desktop.ponte_model(), "reduced_0.5D")
        op = model.operating_point()
        settings = KineticRotationSettings(0., 1.)
        profile = solve_operating_point_rotation(model, op, settings)
        data = from_hotjass(model, op, rotation_settings=settings, rotation_profile=profile)
        self.assertEqual(data.effective_inputs["kinetic_rotation"]["peaked_fraction"], 1.)
        q = data.quantities
        for name in ("midplane_toroidal_velocity", "midplane_vertical_velocity", "toroidal_mach_number"):
            item = q["rotation.profile." + name]
            self.assertEqual(item.availability, "partial")
            self.assertEqual(item.sample_status[0], "not_applicable")
            self.assertIsNone(item.values[-1])
        self.assertEqual(q["rotation.profile.flux_phi_plus"].availability, "available")
        np.testing.assert_allclose(q["rotation.profile.flux_phi_difference"].values, profile["flux"]["phi_difference"])
        json.dumps(scientific_document(data), allow_nan=False)

    @unittest.skipUnless(shutil.which("cc") and os.name == "posix", "requires a C compiler")
    def test_cartesian_orbits_against_cylindrical_reference(self):
        # Compare independent coordinate implementations for both charge signs.
        points = [-.6, .4, 1.]
        params = dict(power=6, transits=.16, steps_per_gyro=12)
        with integrator() as solve:
            result = ensemble(solve, x=points, **params)
        for name, (field, charge) in CASES.items():
            for source, fraction in (("uniform", 0.), ("peaked", 1.)):
                check = backtrack(points, edge_er=field, charge=charge, peaked_fraction=fraction, **params)
                actual = result["cases"][name][source]
                for key, ref in (("phi", "flux_phi"), ("z", "flux_z"), ("density_over_nA", "density_ratio")):
                    np.testing.assert_allclose(actual[key], check[ref], atol=2e-10, rtol=1e-9)

    def test_archived_density_comparison(self):
        data = json.loads((ROOT / "benchmarks/results/sorokina-density.json").read_text())
        stats = comparison(data)
        for case in CASES:
            first, fine = (r["cases"][case] for r in data["orbits"][:2])
            self.assertLess(fine["max_Pphi_error_over_mR0vT"], .27*first["max_Pphi_error_over_mR0vT"])
            np.testing.assert_allclose(first["peaked"]["phi"], fine["peaked"]["phi"], atol=5e-6)
            self.assertLess(stats[case]["rmse_interior"], .002)
        np.testing.assert_allclose(stats["off_sum"]["full"], 0., atol=1e-10)
        self.assertGreater(stats["on_plus"]["full"][8], 0.)
        self.assertLess(stats["on_plus"]["full"][8], stats["off_plus"]["full"][8])
        self.assertLess(stats["on_minus"]["full"][8], stats["off_minus"]["full"][8])
        self.assertGreater(stats["on_plus"]["max_abs_edge"], .001)

    def test_perpendicular_drift_and_quadrature(self):
        x = np.linspace(-1, 1, 41)
        for sign in (-1, 1):
            k = reduced(x, q=1.7, bt_sign=sign)
            # (V − VE) is parallel to B at each midplane point.
            phi = np.subtract(k["vphi_m_s"], k["exb_phi_m_s"])
            vertical = np.subtract(k["vz_m_s"], k["exb_z_m_s"])
            np.testing.assert_allclose(vertical, -sign*x*A/(1.7*R0)*phi, atol=1e-10)
            fine = reduced(x, q=1.7, bt_sign=sign, order=96)
            for key in ("vphi_m_s", "vz_m_s"):
                np.testing.assert_allclose(k[key], fine[key], atol=0.005)

    def test_archived_shaping_comparison(self):
        from benchmarks.sorokina_shaping import comparison, SHAPES
        rows = comparison()
        for shot in thermal.SHOTS:
            for mode, direction, limit in (("fixed_q", -1, .4), ("fixed_current", 1, 1.4)):
                def profile(k, d):
                    return rows[mode, k, d, shot, "profiles", "phi"]
                self.assertLess(max(profile(k, d)["rmse"] for k, d in SHAPES), limit)
                for key in ("orbit", "reduced"):
                    self.assertGreater(direction*(profile(2., 0.)[key][6]-profile(1., 0.)[key][6]), 0)
                    self.assertGreater(profile(1.7, .4)[key][6], profile(1.7, -.4)[key][6])
                    self.assertLess(profile(1., 0.)[key][2], 0)

    def test_jet_mapped_archive(self):
        from benchmarks.jet_kinetic_mapping import compare
        cases = compare()
        for shot in thermal.SHOTS:
            case = cases[shot]
            self.assertLess(case["rho_tor"][6], .4)
            self.assertGreater(case["field_V_m"][6], 80000.)
            self.assertLess(case["field_samples"]["edge_er_V_m"], 0.)
            self.assertLess(case["energy_error"], .01)
            self.assertLess(case["momentum_error"], .001)
            for component in ("phi", "z"):
                row = case[component]
                self.assertLess(max(abs(np.array(row["dt_change"]))), .05)
                self.assertLess(row["rmse"], 6.)
            for key in ("orbit", "reduced"):
                self.assertLess(case["phi"][key][2], 0.)
                self.assertGreater(case["phi"][key][6], 50.)

    def test_mapped_fields_and_flux_coordinates(self):
        from rotation_kinetic import surface_map
        y = np.linspace(0., 1., 101)
        z, jac = surface_map(y, .4, 0., "toroidal_flux")
        np.testing.assert_allclose(z, (1-np.sqrt(1-.16*y))/(1-np.sqrt(.84)), atol=1e-11)
        self.assertTrue(np.all(jac > 0))
        volume, slope = surface_map(y, .4, .3, "volume")
        np.testing.assert_allclose(volume, y*(1-.03*y)/.97)
        np.testing.assert_allclose(slope, (1-.06*y)/.97)
        with self.assertRaises(ValueError):
            KineticRotationSettings(0., er_interior_V_m=[float("nan")])
        x = np.linspace(-1., 1., 9)
        ref = reduced(x)
        linear = reduced(x, er_interior_V_m=[ER*.25, ER*.5, ER*.75])
        np.testing.assert_allclose(ref["vphi_m_s"], linear["vphi_m_s"])
        case = reduced(x, q=1.2, geometry_mode="mapped_current", elongation=1.6, triangularity=.25,
                       plasma_current_A=3.5e6, er_interior_V_m=[-100., 200., 0.])
        np.testing.assert_allclose(case["radial_field_V_m"], [ER, 0., 200., -100., 0., -100., 200., 0., ER])
        self.assertEqual(case["q_axis"], 1.2)
        self.assertAlmostEqual(case["plasma_current_A"], 3.5e6)
        self.assertEqual(case["vphi_m_s"][7], 0.)

    def test_shaping_constraints(self):
        x = np.array([-.8, -.4, 0., .4, .8])
        circle = reduced(x, q=1.)
        np.testing.assert_array_equal(circle["vphi_m_s"], reduced(x, q=1., geometry_mode="fixed_q")["vphi_m_s"])
        shape = dict(elongation=1.7, triangularity=.4)
        fixed = reduced(x, geometry_mode="fixed_q", q=1., **shape)
        matched = reduced(x, geometry_mode="fixed_current", q=3., plasma_current_A=fixed["plasma_current_A"], **shape)
        fine = reduced(x, geometry_mode="fixed_q", q=1., order=96, **shape)
        for key in ("vphi_m_s", "vz_m_s", "trapped_fraction", "poloidal_field_T"):
            np.testing.assert_allclose(fixed[key], matched[key])
            np.testing.assert_allclose(fixed[key], fine[key], atol=.005)
            self.assertEqual(fixed[key][2], 0.)
        np.testing.assert_allclose(fixed["safety_factor"], circle["safety_factor"])
        phi = np.subtract(fixed["vphi_m_s"], fixed["exb_phi_m_s"])
        z = np.subtract(fixed["vz_m_s"], fixed["exb_z_m_s"])
        np.testing.assert_allclose(z, -x*A/R0*1.7*fixed["flux_factor"]*phi, atol=1e-10)
        with self.assertRaises(ValueError):
            reduced(x, geometry_mode="fixed_current")
        with self.assertRaises(ValueError):
            reduced(x, geometry_mode="fixed_q", triangularity=1.)
        with self.assertRaises(ValueError):
            KineticRotationSettings(0., geometry_mode="unknown")

    def test_independent_backtracking(self):
        # A short smoke check of the integrator. See --convergence for production statistics.
        sample = backtrack([-.8, .8], power=7, steps_per_gyro=12, transits=1)
        self.assertLess(sample["max_energy_error_over_T"], 1e-4)
        self.assertLess(sample["max_Pphi_error_over_mR0vT"], 1e-3)
        k = reduced(sample["x"])
        for component in ("vphi", "vz"):
            np.testing.assert_allclose(sample[component + "_over_vT"],
                                       np.array(k[component + "_m_s"])/VT, atol=.004)

    def test_archived_proton_comparison(self):
        data = json.loads((ROOT / "benchmarks/results/sorokina-midplane.json").read_text())
        k = reduced(data["x"])
        coarse, fine, *long_runs = data["orbits"]
        self.assertEqual(len(long_runs), 4)
        for error in ("max_energy_error_over_T", "max_Pphi_error_over_mR0vT"):
            self.assertLess(fine[error], .27*coarse[error])
        for component in ("vphi", "vz"):
            key = component + "_over_vT"
            np.testing.assert_allclose(coarse[key], fine[key], atol=3e-7)
            current = np.array(k[component + "_m_s"])/VT
            np.testing.assert_allclose(current, data[key], atol=1e-10)
            mean = np.mean([row[key] for row in long_runs], axis=0)
            # This is a finite-width, finite-time cross-check, not a quadrature tolerance.
            np.testing.assert_allclose(mean, current, atol=6e-4)

    def test_temperature_drive_and_pressure_gradient(self):
        # Profiles affine in y give exact derivatives on this nonuniform grid.
        rho = np.array([0., .2, .75, 1.])
        x = np.array([-.7, -.3, 0., .3, .7])
        profile = KineticProfiles(rho, 7e19*(1-.3*rho**2), 4-2*rho**2)
        def solve(mode, field=0., p=profile):
            return reduced(x, profiles=p, source_mode=mode, edge_er_V_m=field)

        base = solve("uniform", ER)
        np.testing.assert_allclose(base["vphi_m_s"], reduced(x, ti_keV=4.)["vphi_m_s"])
        np.testing.assert_allclose(base["source_ti_keV"], 4.)
        density, temp, both = (solve(mode) for mode in ("density", "temperature", "profiles"))
        g, ti = 1-.3*x**2, 4-2*x**2
        np.testing.assert_allclose(both["source_ti_keV"], ti)
        np.testing.assert_allclose(both["source_density"], g)
        for key in ("vphi_m_s", "vz_m_s"):
            # The density contribution rescales with local Ti. Simply adding the
            # density-only and temperature-only runs would count too much.
            np.testing.assert_allclose(both[key], np.array(density[key])*ti/4 + temp[key], atol=1e-9)
            np.testing.assert_allclose(temp[key], np.asarray(base[key])*4000/(A*ER), atol=1e-9)
            np.testing.assert_allclose(solve("temperature", -4000/A)[key], 0., atol=1e-9)
            hollow = KineticProfiles(rho, np.ones_like(rho), 4+2*rho**2)
            np.testing.assert_allclose(solve("temperature", p=hollow)[key], -np.asarray(temp[key]), atol=1e-9)
        for component in ("phi_", "z_"):
            f = solve("profiles", ER)["flux"]
            np.testing.assert_allclose(f[component+"gradient"],
                                       np.add(f[component+"temperature"], f[component+"density"]))
            np.testing.assert_allclose(f[component+"plus"], np.add(f[component+"gradient"], f[component+"field"]))
            np.testing.assert_allclose(f[component+"minus"], np.subtract(f[component+"field"], f[component+"gradient"]))

    def test_invalid_sources_and_masked_temperature_edge(self):
        for args in (dict(source_mode="other"), dict(source_mode="profiles", peaked_fraction=.1)):
            with self.assertRaises(ValueError):
                KineticRotationSettings(0., **args)
        for p in (None, KineticProfiles([], [], []), KineticProfiles([0., .9], [1., 1.], [1., 1.]),
                  KineticProfiles([0., .5, 1.], [1., 0., 1.], [3., 2., 1.]),
                  KineticProfiles([0., 1.], [1., 1.], [1., np.nan])):
            with self.assertRaises(ValueError):
                reduced([.2], profiles=p, source_mode="profiles")
        edge = reduced([0., .5, 1.], profiles=KineticProfiles([0., 1.], [1., 1.], [1., 0.]),
                       source_mode="temperature")
        self.assertEqual(edge["velocity_supported"], [True, True, False])
        for term in (edge["flux"]["phi_plus"], edge["vphi_m_s"], edge["temperature_parameter"]):
            self.assertIsNone(term[-1])
        json.dumps(edge, allow_nan=False)
        # Two opposing drives can give zero pressure slope while each is too steep.
        r = np.sqrt([0., .4999, .5, .5001, 1.])
        pair = KineticProfiles(r, [2., 1.1, 1., .9, .5], [2., 3.6, 4., 4.4, 6.])
        point = reduced([r[2]], profiles=pair, source_mode="profiles", edge_er_V_m=0.)
        self.assertGreater(point["temperature_parameter"][0], 1.)
        self.assertLess(point["gradient_parameter"][0], 1e-8)
        self.assertFalse(point["velocity_supported"][0])

    @unittest.skipUnless(shutil.which("cc") and os.name == "posix", "requires a C compiler")
    def test_maxwellian_orbit_weights(self):
        # Force-free straight paths give an independent, exact source-weight check.
        # Include both a mid-cell lookup and a marker leaving the plasma.
        v = np.array([[.3, .7, -.6], [-1., .2, .4], [2., 0., 0.]])
        table = np.array([[1., 1., 1., 1.5], [.5, .3, .4, .5]])
        out, sums = np.zeros((3, 4)), np.zeros((3, 9))
        with integrator(profiles=True) as solve:
            solve(3, v, out, 3., 1., 1., 3.5, .1, 0., 0., 4, 1, table, sums, 1, 2)
        expected = np.zeros_like(sums)
        for step in (2, 4):
            for i, velocity in enumerate(v):
                u, w, z = np.array([3.5, 0., 0.]) + .1*step*velocity
                y = (np.hypot(u, w)-3.)**2 + z*z
                if y > 1.:
                    expected[i, 8] += 1.
                    continue
                for j in (0, 1):
                    g, t = ((1-y)*table[0]+y*table[1])[2*j:2*j+2]
                    for k, temp in enumerate((table[0, 2*j+1], t)):
                        weight = np.exp(-velocity@velocity/temp)/temp**1.5
                        expected[i, 4*j+2*k:4*j+2*k+2] += [weight, g*weight]
        np.testing.assert_allclose(sums, expected, atol=1e-13)

    def test_archived_temperature_comparison(self):
        data = json.loads(thermal.ARCHIVE.read_text())
        results = thermal.comparison(data)
        for shot in thermal.SHOTS:
            for field in thermal.FIELDS:
                row = results["shots"][shot][field]["phi"]
                self.assertLess(row["profiles"]["rmse"], 600.)
                self.assertLess(row["profiles"]["max_step_change"], 3.)
                self.assertLess(row["profiles"]["max_weight_change"], 4.)
                self.assertGreater(row["change_with_ti"]["full"][6], 3500.)
                self.assertLess(row["change_with_ti"]["full"][2], -1500.)
                if field == "off":
                    np.testing.assert_allclose(row["uniform"]["full"], 0., atol=1e-5)
        for field in thermal.FIELDS:
            a, b = (r["cases"][field] for r in data["orbits"][:2])
            self.assertLess(b["max_Pphi_error_over_mR0vref"], .3*a["max_Pphi_error_over_mR0vref"])
        with self.assertRaises(ValueError):
            thermal.comparison(dict(data, orbits=data["orbits"][:-1]))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "summary.json"
            with patch("sys.argv", ["benchmark", "--summary", str(path)]), patch("builtins.print"):
                thermal.main()
            self.assertEqual(json.loads(path.read_text()), results)

    def test_domain_and_isothermal_scaling(self):
        for bad in (None, True, "0", np.nan, np.inf):
            with self.assertRaises(ValueError):
                KineticRotationSettings(bad)
        for bad in (dict(q=0), dict(field_T=-B0), dict(minor_radius_m=R0), dict(order=1), dict(ti_keV=0)):
            with self.assertRaises(ValueError):
                reduced(POSITIONS, **bad)
        cold, hot = reduced(POSITIONS, ti_keV=1.), reduced(POSITIONS, ti_keV=4.)
        np.testing.assert_array_equal(cold["vphi_m_s"], hot["vphi_m_s"])
        self.assertAlmostEqual(hot["response_parameter"]*2, cold["response_parameter"])
        self.assertAlmostEqual(hot["orbit_parameter"], 2*cold["orbit_parameter"])

    def test_surface_average_and_pressure_balance(self):
        x = np.array([-.8, -.4, 0., .4, .8])
        base = reduced(x, peaked_fraction=1., edge_er_V_m=0.)
        surface = base["surface_average"]
        np.testing.assert_allclose(surface["r_over_a"], [0., .4, .8])
        np.testing.assert_allclose(surface["pressure_field_m_s"], 0., atol=1e-8)
        # In circular geometry D times the passing term is constant on the
        # surface. Integrate the reconstructed local flow independently.
        d = .4*A/R0
        dtheta = 1 + d*np.cos(np.arange(1024)*2*np.pi/1024)
        v_in, v_out = base["vphi_m_s"][1], base["vphi_m_s"][3]
        drive = ((1-d)*v_in - (1+d)*v_out)/(4*d)
        numerator = (1+d)*v_out + drive*(1+d)**2
        expected = np.average(numerator/dtheta - drive*dtheta, weights=dtheta)
        self.assertAlmostEqual(surface["zero_field_m_s"][1], expected)
        # A prescribed field outside the linear range must not hide the zero-field control.
        strong = reduced(x, edge_er_V_m=1e7)["surface_average"]
        self.assertIsNone(strong["prescribed_m_s"][1])
        self.assertEqual(strong["zero_field_m_s"][1], 0.)

    def test_ponte_surface_comparison(self):
        model = desktop.desktop_model(ROOT / "hi_fns_app.py", "PONTE")
        for beam in model.beams:
            beam.power_MW = 0.
        model = operating_point_model(model, "analytical_miller")
        point = model.operating_point()
        settings = KineticRotationSettings(0., source_mode="profiles", geometry_mode="mapped_current")
        solution = solve_operating_point_rotation(model, point, settings)
        surface = solution["surface_average"]
        self.assertEqual(len(surface["rho_volume"]), 61)
        self.assertAlmostEqual(surface["r_over_a"][24], .4)
        for key, expected in (("zero_field_m_s", 46.36), ("pressure_field_m_s", 0.),
                              ("parra_m_s", -149.83), ("parra_field_m_s", -33.36),
                              ("pressure_V_m", -105.48), ("parra_V_m", -181.38)):
            self.assertAlmostEqual(surface[key][24]/1000, expected, delta=.05)
        self.assertIsNone(surface["pressure_field_m_s"][-1])
        exported = from_hotjass(model, point, rotation_settings=settings, rotation_profile=solution)
        profile = exported.quantities["rotation.profile.surface_velocity_parra_field"]
        self.assertEqual(profile.grid_ids, ("rotation_kinetic_volume_radius",))
        np.testing.assert_allclose(np.asarray(profile.values, float), np.asarray(surface["parra_field_m_s"], float))
        json.dumps(scientific_document(exported), allow_nan=False)

    def test_operating_points_and_exports(self):
        for provider in ("reduced_0.5D", "analytical_miller", "calculated_2d"):
            with self.subTest(provider=provider):
                model = operating_point_model(desktop.ponte_model(), provider)
                point = model.operating_point()
                for geometry in ("fixed_q", "fixed_current"):
                    setting = KineticRotationSettings(-1200., geometry_mode=geometry)
                    shaped = solve_operating_point_rotation(model, point, setting)
                    self.assertEqual(shaped["elongation"], model.plasma.elongation)
                    if geometry == "fixed_current":
                        self.assertAlmostEqual(shaped["plasma_current_A"], model.plasma.plasma_current)
                    else:
                        self.assertEqual(shaped["q_axis"], model.plasma.q0)
                    export = from_hotjass(model, point, rotation_settings=setting, rotation_profile=shaped)
                    self.assertEqual(export.effective_inputs["kinetic_rotation"]["geometry_mode"], geometry)
                    json.dumps(scientific_document(export), allow_nan=False)
                settings = KineticRotationSettings(-1200.)
                solution = solve_operating_point_rotation(model, point, settings)
                data = from_hotjass(model, point, rotation_settings=settings, rotation_profile=solution)
                self.assertEqual(data.models["rotation"], "kinetic")
                self.assertEqual(data.effective_inputs["kinetic_rotation"]["edge_er_V_m"], -1200.)
                self.assertNotIn("native_rotation", data.effective_inputs)
                self.assertNotIn("rotation.velocity", data.quantities)
                self.assertNotIn("rotation.profile.angular_velocity", data.quantities)
                local = data.quantities["rotation.profile.midplane_toroidal_velocity"]
                self.assertEqual(local.grid_ids, ("rotation_midplane_x",))
                np.testing.assert_allclose(local.values, solution["vphi_m_s"])
                self.assertEqual(model.plasma.rotation_model, "off")
                json.dumps(scientific_document(data), allow_nan=False)
                profile_settings = KineticRotationSettings(-1200., source_mode="profiles")
                k = solve_operating_point_rotation(model, point, profile_settings)
                self.assertAlmostEqual(k["source_ti_keV"][60], point.Ti_profile_keV[0])
                self.assertAlmostEqual(k["source_density"][60], 1.)
                self.assertGreater(k["source_ti_keV"][60], k["source_ti_keV"][90])
                extended = from_hotjass(model, point, rotation_settings=profile_settings, rotation_profile=k)
                self.assertEqual(extended.effective_inputs["kinetic_rotation"]["source_mode"], "profiles")
                self.assertEqual(extended.quantities["rotation.profile.flux_phi_temperature"].values[90],
                                 k["flux"]["phi_temperature"][90])
                json.dumps(scientific_document(extended), allow_nan=False)
                unavailable = from_hotjass(model, point, rotation_settings=settings, rotation_error="bad field")
                self.assertEqual(unavailable.quantities["rotation.profile.midplane_toroidal_velocity"].reason,
                                 "bad field")

    @unittest.skipUnless(os.environ.get("DISPLAY"), "requires Tk or xvfb-run")
    def test_kinetic_desktop_round_trip(self):
        with tempfile.TemporaryDirectory() as folder, patch.object(hi_fns_app, "SETTINGS_PATH",
                                                                  Path(folder) / "settings.json"):
            app = hi_fns_app.HIJassApp()
            try:
                app.update()
                with patch.object(app, "_run"):
                    app._apply_preset("JET")
                app.tv_op.set("Rotation")
                app._on_result_tab_shown("Rotation")
                label = "Kinetic (Sorokina)"
                app.rotation_model_var.set(label)
                app._set_entry("rotation.edge_er_V_m", "")
                self.assertFalse(app._run())
                self.assertIn("Kinetic edge", app.status.cget("text"))
                app._set_entry("rotation.edge_er_V_m", -10000.)
                doc = app._config_document()
                schema = json.loads((ROOT / "docs/examples/machine-config-v1.schema.json").read_text())
                Draft202012Validator(schema).validate(doc)
                model = hi_fns_app.HotJassModel()
                entries, labels, *_ = app._decode_config(doc, model=model)
                self.assertEqual(labels["rotation_model"], label)
                self.assertEqual(float(entries["rotation.edge_er_V_m"]), -10000.)
                self.assertNotIn("peaked_fraction", doc["inputs"]["rotation"])
                self.assertEqual(float(entries["rotation.peaked_fraction"]), 0.)
                web, notes = export_hot_jass_config(doc, labels=labels, model=model)
                self.assertEqual(web["rotation_model"], "Off")
                self.assertTrue(any(label in note for note in notes))
                scan = hi_fns_app.HotJassModel.density_scan
                with patch.object(hi_fns_app.HotJassModel, "density_scan",
                                  lambda m, n_e=None: scan(m, [m.plasma.central_density] if n_e is None else n_e)):
                    self.assertTrue(app._run(), app.status.cget("text"))
                    desktop.OperatingPointRotationAcceptance._wait_for_run(self, app)
                result = app.last_result
                self.assertIsNotNone(result.rotation_profile, result.rotation_error)
                self.assertEqual(app.equilibrium_var.get(), hi_fns_app.DEFAULT_EQUILIBRIUM)
                self.assertIn("Collisionless", app.rotation_readout.cget("text"))
                self.assertEqual(len(app.rotation_fig.axes), 2)
                k = result.rotation_profile
                # User Guide example at the two crossings of the r/a = 0.8 surface.
                np.testing.assert_allclose(np.interp([-.8, .8], k["x"], k["vphi_m_s"]), [2610., -5640.], atol=5)
                data = app._scientific_result(result)
                np.testing.assert_allclose(app.rotation_fig.axes[0].lines[0].get_ydata()*1e3,
                                           data.quantities["rotation.profile.midplane_toroidal_velocity"].values)
                for mode, key in (("Mach number", "mach"), ("Trapped fraction", "trapped_fraction")):
                    app.rotation_plot_selector.set(mode)
                    app._render_rotation(result)
                    np.testing.assert_allclose(app.rotation_fig.axes[0].lines[0].get_ydata(),
                                               result.rotation_profile[key])
                app._set_entry("rotation.peaked_fraction", 1.1)
                self.assertFalse(app._run())
                app._set_entry("rotation.peaked_fraction", 1.)
                new_doc = app._config_document()
                Draft202012Validator(schema).validate(new_doc)
                self.assertEqual(float(app._decode_config(new_doc)[0]["rotation.peaked_fraction"]), 1.)
                with patch.object(hi_fns_app.HotJassModel, "density_scan",
                                  lambda m, n_e=None: scan(m, [m.plasma.central_density] if n_e is None else n_e)):
                    self.assertTrue(app._run(), app.status.cget("text"))
                    desktop.OperatingPointRotationAcceptance._wait_for_run(self, app)
                app.rotation_plot_selector.set("Source flux")
                app._render_rotation(app.last_result)
                first, second = app.rotation_fig.axes
                flux = app.last_result.rotation_profile["flux"]
                np.testing.assert_allclose(first.lines[0].get_ydata(), flux["phi_plus"])
                np.testing.assert_allclose(second.lines[1].get_ydata(), flux["phi_gradient"])
                app.rotation_plot_selector.set("Distribution")
                app._render_rotation(app.last_result)
                self.assertTrue(app.distribution_selector.winfo_manager())
                for name, position in app.distribution_points.items():
                    app.distribution_selector.set(name)
                    app._render_rotation(app.last_result)
                    task = app.orbit_tasks[position]
                    pitch, zero, prescribed = task.result(timeout=60)
                    app._render_rotation(app.last_result)
                    self.assertIs(task, app.orbit_tasks[position])
                    axes, = app.rotation_fig.axes
                    self.assertEqual(len(axes.lines), 2)
                    np.testing.assert_array_equal(axes.lines[0].get_xdata(), pitch)
                    np.testing.assert_array_equal(axes.lines[0].get_ydata(), prescribed)
                    np.testing.assert_array_equal(axes.lines[1].get_ydata(), zero)
                    self.assertGreater(np.max(abs(zero-prescribed)), 0.)
                app.rotation_plot_selector.set("Force balance")
                app._render_rotation(app.last_result)
                self.assertFalse(app.distribution_selector.winfo_manager())
                x, terms = app.orbit_tasks["balance"].result(timeout=180)
                app._render_rotation(app.last_result)
                axes, = app.rotation_fig.axes
                self.assertEqual(len(axes.lines), 5)
                for line, values in zip(axes.lines, [*terms, terms.sum(axis=0)]):
                    np.testing.assert_array_equal(line.get_xdata(), x)
                    np.testing.assert_allclose(line.get_ydata(), values/1000)
                app.rotation_plot_selector.set("Midplane flows")
                app._render_rotation(app.last_result)
                self.assertFalse(app.distribution_selector.winfo_manager())
                self.assertIsNone(app.orbit_poll)
                self.assertTrue(np.isnan(app.rotation_fig.axes[0].lines[0].get_ydata()[0]))
                record = str(Path(folder) / "record.json")
                with patch.object(hi_fns_app.filedialog, "asksaveasfilename", return_value=record):
                    app._export_json()
                with patch.object(app, "_run"), patch.object(hi_fns_app.filedialog, "askopenfilename", return_value=record):
                    app._apply_preset("PONTE")
                    app._import_json()
                self.assertEqual(app.rotation_model_var.get(), label)
                self.assertEqual(float(app.entries["rotation.edge_er_V_m"].get()), -10000.)
                self.assertEqual(float(app.entries["rotation.peaked_fraction"].get()), 1.)
                self.assertEqual(app.kinetic_source_var.get(), "Analytic (Section 5)")
                self.assertEqual(app.kinetic_geometry_var.get(), "Circular reference")
                app.kinetic_geometry_var.set("Mapped · q₀ + Ip")
                app.kinetic_er_var.set("3000, 5000, -2000")
                app.kinetic_source_var.set("Fuel density + Ti")
                app.profile_var.set(False)
                self.assertFalse(app._run())
                self.assertIn("profile averaging", app.status.cget("text"))
                app.profile_var.set(True)
                config = app._config_document()
                Draft202012Validator(schema).validate(config)
                self.assertEqual(config["controls"]["kinetic_geometry"], "mapped_current")
                self.assertEqual(app._decode_config(config)[1]["kinetic_geometry"], "Mapped · q₀ + Ip")
                self.assertEqual(config["controls"]["kinetic_source"], "profiles")
                self.assertEqual(app._decode_config(config)[1]["kinetic_source"], "Fuel density + Ti")
                with patch.object(hi_fns_app.HotJassModel, "density_scan",
                                  lambda m, n_e=None: scan(m, [m.plasma.central_density] if n_e is None else n_e)):
                    self.assertTrue(app._run(), app.status.cget("text"))
                    desktop.OperatingPointRotationAcceptance._wait_for_run(self, app)
                self.assertIsNotNone(app.last_result.rotation_profile, app.last_result.rotation_error)
                self.assertEqual(app.last_result.rotation_settings.peaked_fraction, 0.)
                app.rotation_plot_selector.set("Eᵣ and mapping")
                app._render_rotation(app.last_result)
                self.assertAlmostEqual(app.rotation_fig.axes[0].lines[0].get_ydata()[90], 5.)
                app.rotation_plot_selector.set("Magnetic geometry")
                app._render_rotation(app.last_result)
                np.testing.assert_allclose(app.rotation_fig.axes[0].lines[0].get_ydata(),
                                           app.last_result.rotation_profile["safety_factor"])
                app.rotation_plot_selector.set("Surface average")
                app._render_rotation(app.last_result)
                surface = app.last_result.rotation_profile["surface_average"]
                velocity, field = app.rotation_fig.axes
                for line, key in zip(velocity.lines, ("zero_field_m_s", "pressure_field_m_s",
                                                     "parra_m_s", "parra_field_m_s", "prescribed_m_s")):
                    np.testing.assert_allclose(line.get_xdata(), surface["rho_volume"])
                    np.testing.assert_allclose(line.get_ydata(), np.asarray(surface[key], float)/1000)
                np.testing.assert_allclose(field.lines[2].get_ydata(), np.asarray(surface["parra_V_m"], float)/1000)
                self.assertEqual(app.kinetic_plot_menu.get(), "Surface average")
                app.rotation_plot_selector.set("Profiles and gradients")
                app._render_rotation(app.last_result)
                first, second = app.rotation_fig.axes
                k = app.last_result.rotation_profile
                np.testing.assert_allclose(first.lines[0].get_ydata(), k["source_density"])
                np.testing.assert_allclose(np.asarray(second.lines[1].get_ydata(), float),
                                           np.asarray(k["flux"]["phi_temperature"], float), equal_nan=True)
                with patch.object(hi_fns_app.filedialog, "asksaveasfilename", return_value=record):
                    app._export_json()
                with patch.object(app, "_run"), patch.object(hi_fns_app.filedialog, "askopenfilename", return_value=record):
                    app._apply_preset("PONTE")
                    app._import_json()
                self.assertEqual(app.kinetic_source_var.get(), "Fuel density + Ti")
                self.assertEqual(app.kinetic_geometry_var.get(), "Mapped · q₀ + Ip")
                self.assertEqual(hi_fns_app._interior_field(app.kinetic_er_var.get()), (3000., 5000., -2000.))
            finally:
                desktop.OperatingPointRotationAcceptance._close_app(app)


if __name__ == "__main__":
    unittest.main()
