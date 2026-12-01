"""Compare HI-FNS NBI_OUT files with the actual HOT-JASS v1 writer.

Set HOT_JASS_REFERENCE to a reference checkout or use the sibling HOT-Jass_web.
Only the writer and its helpers are loaded from the web app, without Panel.
"""

import ast
from collections import Counter, namedtuple
from dataclasses import replace
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.preset_scan import MACHINES, ROOT, assignments, desktop_model, load_functions, web_model
from hotjass import physics
from hotjass_core import HotJassModel
from hotjass_results import from_hotjass
from nbi_out_export import PRESSURE_MODELS, NBIOutOptions, export_nbi_out, nbi_out_text


def reference_writer(path):
    nodes = ast.parse(path.read_bytes(), filename=str(path)).body
    scope = dict(np=np, hj_physics=physics, namedtuple=namedtuple, Counter=Counter, HotJassModel=HotJassModel)
    definitions = assignments(nodes)
    for name in ("BeamPart", "_K_NAME", "_K_LS", "NBI_OUT_COLUMNS", "FAST_PRESSURE_PITCH2"):
        scope[name] = eval(compile(ast.Expression(definitions[name]), str(path), "eval"), scope)
    load_functions(nodes, ("_beam_parts", "_tau_ratio_on", "_pitch_relax_l2", "_fast_pitch2_profiles",
                           "_nbi_out_data", "_nbi_out_text"), scope, path)
    return scope


def parse_table(text):
    lines = text.splitlines()
    scalars = dict((line[:10].strip(), line[10:].strip()) for line in lines[1:16])
    assert lines[0] == "# NBI_OUT v1" and lines[16] == "SOURCES" and lines[-1] == "END"
    assert tuple(scalars) == ("TIME", "NCALL", "NA1", "STATUS", "MESSAGE", "PINJ", "PSHINE", "PION", "PLOSS",
                              "PHEAT", "WFAST", "IBM", "TORQ", "NRATE", "NSRC")
    ns = int(scalars["NSRC"])
    assert lines[17 + ns] == f"{'NPROF':<10}{22:10d}" and lines[18 + ns].startswith("COLUMNS ")
    cols = lines[18 + ns].split()[1:]
    rows = lines[19 + ns:-1]
    assert len(rows) == int(scalars["NA1"]) and len(cols) == 22
    assert all(len(row) == 22 * 24 for row in rows)
    sources = []
    for row in lines[17:17 + ns]:
        assert len(row) == 10 + 4 * 24
        sources.append((int(row[:10]), *(float(row[i:i + 24]) for i in range(10, len(row), 24))))
    values = np.asarray([[float(row[i:i + 24]) for i in range(0, len(row), 24)] for row in rows])
    return scalars, sources, dict(zip(cols, values.T))


def configure_custom(model):
    p = model.plasma
    p.bt_sign, p.ip_sign, p.q0 = -1, -1, 0.83
    p.hydrogen_fraction, p.deuterium_fraction, p.tritium_fraction = 0.125, 0.625, 0.25
    p.delayed_loss_factor, p.cm_energy_correction = 1.0, True
    p.rotation_model = "momentum_balance"
    beam, counter = model.beams
    beam.energy_fractions = (0, 0.6, 0.4)
    beam.beam_width_m, beam.beam_height_m, beam.vertical_angle_deg = 0.02, 0.03, 10.0
    counter.species, counter.power_MW, counter.co_current = "T", 0.15, False
    counter.vertical_angle_deg = -4.0


class NBIOutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = Path(os.environ.get("HOT_JASS_REFERENCE", ROOT.parent / "HOT-Jass_web")) / "app.py"
        cls.writer = reference_writer(cls.reference)

    def compare(self, name, model, point, current, other_model, other_point, options):
        science = from_hotjass(model, point, current=current)
        with patch.object(model, "operating_point", side_effect=AssertionError("unexpected solve")), \
             patch.object(model, "density_scan", side_effect=AssertionError("unexpected scan")), \
             patch.object(model, "current_drive", side_effect=AssertionError("unexpected current calculation")):
            actual = nbi_out_text(model, point, science, current=current, options=options)
        expected = self.writer["_nbi_out_text"](other_point, other_model, options.na1,
                                                self.writer["FAST_PRESSURE_PITCH2"][options.pressure])
        self.assertEqual(actual, expected)
        s, sources, profiles = table = parse_table(actual)
        self.assertEqual(tuple(profiles), tuple(self.writer["NBI_OUT_COLUMNS"]))
        rho = (np.arange(options.na1) + 0.5) / options.na1
        np.testing.assert_array_equal(profiles["RHO"], rho * model.plasma.minor_radius * np.sqrt(model.plasma.elongation))
        for col in ("SNNBM", "NNBM1", "NNBM2", "NNBM3"):
            np.testing.assert_array_equal(profiles[col], 0)
        for i, row in enumerate(sources, start=1):
            self.assertEqual(row[0], i)
            self.assertAlmostEqual(row[1] - row[2], row[3], delta=1e-8)
        def vint(array):
            return float(model.plasma_volume() * np.sum(array * 2.0 * rho) * (1.0 / options.na1))

        self.assertEqual(float(s["PHEAT"]), vint(profiles["PEBM"] + profiles["PIBM"]))
        self.assertEqual(float(s["WFAST"]), vint(profiles["PBPER"] + 0.5 * profiles["PBLON"]))
        self.assertAlmostEqual(sum(row[4] for row in sources), float(s["PLOSS"]), delta=1e-8)
        if int(s["STATUS"]) == -3:
            np.testing.assert_array_equal(np.array(list(profiles.values())[1:]), 0)
            self.assertEqual(float(s["IBM"]), 0)
        else:
            self.assertEqual(float(s["IBM"]), current.I_nb_A)
        current_integral = vint(profiles["CUBM"]) / (2 * np.pi * model.plasma.major_radius)
        current_residual = current_integral - float(s["IBM"])
        power_residual = float(s["PION"]) - (float(s["PHEAT"]) + float(s["PLOSS"]))
        native_wfast = science.quantities["energy.fast_stored"].values
        wfast_difference = "N/A" if native_wfast is None else f"{float(s['WFAST']) - native_wfast:.9g} J"
        print(f"{name}: byte-identical; STATUS={s['STATUS']}; legacy closure {power_residual:.9g} W; "
              f"PHEAT−solver {float(s['PHEAT']) - point.P_e_w - point.P_i_w:.9g} W; "
              f"WFAST−solver {wfast_difference}; integrated CUBM−IBM {current_residual:.9g} A", flush=True)
        return table

    def test_six_presets_against_web_presets(self):
        self.assertEqual(PRESSURE_MODELS, self.writer["FAST_PRESSURE_PITCH2"])
        for name, web_name in MACHINES:
            with self.subTest(preset=name):
                model = desktop_model(ROOT / "hi_fns_app.py", name)
                other = web_model(self.reference, web_name)
                point, other_point = model.operating_point(), other.operating_point()
                self.assertTrue(point.feasible and other_point.feasible)
                self.compare(name, model, point, model.current_drive(point), other, other_point, NBIOutOptions())

    def test_custom_profiles_flat_and_infeasible(self):
        model = desktop_model(ROOT / "hi_fns_app.py", "TCV")
        other = web_model(self.reference, "TCV")
        configure_custom(model)
        configure_custom(other)
        point, other_point = model.operating_point(), other.operating_point()
        self.assertTrue(point.feasible and other_point.feasible)
        self.assertGreater(point.P_delayed_loss_w, 0)
        current = model.current_drive(point)
        for options in (NBIOutOptions(37), NBIOutOptions(5, "Isotropic"), NBIOutOptions(109, "Anisotropic (parallel)")):
            with self.subTest(options=options):
                s, _, profiles = self.compare(f"Custom {options.pressure} ({options.na1})", model, point,
                                               current, other, other_point, options)
                self.assertGreater(np.max(profiles["SNIBM2"]), 0)
                self.assertGreater(np.max(profiles["SNIBM3"]), 0)
                np.testing.assert_array_equal(profiles["SNIBM1"], 0)
                self.assertLess(float(s["PLOSS"]), float(s["PION"]))
                self.assertNotEqual(float(s["TORQ"]), point.torque_total_Nm)
                print(f"  TORQ−solver: {float(s['TORQ']) - point.torque_total_Nm:.9g} N m", flush=True)

        for case in (model, other):
            case.beams[1].species = "H"
        hydrogen, web_hydrogen = model.operating_point(), other.operating_point()
        _, _, profiles = self.compare("Custom H/D injection", model, hydrogen, model.current_drive(hydrogen),
                                      other, web_hydrogen, NBIOutOptions())
        self.assertGreater(np.max(profiles["SNIBM1"]), 0)
        self.assertGreater(np.max(profiles["SNIBM2"]), 0)
        np.testing.assert_array_equal(profiles["SNIBM3"], 0)

        for case in (model, other):
            case.plasma.profile_averaging = False
        flat, other_flat = model.operating_point(), other.operating_point()
        flat_current = model.current_drive(flat)
        self.assertIsNotNone(flat_current)
        s, _, _ = self.compare("Custom flat", model, flat, flat_current, other, other_flat, NBIOutOptions())
        self.assertEqual(int(s["STATUS"]), -3)

        model = desktop_model(ROOT / "hi_fns_app.py", "PONTE")
        other = web_model(self.reference, "PONTE")
        point = model.operating_point(n_e=1e19)
        other_point = other.operating_point(n_e=1e19)
        self.assertFalse(point.feasible or other_point.feasible)
        s, _, _ = self.compare("PONTE infeasible", model, point, None, other, other_point, NBIOutOptions())
        self.assertEqual(int(s["STATUS"]), -3)

    def test_options_masked_current_and_atomic_failure(self):
        for value in (4, 1001, 5.5, True):
            with self.assertRaises(ValueError):
                NBIOutOptions(value)
        with self.assertRaises(ValueError):
            NBIOutOptions(100, "Unknown")
        model = desktop_model(ROOT / "hi_fns_app.py", "TCV")
        point = model.operating_point()
        current = replace(model.current_drive(point), I_nb_A=float("inf"))
        science = from_hotjass(model, point, current=current)
        self.assertIsNone(science.quantities["current.nbi"].values)
        options = NBIOutOptions()
        with patch.object(model, "current_drive", return_value=current):
            expected = self.writer["_nbi_out_text"](point, model, options.na1, None).encode("ascii")
        with TemporaryDirectory() as directory:
            path = Path(directory) / "test.dat"
            export_nbi_out(model, point, science, path, current=current, options=options)
            self.assertEqual(path.read_bytes(), expected)
            with patch("scientific_results_export.os.replace", side_effect=OSError("simulated failure")):
                with self.assertRaisesRegex(OSError, "simulated failure"):
                    export_nbi_out(model, point, science, path, current=current, options=options)
            self.assertEqual(list(path.parent.iterdir()), [path])
            self.assertEqual(path.read_bytes(), expected)
        with self.assertRaisesRegex(ValueError, "same solved point"):
            nbi_out_text(model, point, science, current=None, options=options)
        without_current = from_hotjass(model, point)
        with self.assertRaisesRegex(ValueError, "requires the cached current"):
            nbi_out_text(model, point, without_current, current=None, options=options)
