"""TRANSP CDF import, signed remapping and fixed-background cache checks."""

import copy
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from netCDF4 import Dataset
import numpy as np

from rotation_case import read_case, validate_case
from rotation_nubeam import import_nubeam, main
from rotation_torque_cache import compare_superposition, make_cache, scale_case
from rotation_transport import solve_rotation


FIXTURE = Path(__file__).with_name("examples") / "rotation-synthetic-case-v1.json"
SHELL_VOLUME = np.array([2.0, 3.0])
CO_PER_MW = np.array([2.0, -1.0])
COUNTER_PER_MW = np.array([-0.5, -0.5])


def write_cdf(path, powers, perturbation=0.0):
    """Use TRANSP variable names with invented values and independent time grids."""
    with Dataset(path, "w", format="NETCDF3_CLASSIC") as dataset:
        for name, count in (("t_profile", 2), ("t_power", 3), ("X", 2)):
            dataset.createDimension(name, count)

        def quantity(name, units, dims, data):
            var = dataset.createVariable(name, "f4" if name.startswith("TIME") else "f8", dims)
            var.units = units
            var[:] = data

        quantity("TIME3", "SECONDS", ("t_profile",), [0, 0.06])
        quantity("TIME", "seconds", ("t_power",), [0, 0.02, 0.06])
        quantity("DVOL", "CM**3", ("t_profile", "X"), [SHELL_VOLUME * 1e6] * 2)
        for number, (power, kernel) in enumerate(zip(powers, (CO_PER_MW, COUNTER_PER_MW)), start=1):
            torque = power * kernel
            if number == 2:
                torque = torque + np.array([perturbation, 0.0])
            density = -torque / (SHELL_VOLUME * 1e6)
            # Reverse the profile dimensions on purpose.
            data = np.column_stack((density, density))
            suffix = f"{number:02d}"
            quantity(f"PINJ{suffix}", "WATTS", ("t_power",), [power * 1e6] * 3)
            for name, fraction in (("TQCOL", 0.25), ("TQJB", 0.5), ("TQTH", 0.25), ("TQTOT", 1.0)):
                quantity(name + suffix, "Nt-M/CM3", ("X", "t_profile"), fraction * data)


class RotationNubeamTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)
        self.template = read_case(FIXTURE)
        self.mapping = {
            "format": "hi-fns-nubeam-map",
            "schema_version": 1,
            "run_id": "invented",
            "equilibrium_id": self.template["equilibrium"]["id"],
            "beam_configuration_id": "synthetic-fixed-beams",
            "sign_to_co_current": -1,
            "source_psi_n_edges": [0.0, 0.5, 1.0],
            "beam_numbers": {"nbi1": 1, "nbi2": 2},
        }

    def import_case(self, name, powers, perturbation=0.0):
        case = copy.deepcopy(self.template)
        case["case_id"] = name
        case["samples"] = [case["samples"][1]]
        # Include multiple energy components in the template. The CDF has one measured
        # torque per beamline, so these become a single source without an energy label.
        component = copy.deepcopy(case["beam_components"][0])
        component.update(id="nbi1.half", energy_keV=34.0)
        case["beam_components"].append(component)
        sample_sources = case["samples"][0]["beam_sources"]
        sample_sources["nbi1.half"] = copy.deepcopy(sample_sources["nbi1.full"])
        path = self.directory / f"{name}.CDF"
        write_cdf(path, powers, perturbation=perturbation)
        return import_nubeam(case, path, self.mapping)

    def test_import_preserves_signed_shell_integrals_and_channel_budget(self):
        case, report = self.import_case("simultaneous", (1.0, 1.0))
        validate_case(case)
        self.assertEqual(len(case["beam_components"]), 2)
        for component in case["beam_components"]:
            self.assertEqual(component["source_scope"], "beamline_total")
            self.assertNotIn("energy_keV", component)
        sources = case["samples"][0]["beam_sources"]
        self.assertEqual(sources["nbi1.total"]["injected_power_MW"], 1.0)
        np.testing.assert_allclose(sources["nbi1.total"]["thermal_torque_Nm"], [1, 0.72, -0.72])
        np.testing.assert_allclose(sources["nbi2.total"]["thermal_torque_Nm"], [-0.25, -0.39, -0.36])
        for beam in report["beams"].values():
            self.assertLess(beam["max_native_channel_closure_error_Nm"], 1e-14)
            for residual in beam["remap_integral_residual_Nm"].values():
                np.testing.assert_allclose(residual, 0.0, atol=1e-14)
        result = solve_rotation(case)
        self.assertEqual(result["mode"], "steady")
        self.assertAlmostEqual(result["samples"][0]["total_thermal_torque_Nm"], 0.0, places=14)
        self.assertGreater(max(abs(value) for value in result["samples"][0]["omega_rad_s"]), 1.0)

    def test_uses_separate_time_axes_and_honours_exact_power_step(self):
        path = self.directory / "power-step.CDF"
        write_cdf(path, (1.0, 1.0))
        with Dataset(path, "r+") as dataset:
            dataset["PINJ01"][:] = [0.0, 1e6, 2e6]
            for name in ("TQTOT01", "TQCOL01", "TQJB01", "TQTH01"):
                dataset[name][:, 0] = 0.0
        held, _ = import_nubeam(self.template, path, self.mapping)
        self.assertEqual([s["beam_sources"]["nbi1.total"]["injected_power_MW"] for s in held["samples"]],
                         [0.0, 1.0, 1.0, 2.0])
        np.testing.assert_allclose(held["samples"][1]["beam_sources"]["nbi1.total"]["thermal_torque_Nm"], 0)
        self.template["torque_interpolation"] = "linear"
        linear, _ = import_nubeam(self.template, path, self.mapping)
        np.testing.assert_allclose(linear["samples"][1]["beam_sources"]["nbi1.total"]["thermal_torque_Nm"],
                                   np.array([1.0, 0.72, -0.72]) / 3, rtol=1e-7)

    def test_audits_channel_discrepancy_and_rejects_bad_sign_and_time(self):
        path = self.directory / "broken.CDF"
        write_cdf(path, (1.0, 1.0))
        changed = dict(self.mapping, sign_to_co_current=0)
        with self.assertRaisesRegex(ValueError, "sign_to_co_current"):
            import_nubeam(self.template, path, changed)
        with Dataset(path, "r+") as dataset:
            dataset["TQTOT01"][0, 0] *= 2
        imported, audit = import_nubeam(self.template, path, self.mapping)
        self.assertAlmostEqual(audit["beams"]["nbi1"]["max_native_channel_closure_error_Nm"], 2.0)
        self.assertAlmostEqual(sum(imported["samples"][0]["beam_sources"]["nbi1.total"]["thermal_torque_Nm"]), 3.0)
        self.template["samples"][-1]["time_s"] = 0.1
        with self.assertRaisesRegex(ValueError, "outside the TRANSP output window"):
            import_nubeam(self.template, path, self.mapping)

    def test_cache_matches_independent_simultaneous_fixture_and_measures_discrepancy(self):
        co, _ = self.import_case("co", (2.0, 0.0))
        counter, _ = self.import_case("counter", (0.0, 4.0))
        simultaneous, _ = self.import_case("simultaneous", (1.0, 1.0))
        cache = json.loads(json.dumps(make_cache([co, counter])))
        report = compare_superposition(cache, simultaneous)
        self.assertAlmostEqual(report["shell_l1_error_Nm"], 0.0, places=14)
        self.assertAlmostEqual(report["observed_cumulative_torque_Nm"][-1], 0.0, places=14)
        modified, _ = self.import_case("simultaneous-perturbed", (1.0, 1.0), perturbation=0.2)
        discrepancy = compare_superposition(cache, modified)
        self.assertAlmostEqual(discrepancy["signed_net_error_Nm"], -0.2)
        self.assertAlmostEqual(discrepancy["shell_l1_error_Nm"], 0.2)
        self.assertGreater(discrepancy["relative_shell_l1_error"], 0.0)
        scaled = scale_case(cache, simultaneous, power_overrides={"nbi2": 2.0})
        self.assertAlmostEqual(solve_rotation(scaled)["samples"][0]["total_thermal_torque_Nm"], -1.0)

    def test_cache_rejects_changed_background_and_unpowered_torque(self):
        co, _ = self.import_case("co", (2.0, 0.0))
        counter, _ = self.import_case("counter", (0.0, 2.0))
        cache = make_cache([co, counter])
        changed = copy.deepcopy(co)
        changed["samples"][0]["background"]["ion_temperature_keV"][0] *= 2
        with self.assertRaisesRegex(ValueError, "background or beam configuration"):
            scale_case(cache, changed)
        co["samples"][0]["beam_sources"]["nbi2.total"]["thermal_torque_Nm"][0] = 0.1
        with self.assertRaisesRegex(ValueError, "unpowered beamline"):
            make_cache([co, counter])

    def test_cli_writes_an_import_and_prints_audit_record(self):
        source = self.directory / "sample.CDF"
        template = self.directory / "template.json"
        mapping = self.directory / "map.json"
        result = self.directory / "result.json"
        template.write_text(json.dumps(self.template), encoding="utf-8")
        mapping.write_text(json.dumps(self.mapping), encoding="utf-8")
        write_cdf(source, (1.0, 0.0))
        args = ["rotation_nubeam", "import", *map(str, (template, source, mapping, result))]
        with patch("sys.argv", args), redirect_stdout(io.StringIO()) as audit:
            self.assertEqual(main(), 0)
        self.assertEqual(json.loads(audit.getvalue())["format"], "hi-fns-nubeam-import-report")
        validate_case(read_case(result))
