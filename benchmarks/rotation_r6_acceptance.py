"""Torque-conserving GACODE handoff and sparse three-closure decision checks."""

from contextlib import redirect_stdout
import copy
import io
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from netCDF4 import Dataset
import numpy as np

from benchmarks.rotation_r4_acceptance import write_mmm_cdf
from benchmarks.rotation_r5_acceptance import synthetic_study
from rotation_case import read_case
from rotation_gacode import profiles, scalar
from rotation_scan import load_reference
from rotation_tgyro import assess, compare_point, main, make_deck, plan_checks
from rotation_transport import solve_rotation


def _profile(name, values):
    return f"# {name}\n" + "".join(f"{i} {value:.14E}\n" for i, value in enumerate(values, 1))


def template_for(case):
    edges = np.asarray(case["equilibrium"]["psi_n_edges"])
    centres = (edges[:-1] + edges[1:]) / 2
    psi = np.unique(np.r_[edges, centres, 0.06, 0.91])
    volume = np.interp(psi, edges, np.r_[0, np.cumsum(case["equilibrium"]["shell_volume_m3"])])
    sample = case["samples"][0]
    background = sample["background"]
    template = f"# nexp\n{len(psi)}\n# profile comment\n"
    template += _profile("polflux | Wb/radian", -0.07 * psi)
    template += _profile("w0 | rad/s", np.full(len(psi), -sample["edge_omega_rad_s"]))
    for label, key, scale in (("ne", "electron_density_m3", 1e-19),
                              ("te", "electron_temperature_keV", 1),
                              ("ti", "ion_temperature_keV", 1)):
        template += _profile(label, scale * np.interp(psi, centres, background[key]))
    template += "# type\n[therm]\n# mass\n2.0\n"
    density = np.interp(psi, centres, background["thermal_ion_mass_density_kg_m3"]) / (2 * 1.66053906660e-8)
    template += _profile("ni | 1/m^3", density)
    template += _profile("qmom | Nm", np.zeros(len(psi)))
    return template, {
        "format": "hi-fns-tgyro-deck-map", "schema_version": 1,
        "equilibrium_id": case["equilibrium"]["id"],
        "volume_m3": volume.tolist(),
        "volume_evidence": "Analytic synthetic volume on test mesh",
        "torque_sign_to_co_current": -1,
        "omega_sign_to_co_current": -1,
        "main_ion_column": 1,
        "relative_geometry_tolerance": 1e-10,
        "relative_background_tolerance": 1e-10,
        "edge_tolerance_rad_s": 1e-8,
    }


def evidence_for(audit):
    return {
        "format": "hi-fns-tgyro-run-evidence", "schema_version": 1,
        "deck_sha256": audit["deck_sha256"],
        "gacode_revision": "synthetic fixture",
        "settings_provenance": "Controlled numerical example, no TGYRO run",
        "turbulence_model": "TGLF",
        "neoclassical_model": "NEO",
        "solved_psi_n_range": [0.0, 1.0],
        "final_residual": 1e-6,
        "residual_tolerance": 1e-4,
    }


def mmm_for(path, case):
    fixture = copy.deepcopy(case)
    for beam in fixture["beam_components"]:
        key = beam["id"]
        beam["id"] = beam["beamline_id"] + ".full"
        beam["source_scope"] = "energy_component"
        beam["energy_keV"] = 68
        fixture["samples"][0]["beam_sources"][beam["id"]] = fixture["samples"][0]["beam_sources"].pop(key)
    manifest = write_mmm_cdf(path, fixture)
    omega = solve_rotation(case)["samples"][0]["omega_rad_s"]
    with Dataset(path, "r+") as data:
        data["OMEGA"][:, 0] = omega
    return manifest


def synthetic_plan(folder):
    study, _ = synthetic_study(folder)
    return study, plan_checks(study, folder)


class RotationTgyroTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)
        self.study, self.plan = synthetic_plan(self.folder)

    def test_selects_few_high_value_candidates(self):
        first = self.plan["points"][0]
        self.assertIn("native_preferred_split", first["reasons"])
        self.assertEqual(self.plan["preferred_id"], first["id"])
        reasons = {reason for row in self.plan["points"] for reason in row["reasons"]}
        self.assertIn("zero_integrated_torque", reasons)
        self.assertIn("strongest_sampled_shear", reasons)
        self.assertIn("external_profile_disagreement", reasons)
        self.assertLessEqual(len(self.plan["points"]), 6)

    def test_gacode_nodal_integration_keeps_positive_and_negative_local_torque(self):
        point = next(row for row in self.plan["points"] if "zero_integrated_torque" in row["reasons"])
        template, mapping = template_for(point["common_case"])
        deck, audit = make_deck(self.plan, point["id"], template, mapping)
        qmom = scalar(profiles(deck, ("qmom",)), "qmom")
        self.assertEqual(audit["deck_sha256"], hashlib.sha256(deck.encode()).hexdigest())
        integral = -np.r_[0.0, np.cumsum((qmom[1:] + qmom[:-1]) * np.diff(mapping["volume_m3"]) / 2)]
        np.testing.assert_allclose(integral, audit["cumulative_torque_Nm"], atol=1e-13)
        self.assertAlmostEqual(integral[-1], 0.0, places=12)
        self.assertGreater(max(abs(integral)), 0.1)
        self.assertEqual(deck.count("# qmom"), 1)
        self.assertIn("# profile comment", deck)
        changed = dict(mapping, equilibrium_id="different")
        with self.assertRaisesRegex(ValueError, "common equilibrium"):
            make_deck(self.plan, point["id"], template, changed)

    def _comparison(self, point, fail=False, include_mmm=True):
        case = point["common_case"]
        template, mapping = template_for(case)
        deck, audit = make_deck(self.plan, point["id"], template, mapping)
        data = profiles(deck, ("polflux", "w0"))
        flux = scalar(data, "polflux")
        psi = flux / flux[-1]
        native = solve_rotation(case)
        values = np.interp(psi, native["psi_n_centres"], native["samples"][0]["omega_rad_s"])
        if fail:
            values[:] = 2e6
        values[-1] = case["samples"][0]["edge_omega_rad_s"]
        start, stop = deck.index("# w0"), deck.index("# ne\n")
        output = deck[:start] + _profile("w0 | rad/s", -values) + deck[stop:]
        kwargs = {}
        if include_mmm:
            path = self.folder / "mmm.CDF"
            kwargs = {"mmm_cdf": path, "mmm_map": mmm_for(path, case)}
        return compare_point(self.plan, point["id"], audit, output, evidence_for(audit), **kwargs)

    def test_three_closure_assessment_can_change_split_among_tested_points(self):
        nominal = self.plan["points"][0]
        alternative = next(point for point in self.plan["points"] if "external_profile_disagreement" in point["reasons"])
        report = self._comparison(nominal, fail=True)
        self.assertTrue(report["models"]["native"]["targets_met"])
        self.assertTrue(report["models"]["mmm"]["targets_met"])
        self.assertFalse(report["models"]["tgyro"]["targets_met"])
        self.assertEqual(assess(self.plan, [report])["third_model_effect_at_preferred"], "rejects_preferred_split")
        accepted = self._comparison(alternative)
        assessment = assess(self.plan, [report, accepted])
        self.assertEqual(assessment["state"], "alternative_sampled_split")
        self.assertEqual(assessment["selected_id"], alternative["id"])
        path = self.folder / "r6-reference.json"
        path.write_text(json.dumps(accepted))
        self.assertEqual(load_reference(path)["kind"], "tgyro_tglf_neo")

    def test_without_mmm_three_model_decision_is_incomplete(self):
        point = self.plan["points"][0]
        report = self._comparison(point, include_mmm=False)
        self.assertIsNone(report["mmm_audit"])
        self.assertEqual(assess(self.plan, [report])["state"], "await_preferred_three_model_comparison")

    def test_output_must_keep_torque_and_use_converged_common_boundary(self):
        point = self.plan["points"][0]
        template, mapping = template_for(point["common_case"])
        deck, audit = make_deck(self.plan, point["id"], template, mapping)
        evidence = evidence_for(audit)
        with self.assertRaisesRegex(ValueError, "changed the prepared flux grid or qmom"):
            compare_point(self.plan, point["id"], audit, template, evidence)
        with self.assertRaisesRegex(ValueError, "converged solve"):
            compare_point(self.plan, point["id"], audit, deck, dict(evidence, final_residual=1))
        with self.assertRaisesRegex(ValueError, "common case"):
            compare_point(self.plan, point["id"], audit, deck, dict(evidence, solved_psi_n_range=[0, 0.8]))

    def test_cli_plan_deck_compare_and_assess(self):
        study = self.folder / "study.json"
        plan = self.folder / "plan.json"
        study.write_text(json.dumps(self.study))
        with patch("sys.argv", ["rotation_tgyro", "plan", str(study), str(plan)]):
            self.assertEqual(main(), 0)
        saved_plan = read_case(plan)
        self.assertEqual(saved_plan["format"], self.plan["format"])
        point = saved_plan["points"][0]
        case = point["common_case"]

        def file(name, payload):
            path = self.folder / name
            path.write_text(payload if isinstance(payload, str) else json.dumps(payload))
            return str(path)

        def cli(*args):
            output = io.StringIO()
            with patch("sys.argv", ["rotation_tgyro", *map(str, args)]), redirect_stdout(output):
                self.assertEqual(main(), 0)
            return output.getvalue()

        template, mapping = template_for(case)
        deck = self.folder / "input.gacode"
        audit = json.loads(cli("deck", plan, point["id"], file("template", template),
                               file("map.json", mapping), deck))
        deck_text = deck.read_text()
        psi = np.asarray(audit["psi_n"])
        native = solve_rotation(case)
        omega = np.interp(psi, native["psi_n_centres"], native["samples"][0]["omega_rad_s"])
        omega[-1] = case["samples"][0]["edge_omega_rad_s"]
        start, stop = deck_text.index("# w0"), deck_text.index("# ne\n")
        evolved = deck_text[:start] + _profile("w0 | rad/s", -omega) + deck_text[stop:]
        cdf = self.folder / "mmm.CDF"
        comparison = self.folder / "comparison.json"
        cli("compare", plan, point["id"], file("audit.json", audit), file("input.gacode.new", evolved),
            file("evidence.json", evidence_for(audit)), comparison,
            "--mmm-cdf", cdf, "--mmm-map", file("mmm-map.json", mmm_for(cdf, case)))
        self.assertEqual(load_reference(comparison)["kind"], "tgyro_tglf_neo")
        assessment = self.folder / "assessment.json"
        cli("assess", plan, comparison, assessment)
        self.assertEqual(read_case(assessment)["selected_id"], point["id"])
