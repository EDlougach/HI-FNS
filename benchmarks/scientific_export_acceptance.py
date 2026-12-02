"""Headless scientific JSON and CSV ZIP contract checks."""

import csv
from dataclasses import replace
from io import TextIOWrapper
from itertools import product
import json
import math
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

from benchmarks.scientific_results_acceptance import preset
from fast_ion_moments import FastIonMomentSettings, calculate_fast_ion_moments
from hotjass_results import from_hotjass
from particle_balance import ParticleBalanceSettings, calculate_particle_balance
from scientific_results import Quantity
from scientific_results_export import export_scientific_result, scientific_document


def strict_json(data):
    def invalid(value):
        raise AssertionError(f"Non-standard JSON token {value}")

    return json.loads(data, parse_constant=invalid)


def at(values, indices):
    for index in indices:
        if values is None:
            return None
        values = values[index]
    return values


class ScientificExportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        model = preset("TCV")
        model.plasma.delayed_loss_factor = 1.0
        model.beams[0].energy_fractions = (0, 0.6, 0.4)
        op = model.operating_point()
        scan = model.density_scan([op.ne0_m3])
        result = from_hotjass(model, op, current=model.current_drive(op), scan=scan, device="TCV")
        cls.precise = math.nextafter(1.0, math.inf)
        extras = {
            "test.precision": Quantity("test.precision", "1", cls.precise, "fixture", "direct"),
            "test.non_finite": Quantity("test.non_finite", "1", float("inf"), "fixture", "direct"),
            "test.missing": Quantity("test.missing", "1", None, "fixture", "unavailable",
                                     availability="unavailable", reason="No sample"),
            "test.partial": Quantity("test.partial", "1", (cls.precise, float("nan"), float("nan")), "fixture", "direct",
                                     ("component",), ("component",), availability="partial",
                                     sample_status=("available", "available", "not_computed")),
        }
        cls.result = replace(result, quantities={**result.quantities, **extras},
                             provenance={"non_finite_metadata": float("-inf")})

    def test_strict_json_round_trip(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "result.json"
            export_scientific_result(self.result, path, format="json", stale=True)
            data = strict_json(path.read_bytes())
        self.assertEqual(data, scientific_document(self.result, stale=True))
        self.assertTrue(data["export"]["inputs_stale"])
        self.assertEqual(data["export"]["non_finite_fields"][0]["path"],
                         ["result", "provenance", "non_finite_metadata"])
        r = data["result"]
        self.assertEqual(r["schema_version"], self.result.schema_version)
        self.assertEqual(r["effective_inputs"]["plasma"]["q0"], self.result.effective_inputs["plasma"]["q0"])
        self.assertEqual(r["grids"]["delayed_speed"]["shape"], [3, 121, 64])
        self.assertEqual(r["grids"]["delayed_speed"]["coordinates"][0]["values"][1][23][51],
                         self.result.grids["delayed_speed"].coordinates[0].values[1][23][51])
        self.assertEqual(r["grids"]["plasma_rho"]["measures"][0]["weights"][20],
                         self.result.grids["plasma_rho"].measures[0].weights[20])
        q = r["quantities"]
        self.assertEqual(q["test.precision"]["values"].hex(), self.precise.hex())
        self.assertIsNone(q["test.non_finite"]["values"])
        self.assertEqual(q["test.non_finite"]["availability"], "non_finite")
        self.assertTrue(q["test.non_finite"]["reason"])
        self.assertEqual(q["test.missing"]["reason"], "No sample")
        self.assertEqual(q["test.partial"]["sample_status"], ["available", "non_finite", "not_computed"])

    def test_csv_manifest_and_every_sample(self):
        expected = scientific_document(self.result)["result"]
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "result.zip"
            export_scientific_result(self.result, path, format="csv")
            with ZipFile(path) as archive:
                manifest = strict_json(archive.read("manifest.json"))
                self.assertEqual(manifest["csv_index_base"], 0)
                data = manifest["result"]
                self.assertEqual(data["grids"], expected["grids"])
                self.assertEqual(data["scan"]["grid"], expected["scan"]["grid"])
                self.assertEqual(data["scan"]["feasible"], expected["scan"]["feasible"])
                seen = set()
                for table in manifest["tables"]:
                    scope = table["scope"]
                    source = expected["quantities"] if scope == "point" else expected["scan"]["quantities"]
                    stored = data["quantities"] if scope == "point" else data["scan"]["quantities"]
                    with archive.open(table["file"]) as raw, TextIOWrapper(raw, encoding="utf-8", newline="") as stream:
                        reader = csv.DictReader(stream)
                        self.assertEqual(reader.fieldnames, table["columns"])
                        for key in table["quantity_ids"]:
                            self.assertNotIn((scope, key), seen)
                            seen.add((scope, key))
                            q = source[key]
                            meta = stored[key]
                            self.assertEqual(table["grid_ids"], q["grid_ids"])
                            self.assertEqual(table["dimensions"], q["dimensions"])
                            self.assertEqual(meta["has_sample_status"], q["sample_status"] is not None)
                            self.assertEqual({k: v for k, v in meta.items() if k not in ("shape", "has_sample_status")},
                                             {k: v for k, v in q.items() if k not in ("values", "sample_status")})
                            shape = meta["shape"]
                            if shape is None:
                                row = next(reader)
                                self.assertEqual((row["quantity_id"], row["row_kind"], row["sample_status"]),
                                                 (key, "unavailable", q["availability"]))
                                self.assertEqual(row["value_json"], "")
                                continue
                            for index in product(*(range(n) for n in shape)):
                                row = next(reader)
                                self.assertEqual((row["quantity_id"], row["row_kind"]), (key, "sample"))
                                self.assertEqual(tuple(int(row[f"index_{dim}"]) for dim in table["dimensions"]), index)
                                value = at(q["values"], index)
                                copied = strict_json(row["value_json"])
                                self.assertEqual(copied, value)
                                if isinstance(value, float):
                                    self.assertEqual(copied.hex(), value.hex())
                                self.assertEqual(strict_json(row["mask_json"]), at(q["sample_status"], index))
                                flag = at(q["sample_status"], index) or (
                                    "available" if value is not None else q["availability"])
                                self.assertEqual(row["sample_status"], flag)
                        self.assertIsNone(next(reader, None))
                self.assertEqual(seen, {("point", key) for key in expected["quantities"]}
                                 | {("scan", key) for key in expected["scan"]["quantities"]})

    def test_particle_extension_preserves_base_json_and_csv(self):
        for result in (self.result, from_hotjass(model := preset("PONTE"), model.operating_point(n_e=1e19))):
            balance = calculate_particle_balance(result, ParticleBalanceSettings(3.0, 320.0))
            base = scientific_document(result, stale=True)
            data = scientific_document(result, stale=True, particle_balance=balance)
            self.assertEqual({key: value for key, value in data.items() if key != "extensions"}, base)
            extension = data["extensions"]["particle_balance"]
            self.assertEqual(extension["settings"], {"confinement_multiplier": 3.0, "gas_temperature_K": 320.0})
            self.assertEqual(extension["quantities"]["species.D.external_demand"]["values"],
                             balance.species["D"]["external_demand"].values)
            with tempfile.TemporaryDirectory() as temp:
                path = Path(temp) / "particle.zip"
                export_scientific_result(result, path, format="csv", stale=True, particle_balance=balance)
                with ZipFile(path) as archive:
                    manifest = strict_json(archive.read("manifest.json"))
                    tables = [table for table in manifest["tables"] if table["scope"] == "particle_balance"]
                    self.assertTrue(tables)
                    meta = manifest["extensions"]["particle_balance"]["quantities"]
                    rows = {}
                    for table in tables:
                        with TextIOWrapper(archive.open(table["file"]), encoding="utf-8") as file:
                            rows.update((row["quantity_id"], row) for row in csv.DictReader(file))
                    self.assertEqual(rows.keys(), extension["quantities"].keys())
                    for key, row in rows.items():
                        expected = extension["quantities"][key]
                        self.assertEqual(json.loads(row["value_json"] or "null"), expected["values"])
                        self.assertEqual(row["sample_status"], expected["availability"])
                        self.assertEqual(meta[key]["reason"], expected["reason"])
                        self.assertEqual(meta[key]["unit"], expected["unit"])
        with self.assertRaisesRegex(ValueError, "same solved snapshot"):
            scientific_document(replace(result), particle_balance=balance)

    def test_fast_ion_extension_keeps_grids_and_partial_samples(self):
        science = self.result
        fast = calculate_fast_ion_moments(science, FastIonMomentSettings("birth_pitch_scattering"))
        particle = calculate_particle_balance(science)
        plain = scientific_document(science, particle_balance=particle, stale=True)
        data = scientific_document(science, fast_ions=fast, particle_balance=particle, stale=True)
        ext = data["extensions"].pop("fast_ion_moments")
        self.assertEqual(data, plain)
        self.assertEqual(ext["version"], 1)
        self.assertEqual(ext["grids"]["deposition_rho"]["coordinates"][0]["values"],
                         list(science.grids["deposition_rho"].coordinates[0].values))
        key = "reconstructed.component.profile.mean_energy"
        q = ext["quantities"][key]
        self.assertEqual(q["grid_ids"], ["component", "deposition_rho"])
        self.assertEqual(q["availability"], "partial")
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "moments.zip"
            export_scientific_result(science, path, format="csv", stale=True, fast_ions=fast, particle_balance=particle)
            with ZipFile(path) as archive:
                manifest = strict_json(archive.read("manifest.json"))
                self.assertEqual(manifest["extensions"]["fast_ion_moments"]["numerical"], ext["numerical"])
                table = next(x for x in manifest["tables"] if x["scope"] == "fast_ion_moments" and key in x["quantity_ids"])
                with TextIOWrapper(archive.open(table["file"]), encoding="utf-8") as file:
                    rows = [row for row in csv.DictReader(file) if row["quantity_id"] == key]
                for row in rows:
                    j, r = int(row["index_component"]), int(row["index_deposition_rho"])
                    self.assertEqual(json.loads(row["value_json"]), q["values"][j][r])
                    self.assertEqual(row["sample_status"], q["sample_status"][j][r])
        with self.assertRaisesRegex(ValueError, "same solved snapshot"):
            scientific_document(replace(science), fast_ions=fast)

    def test_residence_spectra_exports_and_conservation(self):
        science = self.result
        fast = calculate_fast_ion_moments(science, retain_residence=True)
        args = dict(fast_ions=fast, spectrum_radius=25, stale=True)
        doc = scientific_document(science, **args)
        ext = doc["extensions"]["fast_ion_spectra"]
        self.assertEqual(ext["version"], 1)
        self.assertFalse(ext["includes_native_samples"])
        self.assertEqual(ext["locations"], {"volume": None, "local": 25})
        q = ext["quantities"]
        edges = ext["grids"]["energy_edge"]["coordinates"][0]["values"]
        self.assertTrue(all(e in edges for e in fast.residence.injection_energy_keV))
        for location, prefix in (("volume", "reconstructed.total."), ("local", "reconstructed.total.profile.")):
            for name, integrated, profile in (
                ("population", "population", "density"), ("stored_energy", "stored_energy", "energy_density"),
                ("pressure_parallel", "pressure_parallel_integral", "pressure_parallel"),
                ("pressure_perpendicular", "pressure_perpendicular_integral", "pressure_perpendicular"),
            ):
                expected = fast.quantities[prefix + (integrated if location == "volume" else profile)].values
                if location == "local":
                    expected = expected[25]
                values = q[f"{location}.total.{name}_bin"]["values"]
                self.assertTrue(math.isclose(math.fsum(values), expected, rel_tol=5e-14))
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "spectra.zip"
            export_scientific_result(science, path, format="csv", include_residence_samples=True, **args)
            with ZipFile(path) as archive:
                manifest = strict_json(archive.read("manifest.json"))
                self.assertTrue(manifest["extensions"]["fast_ion_spectra"]["includes_native_samples"])
                def find_rows(key):
                    table = next(x for x in manifest["tables"] if x["scope"] == "fast_ion_spectra"
                                 and key in x["quantity_ids"])
                    with TextIOWrapper(archive.open(table["file"]), encoding="utf-8") as file:
                        return [row for row in csv.DictReader(file) if row["quantity_id"] == key]
                key = "local.total.population_bin"
                self.assertEqual([json.loads(r["value_json"]) for r in find_rows(key)], q[key]["values"])
                rows = find_rows("native_samples.energy_keV")
                self.assertEqual(len(rows), fast.residence.energy_keV.size)
                j, r, k = (int(rows[-1][f"index_{axis}"]) for axis in
                           ("component", "deposition_rho", "residence_sample"))
                self.assertEqual(json.loads(rows[-1]["value_json"]), fast.residence.energy_keV[j, r, k])
            path = Path(temp) / "spectra.json"
            export_scientific_result(science, path, format="json", include_residence_samples=True, **args)
            native = strict_json(path.read_bytes())["extensions"]["fast_ion_spectra"]["quantities"]
            self.assertEqual(native["native_samples.survival"]["values"], fast.residence.survival.tolist())

    def test_failed_write_preserves_existing_destination(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "result.json"
            path.write_text("original", encoding="utf-8")
            with patch("scientific_results_export.os.replace", side_effect=OSError("test failure")):
                with self.assertRaisesRegex(OSError, "test failure"):
                    export_scientific_result(self.result, path, format="json")
            self.assertEqual(path.read_text(encoding="utf-8"), "original")
            self.assertEqual(list(Path(work).iterdir()), [path])


if __name__ == "__main__":
    unittest.main(verbosity=2)
