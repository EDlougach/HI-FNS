"""Lossless scientific result value exports, independent of Tk and hotjass."""

import csv
from collections.abc import Mapping
from contextlib import contextmanager
from dataclasses import fields, is_dataclass
from io import TextIOWrapper
from itertools import product
import json
import math
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZIP_DEFLATED, ZipFile

from scientific_results import Quantity, ScientificResult


FORMAT = "HI-FNS scientific result"


def _samples(values, status):
    """Preserve existing sample statuses and annotate raw non-finite numbers."""
    if isinstance(values, (tuple, list)):
        if status is not None and (not isinstance(status, (tuple, list)) or len(status) != len(values)):
            raise ValueError("Sample status shape does not match values")
        default = (None,) * len(values)
        rows = [_samples(value, flag) for value, flag in zip(values, default if status is None else status)]
        flags = [flag for _, flag, _ in rows]
        return ([value for value, _, _ in rows], None if all(flag is None for flag in flags) else flags,
                any(changed for _, _, changed in rows))
    if isinstance(values, float) and not math.isfinite(values):
        flag = "non_finite" if status in (None, "available") else status
        return None, flag, True
    return values, status, False


def _leaves(values):
    if isinstance(values, list):
        for item in values:
            yield from _leaves(item)
    else:
        yield values


def _record(value, path, non_finite):
    if isinstance(value, Quantity):
        values, status, replaced = _samples(value.values, value.sample_status)
        info = {f.name: _record(getattr(value, f.name), (*path, f.name), non_finite)
                for f in fields(value) if f.name not in ("values", "sample_status")}
        info.update(values=values, sample_status=status)
        # An adapted missing quantity already carries its backend status and reason.
        # Also handle non-finite payloads from other ScientificResult producers.
        if replaced:
            if info["availability"] in ("available", "partial"):
                info["availability"] = "partial" if any(v is not None for v in _leaves(values)) else "non_finite"
            note = "Non-finite numerical values were encoded as null."
            info["reason"] = f"{info['reason']} {note}" if info["reason"] else note
        return info
    if is_dataclass(value):
        return {f.name: _record(getattr(value, f.name), (*path, f.name), non_finite) for f in fields(value)}
    if isinstance(value, Mapping):
        return {key: _record(item, (*path, key), non_finite) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [_record(item, (*path, index), non_finite) for index, item in enumerate(value)]
    if isinstance(value, float) and not math.isfinite(value):
        non_finite.append({"path": list(path), "status": "non_finite",
                           "reason": "Non-finite numerical value encoded as null."})
        return None
    return value


def scientific_document(result: ScientificResult, *, stale: bool = False, particle_balance=None, fast_ions=None):
    """Build the strict-JSON scientific document from one solved snapshot."""
    non_finite = []
    data = _record(result, ("result",), non_finite)
    document = {"format": FORMAT, "export": {"inputs_stale": stale, "non_finite_fields": non_finite}, "result": data}
    if particle_balance is not None:
        if particle_balance.snapshot is not result:
            raise ValueError("Particle balance and scientific results must use the same solved snapshot.")
        balance = particle_balance
        quantities = {"effective_confinement_time": balance.confinement_time}
        for scope, rows in (("species", balance.species), ("beamline", balance.beamlines),
                            ("component", balance.components), ("reaction", balance.reactions)):
            quantities.update({f"{scope}.{entity}.{key}": quantity for entity, row in rows.items()
                               for key, quantity in row.items()})
        extension = {
            "version": 1,
            "settings": balance.settings,
            "assumptions": {
                "inventory": "Fixed solved thermal H/D/T inventory",
                "confinement": "Effective particle confinement includes recycling",
                "fusion_products": "Production reported separately; retention is unspecified",
                "gas_equivalent": "Ideal diatomic gas; effective net exhaust and additional removal "
                                  "give no estimate of actual pump throughput",
            },
            "quantities": quantities,
        }
        document["extensions"] = {"particle_balance": _record(
            extension, ("extensions", "particle_balance"), non_finite)}
    if fast_ions is not None:
        if fast_ions.snapshot is not result:
            raise ValueError("Fast-ion moments and scientific results must use the same solved snapshot.")
        grid_ids = ("component", "beamline", "deposition_rho", "plasma_rho", "delayed_speed")
        extension = {
            "version": 1, "settings": fast_ions.settings, "assumptions": fast_ions.assumptions,
            "numerical": fast_ions.numerical, "quantities": fast_ions.quantities,
            "grids": {key: fast_ions.grids[key] for key in grid_ids if key in fast_ions.grids},
        }
        document.setdefault("extensions", {})["fast_ion_moments"] = _record(
            extension, ("extensions", "fast_ion_moments"), non_finite)
    return document


def _shape(values, depth):
    if depth == 0:
        if isinstance(values, list):
            raise ValueError("Values have more axes than their declared dimensions")
        return ()
    if not isinstance(values, list):
        raise ValueError("Values have fewer axes than their declared dimensions")
    if not values:
        return (0,) + (0,) * (depth - 1)
    inner = _shape(values[0], depth - 1)
    if any(_shape(row, depth - 1) != inner for row in values[1:]):
        raise ValueError("Expected a rectangular array")
    return (len(values), *inner)


def _at(values, indices):
    for index in indices:
        if values is None:
            return None
        values = values[index]
    return values


def _table_rows(quantities):
    for key, values, statuses, shape, state, dimensions in quantities:
        if shape is None:
            yield key, "unavailable", *("" for _ in dimensions), "", state, ""
            continue
        for indices in product(*(range(n) for n in shape)):
            value = _at(values, indices)
            mask = _at(statuses, indices)
            flag = mask
            if flag is None:
                flag = "available" if value is not None else state if state != "partial" else "unavailable"
            # Explicit JSON spelling distinguishes empty text, null and booleans.
            yield (key, "sample", *indices, json.dumps(value, ensure_ascii=False, allow_nan=False), flag,
                   json.dumps(mask, ensure_ascii=False, allow_nan=False))


def _csv_archive(document, file):
    """Write length- and grid-specific tables with a manifest referencing each quantity."""
    result = document["result"]
    catalogues = [("point", result["quantities"])]
    if result["scan"] is not None:
        catalogues.append(("scan", result["scan"]["quantities"]))
    for scope, extension in document.get("extensions", {}).items():
        catalogues.append((scope, extension["quantities"]))
    groups = {}
    manifest_tables = []
    for scope, quantities in catalogues:
        for key, q in quantities.items():
            axes, dimensions = tuple(q["grid_ids"]), tuple(q["dimensions"])
            values, statuses = q.pop("values"), q.pop("sample_status")
            shape = None if values is None else _shape(values, len(dimensions))
            group = groups.setdefault((scope, axes, dimensions), [])
            q["shape"] = shape
            q["has_sample_status"] = statuses is not None
            group.append((key, values, statuses, shape, q["availability"], dimensions))

    with ZipFile(file, "w", compression=ZIP_DEFLATED) as archive:
        for sequence, ((scope, axes, dims), rows) in enumerate(groups.items(), 1):
            # Identifiers belong to the manifest. No user-supplied names enter member paths.
            kind = ("scalars" if not dims else "beamlines" if dims == ("beamline",)
                    else "components" if dims == ("component",) else "profiles" if len(dims) == 1
                    else "multidimensional")
            member = f"tables/{scope}-{kind}-{sequence:03d}.csv"
            headers = ("quantity_id", "row_kind", *(f"index_{axis}" for axis in dims),
                       "value_json", "sample_status", "mask_json")
            manifest_tables.append({"file": member, "scope": scope, "grid_ids": axes,
                                    "dimensions": dims, "columns": headers,
                                    "quantity_ids": [row[0] for row in rows]})
            with archive.open(member, "w") as stream, TextIOWrapper(stream, encoding="utf-8", newline="") as text:
                writer = csv.writer(text)
                writer.writerow(headers)
                writer.writerows(_table_rows(rows))
        document["tables"] = manifest_tables
        document["csv_layout_version"] = 1
        document["csv_index_base"] = 0
        archive.writestr("manifest.json", json.dumps(document, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


@contextmanager
def atomic_output(path):
    """Replace the target only after a complete export is written."""
    path = Path(path)
    temporary = None
    try:
        with NamedTemporaryFile(dir=path.parent, prefix=".hi-fns-export-", delete=False) as file:
            temporary = Path(file.name)
            yield file
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def export_scientific_result(result: ScientificResult, path, *, format: str, stale: bool = False,
                             particle_balance=None, fast_ions=None):
    """Write JSON or a CSV ZIP atomically, retaining any existing file on failure."""
    if format not in ("json", "csv"):
        raise ValueError(f"Unknown scientific export format: {format}")
    document = scientific_document(result, stale=stale, particle_balance=particle_balance, fast_ions=fast_ions)
    with atomic_output(path) as file:
        if format == "csv":
            _csv_archive(document, file)
        else:
            file.write((json.dumps(document, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8"))
