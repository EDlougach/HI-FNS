"""Extract raw FAIR-MAST rotation benchmark signals while preserving archive conventions."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

from scientific_results_export import atomic_output


SHOTS = (24600, 22543)
LICENSE = "https://creativecommons.org/licenses/by-sa/4.0/"
SIGNALS = {
    "act": ("majorradius", "ss_velocity", "ss_velocity_error", "sw_velocity", "sw_velocity_error"),
    "efm": ("profile_r", "psir", "psi_axis", "psi_boundary"),
    "amc": ("plasma_current",),
}


def _signal(group, key, time_indices=None):
    item = group[key]
    labels = item.attrs["_ARRAY_DIMENSIONS"]
    data = np.asarray(item[:], dtype=float)
    if "time" in labels and time_indices is not None:
        data = np.take(data, time_indices, axis=labels.index("time"))
    values = np.where(np.isfinite(data), data, None).tolist()
    return dict(dimensions=labels, archive_units=item.attrs.get("units"), values=values)


def extract(shot, start, stop):
    import fsspec
    import zarr

    if shot not in SHOTS or not np.isfinite([start, stop]).all() or stop <= start:
        raise ValueError("Select one of the two benchmark shots and an increasing finite time window.")
    url = f"https://s3.echo.stfc.ac.uk/mast/level1/shots/{shot}.zarr"
    root = zarr.open_consolidated(fsspec.get_mapper(url), mode="r")
    if root.attrs.get("shot_id") != shot:
        raise ValueError("The archive does not identify the requested shot.")
    result = {
        "format": "hi-fns-raw-mast-rotation-inputs",
        "schema_version": 1,
        "shot_id": shot,
        "dataset_uuid": root.attrs.get("dataset_uuid"),
        "archive": url,
        "attribution": "UKAEA FAIR-MAST Data Catalog",
        "catalog": "https://ukaea.github.io/fair-mast/",
        "license": LICENSE,
        "window_s": [start, stop],
        "groups": {},
    }
    for name, keys in SIGNALS.items():
        group = root[name]
        times = group["time"][:]
        indices = np.flatnonzero((times >= start) & (times <= stop))
        if not len(indices):
            raise ValueError(f"No {name} samples in the selected window.")
        result["groups"][name] = {
            key: _signal(group, key, indices) for key in ("time", *keys)
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shot", type=int, choices=SHOTS)
    parser.add_argument("output", type=Path)
    parser.add_argument("--start-s", type=float, default=0.18)
    parser.add_argument("--stop-s", type=float, default=0.32)
    args = parser.parse_args()
    try:
        payload = json.dumps(extract(args.shot, args.start_s, args.stop_s), allow_nan=False, indent=2)
        with atomic_output(args.output) as target:
            target.write((payload + "\n").encode())
    except (OSError, ValueError, ModuleNotFoundError, KeyError) as error:
        print(error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
