"""Run the BeamPlasma reference orbit adapter on a profile-case result."""

import argparse
import json
from pathlib import Path
import sys

from scientific_results_export import atomic_output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--model", choices=("gc", "fo"), required=True)
    parser.add_argument("--duration-s", type=float, required=True)
    parser.add_argument("--bins", type=int, default=32)
    args = parser.parse_args()
    if args.input.resolve() == args.output.resolve():
        parser.error("Use a separate output file.")
    try:
        from beamplasma.orbits import evaluate_handoff

        source = json.loads(args.input.read_text(encoding="utf-8"))
        result = evaluate_handoff(source["feedback"], model=args.model,
                                  duration_s=args.duration_s, bins=args.bins)
        result.update(status="ok", case_id=source.get("case_id"))
    except (ImportError, OSError, KeyError, TypeError, ValueError) as error:
        result = {"format": "beamplasma-orbit-result", "schema_version": 1,
                  "status": "error", "error": {"code": "orbit_failed", "message": str(error)}}
    try:
        with atomic_output(args.output) as target:
            target.write((json.dumps(result, allow_nan=False, indent=2) + "\n").encode())
    except (OSError, ValueError) as error:
        print(json.dumps({"status": "error", "error": {"code": "output_failed", "message": str(error)}}),
              file=sys.stderr)
        return 2
    return 0 if result["status"] == "ok" else 2


if __name__ == "__main__":
    sys.exit(main())
