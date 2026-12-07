"""Validate the rotation R0 exchange contract without solving rotation."""

import argparse
from pathlib import Path
import sys

from jsonschema.exceptions import ValidationError

from rotation_case import read_case, validate_case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    args = parser.parse_args()
    try:
        case = read_case(args.case)
        validate_case(case)
    except ValidationError as error:
        print(f"{error.json_path}: {error.message}", file=sys.stderr)
        return 2
    except (OSError, ValueError) as error:
        print(error, file=sys.stderr)
        return 2
    print(f"Valid rotation case v1: {case['case_id']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
