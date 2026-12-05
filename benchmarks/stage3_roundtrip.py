"""Use an exported current map as the spatial seed for a second profile case."""

import argparse
import json
from pathlib import Path
import tempfile

from profile_case import read_case, run_profile_case


def next_case(case, result):
    """Reuse the noninductive spatial shape at the original prescribed current."""
    current = result["feedback"]["current"]["map"]
    # This demonstration adopts only the shape of the reconstructed current.
    # match_total preserves the case's signed current magnitude as a constraint.
    return {
        **case, "case_id": f'{case["case_id"]}-next', "equilibrium": "prescribed_current_2d",
        "equilibrium_input": {
            "r_m": current["r_m"], "z_m": current["z_m"],
            "j_phi_A_m2": current["j_non_inductive_A_m2"], "normalization": "match_total",
            "pressure_Pa": result["feedback"]["pressure"]["map_total_scalar_Pa"],
            "lcfs": result["feedback"]["field"]["lcfs"], "grid_size": 65,
        },
        "plasma": {**case["plasma"],
                   "plasma_current": result["feedback"]["current"]["radial"]["I_p_A"],
                   "ip_sign": result["effective_inputs"]["plasma"]["ip_sign"]},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    args = parser.parse_args()
    case = json.loads(args.case.read_text(encoding="utf-8"))
    first = read_case(args.case)
    if first["status"] != "ok":
        raise SystemExit(first.get("error"))
    with tempfile.TemporaryDirectory() as folder:
        # Exercise the serialized interface rather than reusing a solver instance.
        output = Path(folder) / "first-result.json"
        output.write_text(json.dumps(first, allow_nan=False), encoding="utf-8")
        second = run_profile_case(next_case(case, json.loads(output.read_text(encoding="utf-8"))))
    if second["status"] != "ok":
        raise SystemExit(second.get("error"))
    print(json.dumps({"first": first["case_id"], "second": second["case_id"],
                      "signed_current_A": second["equilibrium_diagnostics"]["signed_current_A"],
                      "second_axis_m": second["feedback"]["field"]["axis_m"]}))


if __name__ == "__main__":
    main()
