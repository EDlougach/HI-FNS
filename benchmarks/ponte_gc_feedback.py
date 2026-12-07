"""Feed a paired fitted-PONTE orbit batch through saved profiles and equilibrium fit."""

import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
from beamplasma.track_averaging import OrbitAverager

from beam_feedback import (load_profiles, operating_point_profiles, prepare_profiles, save_profiles,
                           solve_feedback_model, tracked_profiles)
from benchmarks.ponte_direct_gc import ENERGY_KEV, POWER_MW, _model_and_background
from benchmarks.ponte_nbi_coupling import RELAXATION, SMOOTHING, prepare_ponte_feedback
from fast_ion_moments import calculate_fast_ion_moments
from hotjass import physics
from hotjass_results import from_hotjass
from scientific_results_export import atomic_output


def _relative_l1(left, right):
    left, right = np.asarray(left), np.asarray(right)
    scale = max(abs(left).sum(), abs(right).sum())
    return float(abs(left - right).sum() / scale) if scale else 0.


def compare_feedback(batch):
    if (batch.get("power_MW"), batch.get("energy_keV"), batch.get("species")) != (POWER_MW, ENERGY_KEV, "D"):
        raise ValueError("Use a paired PONTE report from the fitted 5 MW, 120 keV D case.")
    fitted = batch["providers"]["fitted"]
    reference, hybrid = fitted["runs"], fitted["hybrid_runs"]
    cases = sorted(reference)
    direct_runs = [reference[case]["nominal"] for case in cases]
    hybrid_runs = [hybrid[case]["nominal"] for case in cases]
    if (len(cases) < 2 or not all(fitted["hybrid_comparisons"][case]["nominal"]["stable"] for case in cases)
            or not any(run["averaged_cycles"] for run in hybrid_runs)
            or not any(run["outcome"] == "lcfs" and not run["averaged_cycles"] for run in hybrid_runs)):
        raise ValueError("The batch needs stable paired runs with an averaged marker and a direct LCFS crossing.")

    miller, _ = _model_and_background("miller")
    previous = prepare_ponte_feedback(miller, miller.operating_point())["fit"]
    model = solve_feedback_model(miller, previous)
    op = model.operating_point()
    if not op.feasible:
        raise RuntimeError(f"PONTE fitted source operating point: {op.infeasible_reason}")
    if not np.allclose(model.equilibrium.axis, fitted["axis_m"], rtol=0, atol=1e-10):
        raise ValueError("The orbit batch and the reconstructed fitted equilibrium have different axes.")
    current = model.current_drive(op)
    point = SimpleNamespace(model=model, op=op, device="PONTE", equilibrium_name="Beam feedback fit",
                            beam_feedback_fit=previous)
    moments = calculate_fast_ion_moments(from_hotjass(model, op, current=current, device="PONTE"),
                                        retain_residence=True)
    baseline = operating_point_profiles(point, moments, current)
    shells = np.asarray(batch["radial_edges"])
    volume = model.plasma_volume() * np.diff(shells**2)
    if not np.allclose(volume, fitted["shell_volume_m3"], rtol=1e-10, atol=0):
        raise ValueError("The orbit batch and the reconstructed fitted equilibrium have different shell volumes.")
    spec = model._beam_specs()[0]
    # The fixture launches share the full-energy post-prompt birth rate equally.
    rate_per_marker = (spec.P_NB_W * op.f_capture[0] * (1 - op.f_orbit_loss[0])
                       / (ENERGY_KEV * 1e3 * physics.E_CHARGE * len(cases)))
    keys = ("density_m3", "p_parallel_Pa", "p_perpendicular_Pa", "j_phi_A_m2")
    settings = {key: fitted["levels"]["nominal"][key] for key in ("rtol", "atol", "max_step_scale")}
    settings.update(beamplasma_version=batch["versions"]["beamplasma"], radial_lookup="exact")
    results = {}
    with TemporaryDirectory() as work:
        for method, runs in (("direct_gc", direct_runs), ("hybrid_gc", hybrid_runs)):
            totals = rate_per_marker * np.sum(
                [[run["radial_tallies"][key] for key in keys] for run in runs], axis=0)
            provenance = dict(method=method, settings=settings)
            if method == "hybrid_gc":
                reasons = Counter(run["direct_reason"] for run in runs
                                  if not run["averaged_cycles"] or run["direct_reason"] != "partial-cycle")
                provenance.update(
                    averaged_markers=sum(run["averaged_cycles"] > 0 for run in runs),
                    averaged_cycles=sum(run["averaged_cycles"] for run in runs),
                    fallback_reasons=dict(reasons),
                    settings=dict(settings, max_cycles_per_block=OrbitAverager.MAX_CYCLES_PER_BLOCK,
                                  max_energy_change_fraction=OrbitAverager.MAX_ENERGY_CHANGE_FRACTION),
                )
            raw = tracked_profiles(point, [dict(radial_edges=shells, shell_volume=volume,
                                                radial_moments=totals[:3], radial_j_phi=totals[3],
                                                drift_horizon_s=batch["horizon_s"], gc_tracking=provenance)], current)
            path = Path(work) / f"{method}.json"
            save_profiles(path, raw)
            loaded, _ = load_profiles(path)
            if loaded["source"] != raw["source"]:
                raise RuntimeError(f"{method} tracking provenance changed during Save and Load.")
            preview = prepare_profiles(loaded, baseline, point, current, SMOOTHING, RELAXATION)
            candidate = solve_feedback_model(model, preview["fit"])
            candidate_op = candidate.operating_point()
            if not candidate_op.feasible:
                raise RuntimeError(f"{method} feedback operating point: {candidate_op.infeasible_reason}")
            results[method] = dict(
                source=loaded["source"], fit=preview["fit"],
                achieved_ip_A=float(candidate.equilibrium.plasma_current_A),
                q95=float(candidate.current_surfaces.q95),
                flux_residual=float(candidate.equilibrium.diagnostics["relative_flux_fixed_point_residual"]),
            )

    direct, hybrid = results["direct_gc"], results["hybrid_gc"]
    differences = dict(
        pressure_relative_L1=_relative_l1(direct["fit"]["pressure_Pa"], hybrid["fit"]["pressure_Pa"]),
        current_relative_L1=_relative_l1(direct["fit"]["target_j_phi_A_m2"], hybrid["fit"]["target_j_phi_A_m2"]),
        ip_relative=_relative_l1([direct["achieved_ip_A"]], [hybrid["achieved_ip_A"]]),
        q95_relative=_relative_l1([direct["q95"]], [hybrid["q95"]]),
    )
    accepted = (differences["pressure_relative_L1"] <= .02 and differences["current_relative_L1"] <= .02
                and differences["ip_relative"] <= .001 and differences["q95_relative"] <= .02)
    return dict(cases=cases, horizon_s=batch["horizon_s"], birth_rate_per_marker_s=float(rate_per_marker),
                smoothing_psi_n=SMOOTHING, relaxation=RELAXATION, results=results, differences=differences,
                accepted=accepted)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orbit_report", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = compare_feedback(json.loads(args.orbit_report.read_text()))
    payload = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    if args.output:
        with atomic_output(args.output) as output:
            output.write(payload)
    for method, result in report["results"].items():
        print(f"{method}  Ip {result['achieved_ip_A'] / 1e6:.8f} MA  q95 {result['q95']:.8f}")
    print(json.dumps(report["differences"], indent=2))
    if not report["accepted"]:
        raise SystemExit("Hybrid feedback exceeded the comparison thresholds.")


if __name__ == "__main__":
    main()
