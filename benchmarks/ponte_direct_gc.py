"""Measure and refine direct guiding-centre tracking on reproducible PONTE launches."""

import argparse
from hashlib import sha256
from importlib.metadata import version
from inspect import signature
import json
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
from beamplasma import track_drifts
from beamplasma.feedback import _field_grid
from beamplasma.orbits import OrbitField
from beamplasma.tracking import KEV_J, _gc_projection
from hotjass import physics

from beam_feedback import solve_feedback_model
from benchmarks.ponte_nbi_coupling import ponte_model, prepare_ponte_feedback
from operating_point_model import operating_point_model
from scientific_results_export import atomic_output


MARKERS = ("co-passing", "counter-passing", "trapped", "barely-trapped", "near-loss")
PROVIDERS = ("miller", "fitted")
RADIAL_EDGES = np.linspace(0, 1, 41)
POWER_MW = 5.0
ENERGY_KEV = 120.0


def _launches(model, field, provider):
    eq = model.equilibrium
    # Both barely trapped starts are on the trapped side of a branch
    # boundary. At the same positions, +.55 (Miller) and +.51 (fitted) pass.
    barely_surface, barely_pitch, near_loss = {
        "miller": (.75, .54, (.84680, .74699)),
        "fitted": (.65, .50, (.89303, .71177)),
    }[provider]
    interior = max(zip(*eq.surface(.50)), key=lambda point: point[0])
    trapped = max(zip(*eq.surface(.45)), key=lambda point: point[0])
    barely = max(zip(*eq.surface(barely_surface)), key=lambda point: point[0])
    positions = [interior, interior, trapped, barely, near_loss]
    pitches = [.94, -.94, -.20, barely_pitch, -.60]
    launches = {}
    for kind, (r, z), pitch in zip(MARKERS, positions, pitches):
        x = (r, 0, z)
        if field.signed_distance(x) <= 0:
            raise ValueError(f"{provider} {kind} launch is outside the LCFS.")
        b = field.magnetic(x)
        unit = b / np.linalg.norm(b)
        perpendicular = np.cross(unit, [0, 0, 1])
        perpendicular /= np.linalg.norm(perpendicular)
        direction = pitch * unit + np.sqrt(1 - pitch**2) * perpendicular
        launches[kind] = dict(marker=np.r_[r, z, direction].tolist(), birth_pitch=pitch,
                              birth_lcfs_distance_m=field.signed_distance(x))
    return launches


def _radial_tallies(samples, spec, shell_volume):
    # The Track moments for a launch rate of one ion/s.
    _, _, rho, energy, pitch, b_phi, _, dt, de, di = samples.T
    speed = physics.beam_velocity(energy, spec.species)
    energy_j = energy * KEV_J
    shell = np.searchsorted(RADIAL_EDGES[1:-1], rho, side="right")
    weights = dict(density_m3=dt, p_parallel_Pa=2 * dt * energy_j * pitch**2,
                   p_perpendicular_Pa=dt * energy_j * (1 - pitch**2),
                   parallel_flux_m2_s=dt * speed * pitch,
                   j_phi_A_m2=dt * physics.E_CHARGE * speed * pitch * b_phi,
                   electron_heat_W_m3=de * KEV_J, ion_heat_W_m3=di * KEV_J)
    return {key: (np.bincount(shell, weights=values, minlength=len(shell_volume)) / shell_volume).tolist()
            for key, values in weights.items()}


def _run_marker(field, model, background, spec, launch, horizon_s, controls):
    diagnostics = {}
    start = perf_counter()
    try:
        samples, outcome, remaining, point = track_drifts.drift_track(
            field, model, launch["marker"], spec, background, horizon_s, diagnostics=diagnostics, **controls,
        )
    except ValueError as error:
        return dict(tracking_s=perf_counter() - start, outcome="unresolved", error=str(error))
    tracking_s = perf_counter() - start
    start = perf_counter()
    samples = np.asarray(samples).reshape(-1, 10)
    r, z = launch["marker"][:2]
    observed, _ = _gc_projection(samples, [r, z], model.equilibrium.axis)
    birth_rho = float(model.volume_radius(model.equilibrium.rho(r, z)))
    excursion = float(np.max(np.abs(samples[:, 2] - birth_rho), initial=0))
    if outcome == "lcfs":
        excursion = max(excursion, 1 - birth_rho)
    volume = model.plasma_volume() * np.diff(RADIAL_EDGES**2)
    tallies = _radial_tallies(samples, spec, volume)
    electron, ion = (float(samples[:, i].sum()) for i in (8, 9))
    return dict(tracking_s=tracking_s, tally_s=perf_counter() - start, outcome=outcome,
                observed_orbit=observed, terminal_rz_m=[float(value) for value in point],
                radial_excursion=excursion, electron_keV=electron, ion_keV=ion,
                remaining_keV=remaining,
                energy_ledger_residual_keV=spec.Eb_keV - (electron + ion + remaining),
                terminal_energy_error_keV=float(diagnostics["terminal_kinetic_keV"] - remaining),
                radial_tallies=tallies, **diagnostics)


def _compare(first, second):
    if "error" in first or "error" in second:
        return dict(stable=False, errors=[result["error"] for result in (first, second) if "error" in result])
    differences = {}
    for key, values in first["radial_tallies"].items():
        a, b = np.asarray(values), np.asarray(second["radial_tallies"][key])
        scale = max(np.abs(a).sum(), np.abs(b).sum())
        differences[key] = float(np.abs(a - b).sum() / scale) if scale > 0 else 0.
    distance = float(np.linalg.norm(np.subtract(first["terminal_rz_m"], second["terminal_rz_m"])))
    time_error = abs(first["elapsed_s"] - second["elapsed_s"])
    energy_error = abs(first["terminal_kinetic_keV"] - second["terminal_kinetic_keV"])
    match = first["outcome"] == second["outcome"] and first["observed_orbit"] == second["observed_orbit"]
    # Preliminary screens for a direct-reference convergence run.
    stable = (match and distance <= 1e-3 and energy_error <= .001 * ENERGY_KEV
              and time_error <= .01 * max(second["elapsed_s"], first["elapsed_s"])
              and max(differences.values()) <= .02)
    return dict(stable=stable, outcome_and_observed_orbit_match=match, terminal_delta_m=distance,
                time_delta_s=time_error, kinetic_delta_keV=energy_error, radial_relative_L1=differences)


def _model_and_background(provider):
    model = operating_point_model(ponte_model(POWER_MW), "analytical_miller")
    op = model.operating_point()
    if not op.feasible:
        raise RuntimeError(f"PONTE Miller operating point: {op.infeasible_reason}")
    if provider == "fitted":
        request = prepare_ponte_feedback(model, op)["fit"]
        model = solve_feedback_model(model, request)
        op = model.operating_point()
        if not op.feasible:
            raise RuntimeError(f"PONTE fitted operating point: {op.infeasible_reason}")
    return model, (op.rho_profile, op.ne_profile_m3, op.Te_profile_keV,
                   op.Ti_profile_keV, op.n_fuel_profile_m3)


def _execute(provider, cases, horizon_s, refinement, compare_lookup, compare_hybrid):
    start = perf_counter()
    model, background = _model_and_background(provider)
    model_s = perf_counter() - start
    spec = model._beam_specs()[0]
    if spec.Eb_keV != ENERGY_KEV or spec.species != "D":
        raise RuntimeError("The benchmark expects PONTE's full-energy 120 keV deuterium component.")
    fields, lookups, levels = {}, {}, {}
    runs = {case: {} for case in cases}
    alternate_runs = {case: {} for case in cases}
    compared_method = "hybrid" if compare_hybrid else "lookup"
    settings = [("nominal", 1, dict(rtol=2e-6, atol=1e-8, max_step_scale=1.))]
    if refinement > 1:
        tight = dict(rtol=2e-6 / refinement**2, atol=1e-8 / refinement**2)
        settings += [("tighter", 1, dict(**tight, max_step_scale=1 / refinement)),
                     ("finer_field", refinement, dict(**tight, max_step_scale=1.))]
    for level, factor, controls in settings:
        if factor not in fields:
            started = perf_counter()
            field_grid = _field_grid(model, refinement=factor)
            field = OrbitField(field_grid)
            fields[factor] = field
            grid = [len(field.r), len(field.z)]
            levels[level] = dict(field_preparation_s=perf_counter() - started, field_nodes_rz=grid)
            if compare_lookup or (compare_hybrid and provider == "miller"):
                started = perf_counter()
                lookups[factor] = track_drifts.VolumeRadiusLookup(field_grid, model, RADIAL_EDGES)
                levels[level]["lookup_preparation_s"] = perf_counter() - started
        else:
            field = fields[factor]
            levels[level] = dict(field_preparation_s=None, field_nodes_rz=[len(field.r), len(field.z)])
        speed = physics.beam_velocity(spec.Eb_keV, spec.species)
        levels[level].update(field_refinement=factor, **controls,
                             max_step_s=.5 * min(field.dr, field.dz) / speed * 10 * controls["max_step_scale"])
        if level == "nominal":
            launches = _launches(model, field, provider)
        for case in cases:
            reference_controls = dict(controls, radial_lookup=lookups.get(factor)) if compare_hybrid else controls
            result = _run_marker(field, model, background, spec, launches[case], horizon_s, reference_controls)
            runs[case][level] = result
            detail = result.get("error")
            if detail is None:
                detail = f"{result['accepted_steps']:6d} steps  {result['outcome']}"
            print(f"{provider:6s}  {level:11s}  {case:16s}  {result['tracking_s']:8.3f} s  {detail}", flush=True)
            if compare_lookup or compare_hybrid:
                alternate_controls = dict(controls, radial_lookup=lookups.get(factor))
                if compare_hybrid:
                    alternate_controls["hybrid"] = True
                alternate = _run_marker(field, model, background, spec, launches[case], horizon_s, alternate_controls)
                alternate_runs[case][level] = alternate
                comparison = _compare(result, alternate)
                reuse = f"  {alternate.get('averaged_cycles', 0)} reused cycles" if compare_hybrid else ""
                print(f"{provider:6s}  {level:11s}  {case:16s}  {compared_method:6s} {alternate['tracking_s']:8.3f} s  "
                      f"{result['tracking_s'] / alternate['tracking_s']:.2f}×  "
                      f"{'stable' if comparison['stable'] else 'check'}{reuse}", flush=True)

    comparisons = {}
    if refinement > 1:
        for case, values in runs.items():
            comparisons[case] = dict(numerical=_compare(values["nominal"], values["tighter"]),
                                     field=_compare(values["tighter"], values["finer_field"]))
            for stage, comparison in comparisons[case].items():
                detail = "Unavailable after an unresolved integration."
                if "radial_relative_L1" in comparison:
                    worst = max(comparison["radial_relative_L1"].values())
                    detail = f"radial L1 max {worst:.2%}"
                print(f"{provider:6s}  {case:16s}  {stage:9s}  "
                      f"{'stable' if comparison['stable'] else 'check'}  {detail}", flush=True)
    report = dict(model_preparation_s=model_s, axis_m=list(model.equilibrium.axis),
                  signed_ip_A=model.plasma.ip_sign * model.plasma.plasma_current,
                  shell_volume_m3=(model.plasma_volume() * np.diff(RADIAL_EDGES**2)).tolist(),
                  levels=levels, launches={case: launches[case] for case in cases}, runs=runs,
                  comparisons=comparisons)
    if compare_lookup or compare_hybrid:
        report["hybrid_runs" if compare_hybrid else "cached_runs"] = alternate_runs
        report[f"{compared_method}_comparisons"] = {
            case: {level: dict(_compare(exact, alternate_runs[case][level]),
                               speedup=exact["tracking_s"] / alternate_runs[case][level]["tracking_s"])
                   for level, exact in runs[case].items()}
            for case in cases
        }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--provider", choices=("both", *PROVIDERS), default="both")
    parser.add_argument("--marker", action="append", choices=MARKERS,
                        help="Select specific marker fixtures. Repeat to select more than one.")
    parser.add_argument("--horizon-us", type=float, default=.10,
                        help="Physical tracking time in microseconds (default: 0.10).")
    parser.add_argument("--study", action="store_true",
                        help="Repeat each marker with tighter solver settings, then with a finer field grid.")
    parser.add_argument("--refinement", type=int, default=2,
                        help="Step and field refinement factor for the study (default: 2).")
    comparison = parser.add_mutually_exclusive_group()
    comparison.add_argument("--compare-lookup", action="store_true",
                        help="Also run the Stage 2 cached radial lookup on each selected trajectory.")
    comparison.add_argument("--compare-hybrid", action="store_true",
                            help="Compare experimental cycle averaging with the Stage 2 direct solver.")
    parser.add_argument("--output", type=Path, help="Optional JSON report path.")
    args = parser.parse_args()
    if "diagnostics" not in signature(track_drifts.drift_track).parameters:
        parser.error("Use the matching local BeamPlasma checkout with direct-GC benchmark diagnostics.")
    if args.compare_lookup and not hasattr(track_drifts, "VolumeRadiusLookup"):
        parser.error("--compare-lookup requires the matching Stage 2 BeamPlasma checkout.")
    if args.compare_hybrid and "hybrid" not in signature(track_drifts.drift_track).parameters:
        parser.error("--compare-hybrid requires the local Stage 3 BeamPlasma checkout.")
    if not np.isfinite(args.horizon_us) or args.horizon_us <= 0:
        parser.error("--horizon-us must be positive and finite")
    if args.refinement < 2:
        parser.error("--refinement must be at least 2")
    cases = tuple(dict.fromkeys(args.marker)) if args.marker else MARKERS
    horizon_s = args.horizon_us * 1e-6
    providers = PROVIDERS if args.provider == "both" else (args.provider,)
    refinement = args.refinement if args.study else 1
    print(f"PONTE direct GC, {ENERGY_KEV:g} keV D, {args.horizon_us:g} μs horizon", flush=True)
    report = dict(schema_version=1, power_MW=POWER_MW, energy_keV=ENERGY_KEV, species="D",
                  horizon_s=horizon_s, birth_rate_s=1., radial_edges=RADIAL_EDGES.tolist(),
                  platform=platform.platform(), python=platform.python_version(),
                  versions={name: version(name) for name in ("beamplasma", "hotjass", "numpy", "scipy")},
                  direct_gc_sha256=sha256(Path(track_drifts.__file__).read_bytes()).hexdigest(),
                  providers={provider: _execute(provider, cases, horizon_s, refinement, args.compare_lookup, args.compare_hybrid)
                           for provider in providers})
    if args.output is not None:
        with atomic_output(args.output) as output:
            output.write((json.dumps(report, indent=2, allow_nan=False) + "\n").encode("utf-8"))


if __name__ == "__main__":
    main()
