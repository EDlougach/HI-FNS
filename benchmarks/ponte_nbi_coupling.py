"""Reproduce the full-power PONTE example in the NBI coupling user guide."""

import argparse
from dataclasses import replace
from importlib.metadata import version
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from hotjass.core import HotJassModel

from beam_feedback import operating_point_profiles, prepare_profiles, solve_feedback_model
from benchmarks.preset_scan import desktop_model
from fast_ion_moments import calculate_fast_ion_moments
from hotjass_results import from_hotjass
from operating_point_model import operating_point_model
from scientific_results_export import atomic_output


POWERS_MW = (5.0, 7.5, 10.0, 10.0)
TAU_S = 0.010
SMOOTHING = 0.05
RELAXATION = 0.25


def ponte_model(power_mw):
    """Build the lower-pressure PONTE scenario from the desktop preset."""
    app_source = Path(__file__).resolve().parents[1] / "hi_fns_app.py"
    preset = desktop_model(app_source, "PONTE")
    plasma = replace(preset.plasma, tau_Ee_mode="fixed", tau_Ei_mode="fixed",
                     tauE_e=TAU_S, tauE_i=TAU_S, alpha_heating=False, p_ecrh_MW=0, p_icrh_MW=0)
    return HotJassModel(plasma, [replace(preset.beams[0], power_MW=power_mw), preset.beams[1]])


def prepare_ponte_feedback(model, op, previous_fit=None):
    """Prepare the guide's one-step feedback fit from a solved PONTE point."""
    current = model.current_drive(op)
    scientific = from_hotjass(model, op, current=current, device="PONTE")
    moments = calculate_fast_ion_moments(scientific, retain_residence=True)
    source = SimpleNamespace(model=model, op=op, device="PONTE", beam_feedback_fit=previous_fit,
                             equilibrium_name="Analytical Miller" if previous_fit is None else "Beam feedback fit")
    raw = operating_point_profiles(source, moments, current)
    return prepare_profiles(raw, raw, source, current, SMOOTHING, RELAXATION)


def run_example(sequence):
    preset = ponte_model(POWERS_MW[0])
    plasma = preset.plasma
    prior = None
    prior_power = None
    rows = []
    for power in POWERS_MW:
        model = HotJassModel(plasma, [replace(preset.beams[0], power_MW=power), preset.beams[1]])
        if prior is not None and (sequence == "carry" or prior_power == power):
            model = operating_point_model(model, "current_fit_1d", equilibrium=prior.model.equilibrium)
            previous_fit = prior.beam_feedback_fit
        else:
            model = operating_point_model(model, "analytical_miller")
            previous_fit = None
        op = model.operating_point()
        if not op.feasible:
            raise RuntimeError(f"{power:g} MW source operating point: {op.infeasible_reason}")
        prepared = prepare_ponte_feedback(model, op, previous_fit)
        area = prepared["area_m2"]
        candidate = solve_feedback_model(model, prepared["fit"])
        candidate_op = candidate.operating_point()
        if not candidate_op.feasible:
            raise RuntimeError(f"{power:g} MW candidate operating point: {candidate_op.infeasible_reason}")
        equilibrium = candidate.equilibrium
        diagnostics = equilibrium.diagnostics
        prior = SimpleNamespace(model=candidate, beam_feedback_fit=prepared["fit"])
        prior_power = power
        row = dict(
            step=len(rows) + 1, power_MW=power, source_equilibrium=model.provider,
            pressure_peak_kPa=max(prepared["fit"]["pressure_Pa"]) / 1e3,
            nbcd_MA=float(prepared["profiles"]["j_nb_A_m2"] @ area) / 1e6,
            bootstrap_MA=float(prepared["bootstrap_A_m2"] @ area) / 1e6,
            inductive_MA=float(prepared["inductive_A_m2"] * area.sum()) / 1e6,
            target_MA=prepared["fit"]["seed_current_A"] / 1e6,
            achieved_MA=equilibrium.plasma_current_A / 1e6,
            axis_m=[float(x) for x in equilibrium.axis],
            q95=candidate.current_surfaces.q95,
            min_F_sq_T2_m2=min(value**2 for value in diagnostics["f_at_shell_edges_T_m"]),
            relative_flux_residual=diagnostics["relative_flux_fixed_point_residual"],
            max_current_fit_residual_kA_m2=max(map(abs, diagnostics["fit_residual_A_m2"])) / 1e3,
        )
        rows.append(row)
        print(f"{row['step']}  {power:4.1f} MW  Ip {row['achieved_MA']:.6f} MA  "
              f"Raxis {row['axis_m'][0]:.6f} m  q95 {row['q95']:.6f}  "
              f"flux residual {row['relative_flux_residual']:.3g}", flush=True)
    return dict(sequence=sequence, beamplasma=version("beamplasma"), hotjass=version("hotjass"),
                confinement_s=TAU_S, smoothing_psi_n=SMOOTHING, relaxation=RELAXATION,
                boundary=dict(R0_m=plasma.major_radius, a_m=plasma.minor_radius,
                              elongation=plasma.elongation, triangularity=plasma.triangularity,
                              toroidal_field_T=plasma.toroidal_field * plasma.bt_sign),
                steps=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sequence", choices=("gui", "carry"), default="gui",
                        help="Use Miller after a power change (gui) or carry forward the fitted field (carry).")
    parser.add_argument("--output", type=Path, help="Optional JSON file for the results and settings.")
    args = parser.parse_args()
    results = run_example(args.sequence)
    if args.output is not None:
        with atomic_output(args.output) as handle:
            handle.write((json.dumps(results, indent=2, allow_nan=False) + "\n").encode("utf-8"))


if __name__ == "__main__":
    main()
