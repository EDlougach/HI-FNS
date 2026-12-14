# Rotation R6 third-closure checks

R6 checks selected R5 beam splits with steady TGYRO/TGLF and kinetic NEO. It sends the same signed thermal torque and prescribed background to the third closure. The assessment shows whether the preferred native split still passes with all three models and records any passing alternatives among the points actually tested.

## Select the check points

```sh
python3 -m rotation_tgyro plan study.json tgyro-plan.json --scenario nominal
```

The plan selects up to six points. It starts at the midpoint of the R5 common passing interval, or the scenario interval if there is no common interval. It includes the available interval limits, zero integrated torque, the strongest sampled shear and a point where an existing external profile disagrees with the scan. Duplicate points share the reasons. If there is no passing interval, the preferred point is a diagnostic scan midpoint. Each point includes the exact steady R1 case, with power, thermal torque and boundary ready for a matched external run.

## Files to request from run teams

Start with one matched pair at the preferred split. Send both teams the same Stage 6 plan point and agree on the steady window, equilibrium, ion composition, prescribed thermal profiles, signed **radial** beam torque, and physical outer surface and rotation there. Keep the point ID with both deliveries.

| Team | Files and metadata |
|---|---|
| **TRANSP/MMM** | Full run `.CDF`, `TR.DAT`, and the MMM/PT_SOLVER settings. Keep `OMEGA`, `NE`, `TE`, `TI`, `DVOL`, `PINJnn` and the per-beam torque channels `TQTOTnn`, `TQCOLnn`, `TQJBnn`, `TQTHnn`. Include the predictive momentum setting history, prescribed outer rotation, steady time window, native flux mapping for rotation centres and torque shell faces, beam IDs, and separate torque and rotation signs. |
| **TGYRO/TGLF + NEO** | Exact input `input.gacode` with `qmom`, `input.tgyro`, any TGLF/NEO overrides, and the final updated GACODE profile (`input.gacode.new` in this workflow). Include EXPRO `expro_vol` on the input grid, the main-ion column, torque and rotation signs, GACODE revision, actual solved radial range, and residual history with its final value and convergence tolerance. Preserve `polflux`, `qmom`, `w0`, `ne`, `te`, `ti` and `ni` in the final profile. |

The original files and a README with these metadata are enough to build the HI-FNS maps and run-evidence JSON locally. [TRANSP/MMM mapping](REPLAY.md#transpmmm-map) · [NUBEAM CDF channels](NUBEAM.md#import-a-run)

## Build the common GACODE input

Start with a genuine `input.gacode` from the same equilibrium, ion composition and thermal background. The outermost surface must be the same physical surface as the R1 outer boundary. Use the actual axis-relative `polflux` and provide the enclosed volumes computed by EXPRO on that same grid.

```sh
python3 -m rotation_tgyro deck tgyro-plan.json p01 template.gacode deck-map.json input.gacode > p01-deck-audit.json
```

The map uses `format: "hi-fns-tgyro-deck-map"` and `schema_version: 1`. Its remaining fields are:

| Field | Value |
|---|---|
| `equilibrium_id` | ID from the selected common case |
| `volume_m3`, `volume_evidence` | Cumulative `expro_vol` from axis (zero) to boundary in m³, and the GACODE geometry or export record that produced it |
| `torque_sign_to_co_current`, `omega_sign_to_co_current` | Separate +1 or −1 factors for the code's torque and rotation conventions |
| `main_ion_column` | One-based column in the GACODE `ti` profile |
| `relative_geometry_tolerance`, `relative_background_tolerance`, `edge_tolerance_rad_s` | Nonnegative tolerances for the volume comparison (as a fraction of total volume), thermal-profile differences, and outer angular velocity |

The command verifies the mapped volume, electron density and temperature, main-ion temperature, thermal-ion mass density and outer `w0`. It changes only the `qmom` block. EXPRO integrates nodal `qmom` in N/m² against enclosed volume by the trapezoidal rule. R6 conservatively remaps the signed shell torque and solves for nodal values that reproduce its cumulative integral at every GACODE node. The audit retains cumulative torque, including the radial structure in a zero-net-torque case. Check radial-grid convergence and how TGYRO interpolates that integral onto its solution grid. [GACODE profile format](https://gacode.io/input_gacode.html) · [EXPRO torque integration](https://github.com/gafusion/gacode/blob/3d6931b0c2c7e6e92f848e31f482fdbc6fa4925e/f2py/expro/expro_util.f90)

## Run and compare

Use TGLF radial jobs and kinetic NEO (`TGYRO_NEO_METHOD=2`). Enable `LOC_ER_FEEDBACK_FLAG=1` for momentum evolution, keep gradients and profiles coupled, and hold the density and temperature profiles fixed. Set `TGYRO_WRITE_PROFILES_FLAG=1` for `input.gacode.new`. Use a common outer rotation and keep a record of the actual solved radial domain, residual history and closure settings. For a solver that ends at an interior surface, use a common comparison case built on that outer surface. The original R5 boundary and an interior imposed rotation describe different transport problems. The comparison uses GACODE's electric-field rotation `w0` as the leading-order toroidal rotation, so account for species-dependent corrections when the comparison requires them. [TGYRO flags](https://gafusion.github.io/doc/tgyro/tgyro_list.html) · [GACODE rotation theory](https://gacode.io/rotation.html)

```sh
python3 -m rotation_tgyro compare tgyro-plan.json p01 p01-deck-audit.json input.gacode.new run-evidence.json p01-comparison.json --mmm-cdf common.CDF --mmm-map common-mmm-map.json
python3 -m rotation_tgyro assess tgyro-plan.json p01-comparison.json p02-comparison.json assessment.json
```

The run evidence uses `format: "hi-fns-tgyro-run-evidence"` and `schema_version: 1`. Include the prepared `deck_sha256`, `gacode_revision`, `settings_provenance` (the archived input and residual logs), `turbulence_model: "TGLF"`, `neoclassical_model: "NEO"`, the actual `solved_psi_n_range`, `final_residual` and `residual_tolerance`. Verify the evidence from the external run. TGYRO can write a final profile at its iteration limit. The comparator checks the supplied residual, the solved outer boundary, the unchanged flux grid and torque, the unchanged thermal inputs, and the outer rotation. It scores target points within the native output's solved range.

Supply the common-background [R4 MMM CDF and map](REPLAY.md) to check all three models. The same torque and background are audited again. With no matched MMM run, the comparison reports native and TGYRO results and the three-model assessment stays incomplete. Import the comparison JSON directly in the R5 study's `reference_files` to overlay the third profile in Results. Use the assessment to see whether TGYRO confirms or rejects the preferred split and any passing alternative. The comparison reports the spread at each target. Its passing alternatives are discrete evaluated points.

## Verification and availability

`python3 -m unittest benchmarks.rotation_r6_acceptance` tests candidate selection, signed torque closure, native GACODE file exchange, rejection of mismatched runs, and a synthetic three-model decision. The file reader was also exercised against GACODE's `treg01/input.gacode`, which lists shot 128913 and `nexp = 51` radial grid points. That check reads the upstream input file. The convergence and three-model decisions are exercised separately with controlled software fixtures. The synthetic comparisons verify the interface and decision logic. A physical HI-FNS three-model check requires matched predictive TRANSP/MMM and converged TGYRO/TGLF + NEO runs. [GACODE source and example](https://github.com/gafusion/gacode/tree/3d6931b0c2c7e6e92f848e31f482fdbc6fa4925e/tgyro/tools/input/treg01)
