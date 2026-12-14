# Rotation R5 beam-split scan

R5 holds the total injected NBI power fixed while varying its counter-current share. It reports the continuous interval that meets the requested rotation and shear bounds in every supplied native scenario. Separate sources, transport coefficients and edge rotation can be compared without fitting them to the selected power split.

## Run and open a scan

```sh
python3 -m rotation_scan run study.json scan-result.json
```

Open **Results → Rotation scans…** in HI-FNS and select the result JSON. Choose a scenario and power split to view toroidal angular velocity, radial shear and cumulative torque, with total deposited torque by beam. If an external profile is attached at that split, it appears on the rotation plot and its target status appears alongside the native result. The viewer can open a scan before an operating-point calculation.

Use an R2 cache built from the single-beam reference cases and a compatible steady R1 case. Input paths are relative to the study JSON. This example uses illustrative powers and target bounds:

```json
{
  "format": "hi-fns-rotation-scan",
  "schema_version": 1,
  "scan_id": "4 MW rotation sensitivity",
  "total_power_MW": 4.0,
  "co_beamline_id": "nbi1",
  "counter_beamline_id": "nbi2",
  "counter_fractions": [0.2, 0.4, 0.5, 0.6, 0.8],
  "targets": [
    {"id": "Mid-radius rotation", "quantity": "omega_rad_s", "psi_n": 0.45, "minimum": -20000, "maximum": 20000},
    {"id": "Mid-radius shear", "quantity": "domega_dpsi_n_rad_s", "psi_n": 0.45, "minimum": -70000, "maximum": 70000}
  ],
  "scenarios": [
    {"id": "nominal", "case": "steady.json", "cache": "nubeam-kernels.json"},
    {"id": "torque and transport sensitivity", "case": "steady.json", "cache": "alternative-kernels.json",
     "diffusivity_scale": 0.8, "pinch_scale": 1.2, "edge_omega_rad_s": -2500}
  ]
}
```

A target may have a minimum, a maximum, or both. Rotation is interpolated between native shell centres. Shear is the signed slope across the two centres bracketing the target location. At a centre, it uses the next interval outward, or the last interval at the last centre. Targets must lie inside the shell-centre grid. The shear is dΩ/dψₙ and uses the normalized poloidal-flux coordinate.

The endpoints of `counter_fractions` define the searched range. The middle values select displayed samples. Use the range to encode permissible beam powers. Each scenario solves two endpoint profiles. With fixed transport coefficients, geometry, edge condition and torque per MW within that scenario, the steady R1 profile is affine in the counter fraction. This gives target boundary crossings between displayed samples. Near-zero integrated torque may still produce nonzero cumulative torque at interior radii and strong shear.

The result includes each scenario's passing range, the intersection in fraction and counter MW, and the sampled target envelopes. The interval covers the scenarios in the file. Add the source, transport and edge combinations you intend to cover. When a scenario varies edge rotation, the solver holds the cached torque fixed during that sensitivity calculation. A coupled external run can test the effect of changes in the thermal plasma and beam deposition. [R2 cache assumptions](NUBEAM.md)

## Compare coupled and prescribed-background runs

At selected high-power points, export the settled `OMEGA` profile from TRANSP/MMM. Run the coupled calculation with the intended heat and momentum channels enabled and record its input deck and prediction flags. A prescribed-background run provides a separate transport comparison. Convert an available CDF with:

```sh
python3 -m rotation_scan from-cdf run.CDF reference-map.json reference.json
```

The map uses `format: "hi-fns-rotation-scan-reference-map"` and `schema_version: 1`. Supply `id`, `scenario_id`, `source` (the run deck and provenance), `kind` (`coupled_mmm` or `prescribed_mmm`), `beam_configuration_id`, the settled `time_s`, normalized poloidal-flux `psi_n` values for the native OMEGA points, `omega_sign_to_co_current` (+1 for standard TRANSP rotation), and `co_beam_number` and `counter_beam_number`. The command derives total power and counter fraction from the CDF's two `PINJnn` signals at that time. The converter rejects additional powered beamlines when their `PINJnn` time traces are present. Verify that the selected lines account for all injected power.

Set `reference_files` in the study to an array of the resulting JSON paths. Each reference's actual fraction is added to the scan points. The report compares target values at that point and flags where the external profile leaves the native scenario envelope or changes whether the target is met. External points are scored where they cover the target radius. They do not define a continuous interval between separate coupled runs.

For an R3 full-orbit source or another reference, supply the same `hi-fns-rotation-scan-reference` v1 result format with `kind` set to `full_orbit` or `other`. Provide `id`, `scenario_id`, `source`, `beam_configuration_id`, `total_power_MW`, `counter_fraction`, `psi_n` and signed `omega_rad_s`. An R3 `substituted_mean_case` can be solved with R1 to obtain that rotation profile. [R3 comparison](FULL_ORBIT.md) · [TRANSP predictive transport settings](https://transp.pppl.gov/modules/ptsolver.html) · [TRANSP output dictionary](https://transp.pppl.gov/nml/transp_output.html)

For a third transport closure, use the [R6 TGYRO comparison](TGYRO.md). Its comparison JSON can be listed directly in `reference_files`.

## Verification

`python3 -m unittest benchmarks.rotation_r5_acceptance` checks the endpoint method against direct solves, target crossings between samples, exact net-torque cancellation, uncertainty intersection and an external target disagreement. The synthetic study is created by `benchmarks.rotation_r5_acceptance.synthetic_study`. Matched high-power coupled TRANSP runs are still needed to test where feedback changes the physical HI-FNS power split.
