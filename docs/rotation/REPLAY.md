# Rotation R4 validation and replay

R4 fits the native R1 diffusion and momentum pinch on a designated calibration shot, freezes the result, and compares HI-FNS and TRANSP/MMM on a separate discharge. It scores signed toroidal angular velocity and radial shear on the same measurement points. An optional fixed-flux time trace tests spin-up. A torque-cancellation case uses the same scorer with a distinct role.

## Inputs and run commands

Use NumPy and `jsonschema` from R1, `netCDF4` from R2 and SciPy for the native fit.

```sh
python3 -m pip install scipy netCDF4 'jsonschema>=4.18,<5'
python3 -m rotation_replay fit calibration-case.json calibration-observations.json frozen-fit.json --max-step-s 0.001
python3 -m rotation_replay score mast-case.json mast-observations.json frozen-fit.json mmm.CDF mmm-map.json replay-score.json --max-step-s 0.001
python3 -m unittest benchmarks.rotation_r4_acceptance
```

The native fit uses two positive multipliers on the prescribed radial shapes of momentum diffusivity and pinch. Supply a nonzero pinch basis in the expected direction and check both fit parameters are constrained by the transient data. The fit searches each multiplier between 0.01 and 100 and reports when a bound is reached. It weights residuals by supplied measurement standard deviations when all fitted points carry them. It records the calibration shot, case and observation hashes, basis, scales and numerical settings. Scoring rejects that same discharge and rejects a different basis. Different case grids may sample the same frozen basis using piecewise linear interpolation. Use time-step refinement to verify numerical error is small compared with the score.

### Observation document

Use `format: "hi-fns-rotation-observations"`, `schema_version: 1`, the target `case_id`, `machine`, a string `shot_id`, and the processing `source`. Use `role: "calibration"` for fitting, `"held_out"` for a test discharge, and `"torque_cancellation"` for the separate simultaneous-beam experiment.

- `profiles` contains ordered records with `time_s` and radially ordered `points`. A point has `psi_n`, signed `omega_rad_s`, and optionally `sigma_rad_s`, the diagnostic standard deviation in rad/s.
- Optional `spinup_traces` contains records with a unique `id`, a fixed `psi_n` and ordered `points` with `time_s`, signed `omega_rad_s` and optional `sigma_rad_s`. Supply a trace that starts before the selected spin-up and ends at the intended reference level. The score uses the first crossing of the midpoint between its measured initial and final values as a common threshold. It reports no crossing for a model that fails to reach the threshold.
- Keep diagnostic windows separate when their physics differs. State the EFIT mapping, sign conversion, quality masks and diagnostic species in the source. When calibrated toroidal velocity at major radius R is available, use Ω = Vφ/R with the sign converted to co-current positive. Retain the impurity species and any correction used to compare CXRS with bulk rotation.

### TRANSP/MMM map

Run PT_SOLVER with MMM, momentum prediction active, and measured thermal profiles prescribed. Use the same initial rotation, equilibrium, LCFS rotation history and beam source as the HI-FNS replay. Preserve `TR.DAT` and the transport namelist. The scorer reads TRANSP `OMEGA` in rad/s and audits `NE`, `TE`, `TI` and the native NUBEAM torque from the same CDF. `OMEGA` alone does not establish that the run was predictive. [PT_SOLVER](https://transp.pppl.gov/modules/ptsolver.html) · [Output dictionary](https://transp.pppl.gov/nml/transp_output.html)

The map has `format: "hi-fns-mmm-replay-map"`, `schema_version: 1` and `transport_model: "MMM"`. It contains:

- `nubeam_map`, the normal [R2 mapping](NUBEAM.md) for this CDF, including the sign conversion, and `psi_n_centres`, the flux coordinate of each native `OMEGA` point inside the corresponding native shell. Use the equilibrium mapping from the nominated time window. Supply `omega_sign_to_co_current` (+1 for the standard TRANSP rotation convention) independently of the R2 torque sign.
- `predictive_rotation_evidence`, a pointer to the MMM settings and `LPREDICT_PPHI` history. Supply `lcfs_rotation_evidence` from the run deck and the prescribed `edge_omega_rad_s` array in replay sample order. The LCFS history is matched to the case from this handoff. The CDF stores rotation at shell centres.
- `background_relative_tolerance` for the largest relative deviation in each remapped thermal profile, and `initial_omega_tolerance_rad_s` for the maximum absolute mismatch on the common initial-profile domain. Choose tolerances informed by diagnostic error and the coordinate remap. A steady replay has no initial profile check.

The scorer compares profiles on shared time and radial support, excludes a transient's initialization instant from profile errors, and reports skipped points. Its radial shear score is the difference of adjacent measured-point gradients dΩ/dψₙ. It does not interpret that derivative as an E×B shearing rate. The report includes bias and root-mean-square error, plus a standardized residual score when uncertainties are supplied. Standardized errors are descriptive because diagnostic covariance and model uncertainty are not supplied.

## FAIR-MAST data and benchmark status

The Level 1 archive has ACT carbon-velocity channels and their error arrays for both shots. It also has EFM midplane flux profiles and AMC plasma current. The extractor downloads these records around 0.18–0.32 s as JSON. It preserves native time, radius, signal values and archive units, and encodes nonfinite values as null. Use the reconstruction and ACT calibration to map and screen before creating a scored observation file. The raw archive has outliers and incomplete channel coverage.

```sh
python3 -m pip install 'zarr<3' 'fsspec[http]'
python3 -m benchmarks.rotation_mast_inputs 24600 MAST-24600-rotation-archive.json
python3 -m benchmarks.rotation_mast_inputs 22543 MAST-22543-rotation-archive.json
```

Begin with the profile around 0.20 s for each MAST shot. Treat the 0.25 and 0.30 s profiles as subsequent windows where fast-ion redistribution or magnetic braking can affect the comparison. The raw archive extracts are available. Calibrated signed profiles, a separately fitted transient calibration case and matching predictive MMM runs are still needed to score the physical benchmarks. Apply the separate cancellation role to a DIII-D simultaneous co/counter experiment. [FAIR-MAST archive, CC BY-SA 4.0](https://ukaea.github.io/fair-mast/) · [Field et al., MAST](https://doi.org/10.1088/0029-5515/51/6/063006) · [Grierson et al., DIII-D](https://doi.org/10.1088/1741-4326/ac2872)
