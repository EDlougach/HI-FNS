# Stage 0 baseline

Run from the HI-FNS checkout using its virtual environment and the dependencies in
`requirements.txt`. The checks use the desktop preset and Run logic headlessly.

```sh
python -m benchmarks.stage0_baseline
python -m unittest benchmarks.equilibrium_operating_point_acceptance
python -m unittest discover -s ../BeamPlasma/tests
```

The last command assumes a sibling BeamPlasma checkout at `v0.1.0.dev3` and
exercises the BeamPlasma package installed in the active environment. It checks
field and flux signs, current normalization, grid refinement, and neutral
attenuation. The HI-FNS equilibrium acceptance suite additionally checks
per-component birth-power closure for both BeamPlasma providers, thermal-only
fusion volume closure, and cross-section rendering.

## Reference coverage

`results/stage0-baseline.json` captures the effective desktop inputs, the default
21-point density scan with every returned series, and reduced operating-point
and current diagnostics for PONTE, ITER, JET, ST40, T-15MD, and TCV. PONTE
additionally covers Analytical Miller and Calculated 2D with the preset's
default beams. All three PONTE runs record component birth and pitch profiles,
electron and ion heating bins, and NBCD, bootstrap, and safety-factor profiles.
Both shaped runs also record the magnetic axis, boundary extents, and trace
shell volumes. Their scan outputs must match the reduced run exactly, including
the locations of missing samples. The checker independently verifies the beam
power and current ledgers for each point.

Recorded from HI-FNS revision `698fc8d`, `hotjass` v0.9.0
(`e36ec60b3c33756d3a5076e6ec057fa4e7e3ec2c`), and BeamPlasma v0.1.0.dev3
(`b918137e2c7dc2ea1e0295d5bfae1a819b9769ce`). The installed BeamPlasma was built
from a local checkout whose package source matched the tagged source. Other
package versions and the Python version are recorded in the JSON.

## Signs, grids, and provenance

- Positive input toroidal field and plasma current point counterclockwise as
  viewed from above. The BeamPlasma field is ordered `(B_R, B_phi, B_Z)` in
  tesla. Its signed flux is in Wb/rad with B_R = −(∂ψ/∂Z)/R and
  B_Z = (∂ψ/∂R)/R. Its numerical flux grid has shape `(len(Z), len(R))`
  with axes in metres. The diagnostic current frame is co-current positive,
  so the reported I_p is a magnitude and I_ind is a signed remainder.
- Reduced radial profiles use the reduced model's normalized radial grid and
  volume measure. Miller trace edges use minor-radius ratio. Calculated 2D
  trace edges use the square root of normalized poloidal flux. Both BeamPlasma
  providers report operating-point radial profiles in the square root of
  enclosed volume fraction. Birth and pitch use `deposition_rho`. The current
  profiles use their own `rho`. Heating values are MW per bin on the listed
  display-bin edges before smoothing. Scan series retain the native scan
  units, including MW for scan powers and m⁻³ for density.
- The effective plasma and beam parameters are prescribed inputs. The flux,
  axis, and shell volumes come from the selected geometry provider. Births
  are the backend's confined source after prompt and CX losses. Heating bins
  are reconstructed from those births and normalized to the solved channel
  totals. NBCD and bootstrap are model diagnostics evaluated from the solved
  state. `P_delayed` and `P_lost_total` in the scan are derived by HI-FNS.
  JSON `null` records a missing sample or an optional value.
- The scientific results catalog uses `direct` for quantities reported by
  the backend, `derived` for post-processing of reported quantities,
  `approximate` for reconstructed estimates flagged by the adapter, and
  `unavailable` for quantities the backend does not supply. A directly
  reported solver quantity can still reflect a model assumption.

## Comparing changes

The checker compares preset inputs and defaults exactly. It compares numerical
outputs with relative tolerance 1e-7 and absolute tolerance 1e-9 in their
recorded units, and checks missing-sample positions and array structure.
These are regression tolerances for the recorded models and grids.

After an intentional physics change, write a candidate separately, inspect its
differences, and update the reference with the reason and new source revisions.

```sh
python -m benchmarks.stage0_baseline --write /tmp/stage0-candidate.json
diff -u benchmarks/results/stage0-baseline.json /tmp/stage0-candidate.json
```
