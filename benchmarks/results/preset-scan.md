# HI-FNS and HOT-JASS density-scan regression

- hotjass 0.9.0
- HI-FNS commit `0f6c3db35c0d6aaacb581724fdfaecfa99373a0f`
- HOT-JASS commit `69650add8f93ed2b10600d43afd39719dcfb3c67`
- Absolute tolerance 0, relative tolerance 1e-12.
- Linear 21-point grids use each HI-FNS preset’s scan bounds.
- Fresh web controls for every preset. JET and TCV require automatic centre-post radius and electron–ion exchange on.
- Both application input paths ran headlessly against the same installed library.
- Compared all scan outputs and raw operating-point fields, including profiles and infeasible states. Matching NaNs and same-sign infinities count separately.

| Preset | Density bounds (m⁻³) | HI-FNS feasible | HOT-JASS feasible | Points with radial profiles | Max abs. | Max rel. |
|---|---:|---:|---:|---:|---:|---:|
| DANTE / PONTE | 1.00e+19–1.50e+20 | 13/21 | 13/21 | 13 | 0 | 0 |
| ITER | 5.00e+19–1.50e+20 | 21/21 | 21/21 | 21 | 0 | 0 |
| JET | 2.00e+19–1.00e+20 | 21/21 | 21/21 | 21 | 0 | 0 |
| ST40 | 1.00e+19–1.00e+20 | 18/21 | 18/21 | 18 | 0 | 0 |
| T-15MD | 1.00e+19–1.00e+20 | 21/21 | 21/21 | 21 | 0 | 0 |
| TCV | 5.00e+18–1.00e+20 | 16/21 | 16/21 | 16 | 0 | 0 |

126 paired operating points. 110 feasible in HI-FNS and 110 feasible in HOT-JASS.
206826 finite numerical comparisons, 608 matching NaN pairs, 0 matching +∞ pairs and 0 matching −∞ pairs.
0 input and 0 output mismatches.

Maximum absolute errors use each output’s native units. The JSON report includes the full density grids, per-point feasibility and reasons, and mismatch examples.

## Reproduce

Run from the HI-FNS checkout with its Python environment. The command exits nonzero on a mismatch.

```bash
.venv/bin/python benchmarks/preset_scan.py --hot-jass ../HOT-Jass_web --out-dir benchmark-results
```
