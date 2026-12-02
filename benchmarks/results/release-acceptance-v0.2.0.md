# HI-FNS v0.2.0 release acceptance

Stage 9A passed for HI-FNS `437242dd7fbce433148cdde7c9d3cb91be2f1018`. It used the committed HOT-JASS reference `69650add8f93ed2b10600d43afd39719dcfb3c67`. Both checkouts were clean and detached. The scientific application was frozen for verification.

| Item | Tested environment |
|---|---|
| Runtime | Linux, Python 3.12.3, Tk 8.6.14, Xvfb for real Tk |
| Desktop dependencies | CustomTkinter 6.0.0, Matplotlib 3.11.2, NumPy 2.5.5, Pillow 13.0.0 |
| Physics | hotjass v0.9.0, installed from the pinned tag at commit `e36ec60b3c33756d3a5076e6ec057fa4e7e3ec2c` |
| HI-FNS entry point SHA-256 | `fa7122acf9ea2b2373eb1c8293827b12f00018b0c580c630542498c7f5559461` |
| HOT-JASS entry point SHA-256 | `abdb9ada9349367ec64c816ca4d59bc0b86d440a8481ad1b2ce6e61a7923d906` |
| Formats | Machine configuration schema 1, independent scientific results schema 1, HOT-JASS NBI_OUT v1 |

## Numerical verification

All 126 paired points used the permanent benchmark's unchanged tolerances (atol 0, rtol 1e-12). Both applications returned 110 feasible and 16 infeasible points. There were 206,826 finite output comparisons, 608 matching NaN pairs, zero input or output mismatches, and zero maximum observed absolute and relative numerical difference. No infinities were paired.

| Preset | Feasible / tested in each application |
|---|---:|
| PONTE | 13 / 21 |
| ITER | 21 / 21 |
| JET | 21 / 21 |
| ST40 | 18 / 21 |
| T-15MD | 21 / 21 |
| TCV | 16 / 21 |

The 43 headless tests passed, including signed multi-energy beams, delayed survival, infeasible and flat cases, native grids, export precision and masks, current integrals, H/D/T particle ledgers, fast-ion angular limits and conservative spectra. The native six-preset test reported a maximum radial birth residual of 1.86e-9 W and zero current decomposition residual. The non-default Tk workflow reported zero injected-power and birth-power closure errors, a radial birth residual of 1.16e-10 W and zero current closure error. The six-preset reconstructed energy-pressure identity residual was at most 2.91e-10 J/m³ locally and 1.16e-10 J after integration.

Bidirectional HOT-JASS configuration tests passed for all presets and representative custom cases. Physically equivalent inputs gave exact operating-point agreement. A deliberately rounded H/D/T example gave a fusion power difference of −0.0752 W from the applications' different normalization conventions. The four optional saved web examples were absent from the clean reference. Generated preset, custom and legacy fixtures were exercised.

NBI_OUT v1 files were byte-identical to the reference writer for the six presets and tested custom cases, including flat and infeasible points. Compatibility preserves the reference approximations. Examples include ITER's legacy WFAST minus native stored energy of about 0.788 MJ and PONTE's integrated CUBM minus IBM of about 592 A. These are legacy diagnostic differences.

## Desktop acceptance

The Linux launcher created its virtual environment, installed dependencies and opened HI-FNS under Xvfb. Dependency, Python syntax, shell syntax and Git diff checks passed. The full Tk suite and focused Stage 8G.2 checks passed at 1360 × 880 and 1920 × 1080. Coverage included fresh drafts, all presets, stale and infeasible results, current caching, mixed stopping, configuration and run records, saved sessions, plot layouts, clipboard precision and scientific exports. The high-temperature fusion case retained N/A in the GUI and JSON null. CustomTkinter used fallback drawing because the sandbox blocked font installation, and Tk emitted non-fatal variable cleanup warnings during the full suite.

[Dashboard capture](../../docs/figures/v0.2.0-dashboard.png) · [Scientific spectra capture](../../docs/figures/v0.2.0-results-spectra.png)

## Reproduce

From the HI-FNS checkout, with a sibling HOT-JASS checkout at the reference revision:

```bash
./run_hi_fns.sh
.venv/bin/python -m pip check
.venv/bin/python -B benchmarks/preset_scan.py --hot-jass ../HOT-Jass_web --out-dir benchmark-results
.venv/bin/python -B -m unittest -v \
  benchmarks.scientific_results_acceptance benchmarks.scientific_export_acceptance \
  benchmarks.nbi_out_acceptance benchmarks.particle_balance_acceptance \
  benchmarks.fast_ion_moments_acceptance benchmarks.fast_ion_spectra_acceptance
xvfb-run -a -s '-screen 0 1920x1080x24' .venv/bin/python -B -m benchmarks.hot_jass_import --hot-jass ../HOT-Jass_web
xvfb-run -a -s '-screen 0 1920x1080x24' .venv/bin/python -B -m benchmarks.release_acceptance
```

This acceptance establishes numerical agreement between applications using the shared library, plus software regression coverage. Independent experimental validation requires comparison with measurements. ASTRA-NBI export is deferred pending the receiving specification. [Model limitations](../../docs/MODEL_LIMITATIONS.md)
