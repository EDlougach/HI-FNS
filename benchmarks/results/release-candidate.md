# HI-FNS Stage 7A release-candidate verification

**30 November 2026. Recommendation — accept revision 81aa8e6 as the basic Linux desktop release candidate for the tested workflows and documented model domain.** No release blocker was found. One geometry caption is slightly clipped at 1360 × 880. The candidate keeps the existing application code, presets, solver settings, and benchmark tolerances.

## Repository and environment

| Source | Revision and status at the start of acceptance | Source SHA-256 |
|---|---|---|
| HI-FNS | 81aa8e63923508c239f98afeb63a1fc266039b36, main at origin/main. Tracked tree clean with a pre-existing untracked HI-FNS.code-workspace. | `hi_fns_app.py` 33bdbe209324e1fcc60c36fb4c4066976f08f442bbdd07b688f325c751e9506e |
| HOT-JASS clean reference | 69650add8f93ed2b10600d43afd39719dcfb3c67, clean temporary clone | `app.py` abdb9ada9349367ec64c816ca4d59bc0b86d440a8481ad1b2ce6e61a7923d906 |
| HOT-JASS local reference | Same HEAD. Pre-existing app.py changes concern Panel session cleanup. The checkout also contained five untracked entries. | `app.py` f7fec1aa833ea94f22180c851e062da37dfc4723a1df0b5fda9eff55cd917619 |
| Shared hotjass | v0.9.0, installed from e36ec60b3c33756d3a5076e6ec057fa4e7e3ec2c. Both application environments reported the same library commit. | 212610f763cca4aa693540d2fbe27ffdb4b754ff190740edbb5e4344a3b9488a |

The library SHA-256 covers the sorted top-level installed hotjass Python modules, concatenating each file name, NUL byte, contents, and NUL byte. This fingerprint matched in the existing HI-FNS environment and the freshly installed one.

| Dependency | Existing HI-FNS environment | Fresh launcher installation |
|---|---:|---:|
| Python | 3.12.3 | 3.12.3 |
| Tcl/Tk | 8.6.14 | 8.6.14 |
| hotjass | 0.9.0 | 0.9.0 |
| NumPy | 2.5.2 | 2.5.5 |
| Matplotlib | 3.11.1 | 3.11.2 |
| CustomTkinter | 6.0.0 | 6.0.0 |
| Pillow | 12.3.0 | 13.0.0 |
| pip | 26.3 | 26.3 |

The Linux shell launcher needs Bash, Python with venv and Tk, a graphical display accessible to Tk, and Git and network access for its pip installation step. The application and pinned library require Python 3.10 or later with compatible dependencies. Acceptance used Python 3.12.3. The launcher passed Bash syntax checking, explained the display requirement when run without a display, and created a working .venv in a fresh source archive. It launched the Tk window from a different working directory using that archive's .venv. Both environments passed pip check.

An installed application can be started directly with the .venv Python interpreter. Application modules, the packaged compatibility import, and the repository-relative logo resolved in the standalone archive without Panel, Stage 6 temporary files, or a HOT-JASS checkout in the runtime path. The app stores session preferences under the user's home directory. The comparative benchmark takes the HOT-JASS source path separately.

## Numerical acceptance

The permanent preset scan ran against the clean HOT-JASS revision and the local HOT-JASS working tree. A third run used the fresh launcher environment with the clean reference. The three runs produced identical metrics using the existing 21-point grids and tolerances (absolute 0, relative 1e-12).

| HI-FNS / HOT-JASS preset | Paired operating points | Feasible in each app | Infeasible in each app |
|---|---:|---:|---:|
| DANTE / PONTE | 21 | 13 | 8 |
| ITER | 21 | 21 | 0 |
| JET | 21 | 21 | 0 |
| ST40 | 21 | 18 | 3 |
| T-15MD | 21 | 21 | 0 |
| TCV | 21 | 16 | 5 |
| **Total** | **126** | **110** | **16** |

There were **zero input and output mismatches**, with maximum absolute and relative numerical differences both **0**. Each run compared 206,826 finite values and matched 608 NaN pairs, zero positive infinity pairs, and zero negative infinity pairs.

Representative Stage 6C–6E reruns matched the clean reference for confinement enhancement and q0, signed field and current with co- and counter-current injection, delayed loss factors and COM correction, H/D/T and multi-energy NBI, finite aperture and signed tilt, and current scalars and radial profiles. The signed sweep covered 24 cases, the delayed-loss and COM sweep covered 12, and the aperture sweep covered 10. Maximum injected-power closure, useful birth-power closure, and birth-profile normalization errors were each 3.73e-9 W. Maximum current decomposition error was 4.66e-10 A, and the maximum NBI current profile integral error was 1.16e-10 A.

The new Tk regression suite exercised the real input mapping and exact editable configuration and effective-model equality on a signed D/T case with multi-energy NBI, delayed losses, COM correction, and independently inclined beamlines. Its injected-power closure error was 1.16e-10 W. Birth-power closure, radial birth-power normalization, and current decomposition errors were zero at the reported precision.

These are cross-application and internal consistency checks using the same library. Independent experimental validation compares predictions with measured tokamak discharges. The user manual describes the separate machine-specific validation scope. [User manual](../../docs/HI-FNS_User_Manual.md)

## Tk acceptance

Real Linux Tk was exercised under Xvfb at 1360 × 880 and 1920 × 1080. The suite drives the existing widgets and file actions, supplies test paths in place of native file choosers, and uses isolated settings directories.

- Fresh startup opened an unsolved NEW MACHINE. A saved incomplete draft reloaded, accepted the missing data, and solved. All six preset buttons reset deliberately altered settings and started feasible nominal solves.
- Operating Point and Scan both ran. All ten diagnostic tabs, both Deposition views, and the combined, waterfall, Sankey, and pie Power Flow views rendered. Asymmetric apertures, signed directions, and opposing tilts were visible with equal physical scales.
- Configuration round trips were exact. Rejected active values and an invalid draft configuration left results intact. Inactive stored settings survived loading. Modern and legacy run records restored the expected effective settings.
- Editing and loading inputs displayed the stale-result notice across both tab sets. Current evaluation was lazy, reused the old cache while edits were pending, and refreshed after a new solve. Infeasible results displayed unavailable diagnostics and recovered after a valid solve.
- Window-manager close and a new process preserved both unsolved and solved settings. The solved session resumed its calculation.

The normal-font rerun produced no Tk callback exceptions or Matplotlib aspect-limit warnings. Inspection found a small right-edge crop on the note below the poloidal beam plot at 1360 × 880. The ray markers, legends, controls, and four shine-through selector labels remained readable. The note was fully visible at 1920 × 1080. The earlier restricted-sandbox run produced font and cache permission messages from dependencies. Those messages were absent in the normal-font rerun.

## Physical applicability and remaining limits

- A feasible in-range operating point returned finite fusion quantities. An infeasible point showed the solver reason and unavailable diagnostics. A feasible point outside the thermal reactivity fit range remained distinguishable from either case through Assumptions.
- The documented D–D fit covers local ion temperatures of 0.2–100 keV. A numerically feasible extrapolation at 431.9 keV still produced finite fusion quantities and was flagged in Assumptions. In the 1077.2 keV test, the shared D–D neutron branch produced the known runtime warning and unavailable fusion quantities. Dashboard and Fusion displayed N/A, Scan left gaps, and strict JSON exported null. The shared warning was emitted unchanged.
- Aggregate prompt orbit loss still uses the beam axis. Consistent ST birth profiles weight survival over rays. The along-chord preview represents the full-energy axis, and radial birth power is upstream of delayed losses.
- The Current tab decomposes prescribed Ip. The shared library integrates bootstrap current on a finer edge-clustered grid than the displayed profile samples. Integrating the plotted bootstrap samples can differ from the reported scalar.
- Optional follow-up work includes fitting the small-window caption, marking physical applicability on the Dashboard, testing other desktop platforms, recording a release dependency lock, and expanding independent discharge comparisons.

## Reproduce

From the HI-FNS checkout after installing requirements, use a clean HOT-JASS checkout at the reference revision for the first command. Both test programs exit nonzero on failure. The selected Stage 6 regressions are self-contained in the Tk suite. The available Stage 6 folders supplied scripts from 6B–6G. The 6A preset findings were checked through the final effective-input comparisons. [Tk regression suite](../release_acceptance.py)

~~~bash
.venv/bin/python -B benchmarks/preset_scan.py --hot-jass /path/to/clean/HOT-JASS \
  --out-dir /tmp/hi-fns-parity
xvfb-run -a -s '-screen 0 1920x1080x24' \
  .venv/bin/python -B -m benchmarks.release_acceptance
bash -n run_hi_fns.sh
.venv/bin/python -m pip check
git diff --check
~~~

Use `--case presets`, `--case workflow`, or `--case applicability` to rerun groups independently. Add `--screenshots` followed by an output directory to capture the workflow layouts. The core workflow and applicability cases use the production 21-point scan. Repetitive preset-button and record/recovery checks use five scan samples in the test harness and run the actual solver. The permanent numerical benchmark retains its full grids.

## Repository changes

- Added `benchmarks/release_acceptance.py` for the retained regression cases.
- Added `benchmarks/results/release-candidate.md` for this record.
