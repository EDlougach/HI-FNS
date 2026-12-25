# HI-FNS

**Application v0.3.0** · hotjass **0.9.0** · machine configuration schema **1**

HI-FNS is a Linux desktop application for exploratory tokamak plasma and neutral beam injection (NBI) studies. Use it to compare operating points, scan central electron density, and examine how changes to heating, geometry, fuel composition, and loss assumptions affect a reduced plasma model.

The application solves a coupled or independent zero-dimensional electron and ion power balance, with optional radial profiles. It models two NBI beamlines with H/D/T species, multiple energy components, finite apertures and vertical inclination. Diagnostics cover capture and shine-through, prompt and delayed orbit loss, charge exchange, deposition, fast-ion slowing down, fusion and neutron rates, and current decomposition. The model also includes auxiliary heating, energy-confinement scalings, electron–ion exchange, alpha heating, and simplified rotation.

HI-FNS and HOT-JASS use the same `hotjass` physics library. HI-FNS pins the library to **v0.9.0**. The comparative tests use a HOT-JASS checkout. The desktop launcher runs independently. [HOT-JASS web application](https://github.com/EDlougach/HOT-JASS) · [hotjass physics manual](https://github.com/EDlougach/hotjass/blob/v0.9.0/User_Manual.md)

## Install and launch on Linux

Use a graphical session accessible to Tk, typically X11 or XWayland. You need Bash, Git, Python 3.10 or newer with Tk and `venv`, and network access to install dependencies. Acceptance used Python 3.12.3 and Tk 8.6.14. On Debian or Ubuntu, install the system packages if needed:

~~~bash
sudo apt install git python3 python3-venv python3-tk
~~~

Clone the repository and run the executable launcher from the checkout:

~~~bash
git clone https://github.com/EDlougach/HI-FNS.git
cd HI-FNS
./run_hi_fns.sh
~~~

The launcher creates `.venv` if missing, activates it, attempts a pip upgrade, installs the requirements, and opens HI-FNS. It invokes pip on each launch. The requirements specify CustomTkinter ≥ 5.2.2, Matplotlib ≥ 3.8, NumPy ≥ 1.26, and a hotjass release tag and an exact BeamPlasma commit from their GitHub repositories. Matplotlib supplies Pillow. [requirements.txt](requirements.txt) · [run_hi_fns.sh](run_hi_fns.sh)

For manual setup and launch:

~~~bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python hi_fns_app.py
~~~

After installation, run the last command to start the application directly without the launcher's installation step. For a curated source archive, extract it, enter the extracted directory, and use the same launcher. The archive uses the application's built-in feedback-bar icon.

The launchers install a sibling `BeamPlasma` checkout in editable mode when present. Set `BEAMPLASMA_DIR` to the checkout path to use a different location or folder name. The launchers ignore Python environment variables and user-site packages so the app and its tracking workers use the virtual environment. For manual setup with the sibling checkout, run `.venv/bin/python -m pip install -r requirements-common.txt -e ../BeamPlasma`. Standalone installs use the BeamPlasma pin in `requirements.txt`.

## First calculation

1. A fresh launch opens an unsolved **NEW MACHINE** draft. Enter the missing geometry, field, current, density, and fixed confinement times, then supply heating inputs and press **Run**.
2. To start from representative machine inputs instead, select **PONTE**, **JET**, **ST40**, **ITER**, **T-15MD**, or **TCV**. Selecting a preset resets its inputs and starts a calculation.
3. Use **Operating point** for the central-density diagnostics and **Scan** for the density sweep. After changing inputs, press **Run** and check **Dashboard** and **Assumptions**.
4. Choose **Reduced 0.5D**, **Analytical Miller**, or **Calculated 2D** under **Models** for the operating point. Density scans use Reduced 0.5D.
5. Use **Save input config** to keep editable inputs, including drafts. Choose **HI-FNS JSON** (default) or **HOT-JASS JSON**. **Load input config** reads native HI-FNS inputs and HOT-JASS **Save JSON** files without solving. **Save run record (JSON)** exports a result and its solved inputs. **Load and rerun record (JSON)…** restores the solved inputs and runs them again. The **Results** tab exports the complete scientific snapshot as [JSON or a CSV ZIP](docs/USER_GUIDE.md#scientific-exports) and provides a separate [HOT-JASS NBI_OUT v1 export](docs/USER_GUIDE.md#hot-jass-nbi_out-v1).

## Verification and documentation

Stage 9A verified revision `437242d` in a clean Linux checkout. All **126 paired operating points** agreed with HOT-JASS, with 110 feasible and 16 infeasible in each application, zero mismatches and 608 matching NaN pairs. The launcher, 43 headless tests, HOT-JASS configuration exchange and real Tk acceptance at 1360 × 880 and 1920 × 1080 also passed. The parity benchmark establishes software agreement using the shared physics library. Independent experimental validation requires measured discharges. [v0.2.0 release acceptance report](benchmarks/results/release-acceptance-v0.2.0.md)

The Results tab includes isotope particle balance, fast-ion energy and pressure moments, residence-based spectra and current integration comparisons. Reconstructed diagnostics carry their assumptions and remain separate from native solver quantities. ASTRA-NBI export is deferred until the receiving specification is available. [Model limitations](docs/MODEL_LIMITATIONS.md)

- [User guide](docs/USER_GUIDE.md) · [Detailed manual (Markdown)](docs/HI-FNS_User_Manual.md) · [PDF manual](docs/HI-FNS_User_Manual.pdf)
- [Physical models and applicability](docs/MODEL_LIMITATIONS.md)
- [Machine configuration format, schema, and examples](docs/CONFIGURATION.md)
- [Permanent numerical benchmark](benchmarks/preset_scan.py) · [Tk acceptance suite](benchmarks/release_acceptance.py)
- [Equilibrium upgrade Stage 0 baseline and checks](benchmarks/STAGE0.md)
- [Stage 1 headless profile-case interface](benchmarks/STAGE1.md)
- [Stage 2 equilibrium inputs](benchmarks/STAGE2.md)
- [Stage 3 thermal backgrounds and feedback](benchmarks/STAGE3.md)
- [Stage 4 kinetic handoff](benchmarks/STAGE4.md)
- [Desktop deterministic beam-ion tracking](benchmarks/TRACK.md)
- [Rotation solver, validation, beam-split scan and TGYRO checks](docs/rotation/README.md)
- [Shaped kinetic rotation and JET orbit comparisons](docs/rotation/SHAPING.md)
- [Kinetic midplane rotation and comparison with backtracked protons](docs/rotation/KINETIC.md)
- [Ion-temperature gradients and full deuteron orbits for two JET profiles](docs/rotation/TEMPERATURE_GRADIENT.md)
- [Changelog](CHANGELOG.md) · [Apache 2.0 license](LICENSE)
