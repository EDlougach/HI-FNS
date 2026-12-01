# HI-FNS

**0.2.0 development** · Latest release **0.1.0** · hotjass **0.9.0** · machine configuration schema **1**

HI-FNS is a Linux desktop application for exploratory tokamak plasma and neutral beam injection (NBI) studies. Use it to compare operating points, scan central electron density, and examine how changes to heating, geometry, fuel composition, and loss assumptions affect a reduced plasma model.

The application solves a coupled or independent zero-dimensional electron and ion power balance, with optional radial profiles. It models two NBI beamlines with H/D/T species, multiple energy components, finite apertures and vertical inclination. Diagnostics cover capture and shine-through, prompt and delayed orbit loss, charge exchange, deposition, fast-ion slowing down, fusion and neutron rates, and current decomposition. The model also includes auxiliary heating, energy-confinement scalings, electron–ion exchange, alpha heating, and simplified rotation.

HI-FNS and HOT-JASS use the same `hotjass` physics library. HI-FNS pins the library to **v0.9.0**. A HOT-JASS checkout is needed only for the comparative benchmark. [HOT-JASS web application](https://github.com/EDlougach/HOT-JASS) · [hotjass physics manual](https://github.com/EDlougach/hotjass/blob/v0.9.0/User_Manual.md)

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

The launcher creates `.venv` if missing, activates it, attempts a pip upgrade, installs the requirements, and opens HI-FNS. It invokes pip on each launch. The requirements specify CustomTkinter ≥ 5.2.2, Matplotlib ≥ 3.8, NumPy ≥ 1.26, and the pinned Git dependency. Matplotlib supplies Pillow. [requirements.txt](requirements.txt) · [run_hi_fns.sh](run_hi_fns.sh)

For manual setup and launch:

~~~bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python hi_fns_app.py
~~~

After installation, run the last command to start the application directly without the launcher's installation step. For a curated source archive, extract it, enter the extracted directory, and use the same launcher. The archive uses the application's built-in feedback-bar icon.

## First calculation

1. A fresh launch opens an unsolved **NEW MACHINE** draft. Enter the missing geometry, field, current, density, and fixed confinement times, then supply heating inputs and press **Run**.
2. To start from representative machine inputs instead, select **PONTE**, **JET**, **ST40**, **ITER**, **T-15MD**, or **TCV**. Selecting a preset resets its inputs and starts a calculation.
3. Use **Operating point** for the central-density diagnostics and **Scan** for the density sweep. After changing inputs, press **Run** and check **Dashboard** and **Assumptions**.
4. Use **Save config** to keep editable inputs, including drafts. Choose **HI-FNS JSON** (default) or **HOT-JASS JSON**. **Load config** reads native HI-FNS inputs and HOT-JASS **Save JSON** files without solving. **Run record (JSON)** exports a result and its solved inputs. **Load run record (JSON)...** restores the solved inputs and runs them again. The **Results** tab exports the complete scientific snapshot as [JSON or a CSV ZIP](docs/USER_GUIDE.md#scientific-exports) and provides a separate [HOT-JASS NBI_OUT v1 export](docs/USER_GUIDE.md#hot-jass-nbi_out-v1).

## Verification and documentation

For v0.1.0, application revision `81aa8e6` matched HOT-JASS at all **126 paired operating points**, with 110 feasible and 16 infeasible points in each application. Input and output mismatch counts and maximum numerical differences were zero. There were 608 matching NaN pairs. Acceptance also covered non-default models, real Tk at 1360 × 880 and 1920 × 1080, and a standalone launcher install. The comparison measures numerical agreement with the shared library. Experimental validation requires comparisons with measured discharges. [Release-candidate report](benchmarks/results/release-candidate.md)

- [User guide](docs/USER_GUIDE.md) · [Detailed Markdown manual](docs/HI-FNS_User_Manual.md)
- [Physical models and applicability](docs/MODEL_LIMITATIONS.md)
- [Machine configuration format, schema, and examples](docs/CONFIGURATION.md)
- [Permanent numerical benchmark](benchmarks/preset_scan.py) · [Tk acceptance suite](benchmarks/release_acceptance.py)
- [Changelog](CHANGELOG.md) · [Apache 2.0 license](LICENSE)
