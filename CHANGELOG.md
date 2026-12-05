# Changelog

## Unreleased

- Added desktop Track for deterministic beam-ion tracking on Miller and Calculated 2D equilibria, with live partial results and shared controls for both beamlines.
- Kept invalid thermal fusion values unavailable in the desktop results without repeating the Bosch–Hale runtime warning.

## 0.3.0

- Added analytical Miller and calculated 2D equilibrium options to desktop operating points. Reduced 0.5D remains the operating-point default and the density-scan model.
- Added single-step headless profile cases for prescribed thermal profiles and power balance. The equilibrium inputs include G-EQDSK, 1D force balance and current fitting, and prescribed 2D current maps. [Profile cases](benchmarks/STAGE1.md) · [Equilibrium inputs](benchmarks/STAGE2.md)
- Added 2D thermal backgrounds, exported equilibrium and source feedback, and a round-trip example. [Thermal backgrounds and feedback](benchmarks/STAGE3.md)
- Added weighted fast-ion birth export and an optional collisionless guiding-centre and full-orbit reference adapter. [Kinetic handoff](benchmarks/STAGE4.md)
- This release uses hotjass v0.9.0 and pins BeamPlasma to commit `bba9816e787933e309f9e8837c32aaa7db8efc9d`. Machine configuration and profile-case schemas are both version 1.

## 0.2.0 release candidate

Scientific application revision `437242d` passed Stage 9A with hotjass v0.9.0. Native machine configuration schema remains version 1. [Release acceptance](benchmarks/results/release-acceptance-v0.2.0.md)

- Refined result tables, plot labels, Dashboard applicability status and inactive-input guidance. Configuration and solved-result actions have distinct labels. Copy table and scientific exports retain full precision.

- Added unshielded current integrals, signed profile integration residuals, and effective axis q to the Current diagnostic and scientific results.

- Added fast-ion residence spectra to Deposition and Results. Scientific JSON and CSV ZIP include conservative spectrum bins, with optional native residence samples.

- Added **Fast Ions** tables in Results, reconstructed moment plots in Profiles, and a versioned scientific export extension for the solved angular assumption and moments.

- Added **Particle Balance** to Results. Scientific JSON and CSV ZIP include isotope and beam particle budgets, reaction rates, gas equivalents and solved diagnostic settings.

- Added **NBI_OUT v1** in Results with the HOT-JASS v1 grid, pressure conventions and fixed-width records. [Format and limitations](docs/USER_GUIDE.md#hot-jass-nbi_out-v1)

- Added the **Results** tab with scalar, native-grid profile, beam and provenance tables. Scientific JSON and CSV ZIP exports preserve the solved snapshot, including scan data and reasons for unavailable values. [Scientific results and exports](docs/HI-FNS_User_Manual.md#scientific-results)

- Added HOT-JASS JSON as a **Save input config** option with a conversion review. Native schema 1 remains the default. [Export details](docs/CONFIGURATION.md#exporting-to-hot-jass)

- Added HOT-JASS input JSON import through **Load input config**, with conversion review and schema 1 validation. [Import details](docs/CONFIGURATION.md)

- Grouped shared controls under Models and added a common NBI stopping selector. Legacy mixed models remain usable and switching them to one model requires confirmation.
- Renamed the built-in DANTE preset to PONTE to match HOT-JASS. Its physical inputs are unchanged. Legacy files remain readable. [Configuration compatibility](docs/CONFIGURATION.md)

- Deferred the ASTRA-NBI adapter pending the receiving specification.

## 0.1.0

First basic Linux source release of the verified application at revision `81aa8e6`. The HI-FNS application version is independent of the pinned hotjass library version **v0.9.0** and the machine configuration schema **1**. The project has no existing HI-FNS Git tags or application package version to continue.

- Six machine presets and an editable **NEW MACHINE** draft.
- Operating Point and density scan views, ten diagnostic tabs, and solved-result exports.
- Two multi-energy H/D/T beamlines with finite apertures, vertical inclination, signed toroidal directions, and capture, loss, and power accounting.
- Confinement enhancement, assumed q₀, delayed orbit loss, COM correction, auxiliary heating, and plasma current diagnostics.
- Version 1 input-only machine configurations, saved sessions, and compatible modern and legacy run-record import.
- Active-input validation, stale-result warnings, and unavailable-data handling.
- Permanent numerical benchmark and Tk regression suite. [Release verification](benchmarks/results/release-candidate.md)

## Distribution preparation

The next Linux source distribution needs `hi_fns_app.py`, `hot_jass_config.py`, `scientific_results.py`, `hotjass_results.py`, `scientific_results_view.py`, `scientific_results_export.py`, `nbi_out_export.py`, `particle_balance.py`, and `fast_ion_moments.py`, alongside `run_hi_fns.sh` and `requirements.txt`. Add these modules to the next curated manifest. The v0.1.0 inventory documents that release.

Use a Linux source release with the existing launcher for the first distribution. The curated distribution includes the license, source, requirements, current Markdown documentation and examples. The application uses its built-in feedback-bar icon. The launcher installs the shared library from its Git tag and resolves GUI dependencies from their declared minimum versions. The [verified environment](benchmarks/results/release-candidate.md) is a reference for a tested dependency lock if exact installation repeatability is needed.

HI-FNS and the installed hotjass distribution include Apache 2.0 license texts. Preserve applicable license and attribution notices when redistributing source or bundled dependencies. The NBI_OUT adapter retains the BSD 3-Clause notice from HOT-JASS. Before making a curated binary or offline bundle, inventory direct and transitive dependencies and their bundled license files, including Tcl/Tk if shipped. Confirm redistribution permissions for the project logo and presentation or video assets separately. The repository has no tracked NOTICE or asset-specific attribution inventory. The source archive also contains historical presentation files, including office lock files. The curated archive omits historical files, third-party branding, and media pending confirmation of redistribution permissions. [HI-FNS license](LICENSE) · [Apache 2.0 terms](https://www.apache.org/licenses/LICENSE-2.0)

## Release checklist

- [x] Record the accepted application revision, clean HOT-JASS reference, and library version.
- [x] Run the permanent numerical benchmark, real Tk acceptance checks, and standalone Linux installation.
- [x] Preserve current installation instructions, user documentation, and tested configuration examples.
- [x] Approve HI-FNS version 0.1.0.
- [x] Check the curated archive and exclude assets with unresolved permissions.
- [ ] If distributing bundled packages, complete the dependency license inventory and verify the bundle on a clean Linux environment.
- [ ] Tag and publish after release approval.
