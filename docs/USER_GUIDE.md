# HI-FNS v0.2.0 user guide

Physics library hotjass v0.9.0 · Machine configuration schema 1

[User guide on NBI coupling](HI-FNS_NBI_Coupling_User_Guide.pdf) covers manual equilibrium feedback, profile reuse, and a reproducible 10 MW PONTE example.

## Start a calculation

The left input rail scrolls independently and its sections collapse. The right side displays results. **Aa** adjusts the interface scale. **Operating point** and **Scan** select the result view. Both use the same input validation and calculate the central point and density scan when you press **Run**.

- **NEW MACHINE** starts an unsolved, editable draft. Give it a **Machine name** and fill in the major and minor radii, signed field and current, central density, and fixed electron and ion confinement times if using **Fixed tauE (input)**. Choose the sources of heating and fill the active beam inputs as needed. The draft starts with pure D, zero heating powers, and a generic scan interval.
- Select **PONTE**, **JET**, **ST40**, **ITER**, **T-15MD**, or **TCV** to reset the rail to that preset and run it automatically. After changing a value, press either **Run** button to apply the edits.
- The application opens on **Beam → Geometry** and restores saved rail inputs at startup and resets the equilibrium to Reduced 0.5D and both beam apertures to one ray. A previously solved, unchanged session can resume its calculation automatically. An unsolved draft awaits **Run**.

## Enter and check inputs

| Section | Inputs and conventions |
|---|---|
| **Presets** | **NEW MACHINE**, six presets, **Machine name**, **Load input config**, and **Save input config**. |
| **Plasma** | Enter R₀ and a in m with 0 < a < R₀, elongation, triangularity, effective charge, and centre-post radius. A nonpositive centre-post entry uses R₀ − a. Set signed B₀ in T and Iₚ in MA. Positive means counter-clockwise viewed from above. Enter central density and scan bounds in m⁻³. |
| **Assumed q0** | In **Plasma**, q0 is a dimensionless input to orbit and current evaluation. Its range is 0.3 to 20. |
| **Plasma profiles and fuel** | **profile-corrected 0-D** uses on-axis density and the entered peaking exponents for density and temperature. A negative ion-temperature exponent uses the electron exponent. Flat mode treats the profiles as uniform. H/D/T fractions refer to thermal fuel. With H present, the sum must be within 0.0001 of one. A positive D/T-only sum is normalized. Assumptions and Summary report the effective mix. |
| **NBI-1 / NBI-2** | Each line has H, D, or T species, injected power in MW, full energy in keV, and **E power [%]**, **E/2 power [%]**, and **E/3 power [%]**. Shares must total 100% within 0.01 percentage points and are normalized when expanded. **Injection vs Ip** selects co- or counter-current relative to the signed plasma current. |
| **Beam geometry** | Enter **Tangent R_t [m]** and **Tangent Z_t [m]**, full aperture width and height in m, and **Vertical tilt [deg]**. Positive tilt rises along travel. Zero width and height select a pencil beam. The **Beam → Geometry** view shows the axes, schematic envelopes, and representative traced rays. |
| **Equilibrium** | The first selector in **Models** applies to the operating point. **Reduced 0.5D** is the default. **Analytical Miller** and **Calculated 2D** use BeamPlasma. The density scan uses **Reduced 0.5D**. |
| **NBI stopping model** | In **Models**, choose **Riviere**, **Janev**, **Suzuki**, or **Manual** for both beams. **Manual** uses each beam’s own **Manual shine-through frac** entry for prescribed capture. |
| **Models** | Choose **Fixed tauE (input)**, **Kaye NSTX L-mode**, **Kaye NSTX H-mode**, or **IPB98(y,2) ELMy H-mode**. For a scaling, **Confinement enhancement h** sets H = 1 + h and multiplies the scaling by H. The range of (h) is −0.5 to 1.5. Fixed times use seconds. |
| **Orbit and CX losses** | Enable **First-orbit loss** and choose the large-aspect, ST mean-shift, ST pitch-resolved, or ST P_phi orbit-boundary model. **Delayed orbit loss k** ranges from 0 to 3, with 0 off and 1 nominal. **CX-loss model** offers **Manual fraction**, **Manual n0/ne**, and **Penetration (n0_LCFS/ne)**. |
| **Rotation** | Between **Models** and **Aux heating**, choose **Off**, **Manual v_phi**, **Momentum balance**, **Native 1D**, **Parra intrinsic**, or **Native 1D + Parra**. Both Native 1D modes take positive momentum diffusivity, signed momentum pinch (negative is inward), and either an edge angular rotation or an optional edge radial electric field. |
| **Fusion** | **Centre-of-mass beam cross-sections** in **Models** changes the D–D and D–T beam-target and enabled beam–beam calculations. The thermal reactivity fit follows its own temperature convention. |
| **Aux heating (ECRH / ICRH)** | Powers are in MW. ECRH assigns the remainder of its electron fraction to ions. For active ICRH, the two fractions must sum to one within 0.0001. **e-i equipartition** and **alpha self-heating** are in **Models**. |

Dimmed entries retain their values when a selected model or zero source power makes them inactive. A blank source power means off. Legacy files with distinct stopping models show **Mixed (legacy)** and retain both choices even while one beam is off. Choosing a common model for a mixed pair requires confirmation. Validation rejects malformed, non-finite, and out-of-range active inputs with specific messages beside **Run**. Fix those entries and rerun. Infeasibility is a solver outcome reported in **Dashboard** and **Assumptions**. Missing quantities appear as **N/A** or gaps in scan plots. [Model applicability](MODEL_LIMITATIONS.md)

The standard HI-FNS installation includes the pinned BeamPlasma release from `requirements.txt`.

**Analytical Miller** uses nested D-shaped surfaces. **Calculated 2D** solves a fixed-boundary equilibrium with a prescribed current-density profile. Both trace each beam energy component through the selected equilibrium, use the existing stopping model at its 10 keV reference temperature, and apply the configured analytical orbit and CX losses. Operating-point profiles use ρ = √(enclosed volume / total volume). Current-drive and bootstrap diagnostics use the selected field and poloidal areas with the reduced Cordey and Sauter formulas.

## Read the results

| View | Tab | Use |
|---|---|---|
| Operating point | **Dashboard** | Numerical feasibility, thermal fit applicability, temperatures, densities, heating and losses, fusion, and neutron rates. Q uses injected NBI power. |
| Operating point | **Beam** | **Geometry** shows the tokamak top view and plasma cross-section. **Deposition and spectra** shows beam-axis attenuation, radial confined birth, electron and ion heating, and the residence spectrum. |
| Operating point | **Profiles** | Radial electron, fast-ion, and thermal-ion densities, temperatures, and thermalization. |
| Operating point | **Current** | Prescribed Iₚ, per-line and total NBI-driven current, bootstrap and non-inductive current, required inductive remainder, efficiency, shielding, and radial diagnostics. Positive diagnostic current flows along Iₚ. Efficiency uses injected NBI power. |
| Operating point | **Rotation** | Native 1D shows a 2×2 view of angular rotation, θ-averaged toroidal velocity, angular-velocity shear, and cumulative signed co-, counter- and net torque. The R–Z velocity map shows flux contours and the magnetic axis. Manual and 0D modes report one bulk velocity. |
| Operating point | **Fusion** | Thermal, beam-target, and enabled beam–beam fusion contributions, plus radial thermal and beam-target fusion power density. **Neutron source and first wall** shows the neutron source density map, wall loading, and poloidal profiles of normal current and scalar flux. |
| Operating point | **Power** | NBI accounting as **all**, **waterfall**, **sankey**, or **pie**. Distinguishes prompt losses, delayed losses, and net heating. |
| Operating point | **Results** | Scalars, Profiles, Beams, Provenance, Particle Balance and Fast Ions tables, with Copy table and scientific exports. |
| Operating point | **Assumptions** | Effective settings and normalizations, feasibility details, applicability warnings, and links for the rotation model used in the last calculation. |
| Operating point | **References** | Citations for the solved models and preset where available. |
| Scan | **Scan** | Selected quantities against central density over the entered interval. |
| Scan | **Summary** | Multi-panel density sweep and solved inputs. Export with **Summary PNG** or **Summary PDF**. |

**Beam → Geometry** shows the poloidal cross-section with a magnetic-axis marker. **Reduced 0.5D** shows the D-shaped boundary. **Analytical Miller** adds normalized poloidal-flux contours. **Calculated 2D** shows signed poloidal flux in Wb/rad with a color scale and flux contours.

**Current** evaluates on first view of a solved result and reuses its cache until a new result is available. The inductive remainder can be negative, and the decomposition uses the prescribed total current.

For **Native 1D**, click **Run**. If **Models** is set to **Reduced 0.5D**, Run switches the operating point to **Analytical Miller**. You can also select **Calculated 2D**. HI-FNS builds the steady rotation solution from its equilibrium, thermal profiles and signed beam deposition. The radial axis uses normalized poloidal flux. The R–Z view uses the same solution to evaluate vφ = RΩφ. The radial velocity uses a uniform geometric poloidal angle about the magnetic axis. Positive rotation is co-current. Native rotation quantities appear under **Results → Scalars → Rotation** and on the rotation grids in **Results → Profiles**. **Assumptions** lists the transport settings and source limits, and **References** links to the solver documentation.

Select **Radial electric field** in the **Rotation** tab to plot the main-ion pressure-gradient, toroidal-flow, poloidal-flow, and total contributions at the outboard magnetic midplane. The plot uses kV/m and positive values point outward. Positive poloidal velocity is along the geometric toroidal unit vector crossed with the outward normal. The poloidal velocity is a prescribed constant and defaults to zero. HI-FNS converts its co-current-positive angular velocity to the geometric toroidal convention for the force balance.

Select **Mach number** for the signed radial profile. HI-FNS divides the θ-averaged toroidal velocity by the local isothermal ion sound speed, √[e (Tₑ + Tᵢ)/mᵢ] with temperatures in eV and the fuel-composition-weighted mean ion mass. Positive is co-current. Results include the profile and peak absolute value. Manual and 0D momentum-balance modes report a bulk Mach number using the bulk temperatures.

Leave **Edge Eᵣ [V/m] (optional)** blank to use the edge angular velocity. Enter an independently supplied outward-positive field at the last closed flux surface to infer the edge angular velocity. The conversion takes the pressure derivative per unit charge density from the last interior shell centre and applies the edge magnetic geometry. It works with both Native 1D modes and both resolved equilibria. With NBI off, the pressure and any prescribed flow still contribute. The readout shows signed beam torque power, the sum of shell beam torque times angular velocity, as a diagnostic. The power is calculated after the rotation solve and has no feedback into the thermal calculation.

The native calculation assigns the angular momentum of confined beam births locally. It omits return-current torque, delayed losses and post-birth orbit redistribution. Native 1D runs after the operating-point solve with stationary-target reactivity.

For **Parra intrinsic**, set both NBI powers to zero and supply auxiliary heating as needed for a feasible operating point. Use an ion-temperature profile with radial variation. Run uses Analytical Miller when the input equilibrium is Reduced 0.5D. The model applies the hollow-profile scaling locally to the solved ion temperature, with zero edge velocity and no pedestal correction. It uses −18 (km/s)·MA/keV multiplying the temperature difference divided by the plasma-current magnitude in the co-current-positive convention. This radial extension and the use of the LCFS as the reference are HI-FNS assumptions. The published fit covers core differences in selected hollow profiles. [Parra et al. (2012), open preprint](https://arxiv.org/abs/1108.6106)

**Native 1D + Parra** adds the zero-edge intrinsic estimate to the Native 1D response on the same solved thermal and equilibrium background. The prescribed edge rotation applies once to the combined result. The radial velocity plot and Results show the two contributions and the total. The R–Z velocity map shows the total, and the torque map shows only enclosed NBI torque. This superposition keeps transport coefficients and the thermal background fixed and does not model feedback from the combined flow. With NBI and edge velocity set to zero, it recovers the Parra profile up to radial sampling.

**Manual v_phi** uses the prescribed bulk toroidal velocity in m/s. **Momentum balance** computes a bulk velocity and net NBI torque using a positive ratio of momentum confinement time to ion energy confinement time. Both models show their scalar results in **Rotation** and **Results → Scalars → Rotation**. Positive velocity is co-current.

The **Assumptions** buttons and the **References** entries follow the last calculated rotation model. Native 1D and Parra each link to their own source, and the combined model shows both. To arrange external verification, share the [Stage 6 benchmark handoff](rotation/TGYRO.md#files-to-request-from-run-teams).

## Save inputs and results

- **Save input config** defaults to **HI-FNS JSON**, an input-only version 1 file that preserves inactive values and draft blanks. Select **HOT-JASS JSON** in the file type list to export editable inputs for the web app. Review any conversion differences before saving. **Load input config** also recognizes HOT-JASS **Save JSON** files and shows conversion notes for confirmation. Both formats await **Run**. [Configuration exchange details](CONFIGURATION.md)
- **Save run record (JSON)** exports the last solved result and the model inputs used for it. **Load and rerun record (JSON)…** restores those inputs and runs again. Keep the HI-FNS revision and installed library version with a record you intend to reproduce.
- **Inputs changed. Press RUN to update the results.** appears above the active tab when the rail has edits awaiting a calculation. Results and exports refer to the last completed run. [Configuration format and examples](CONFIGURATION.md)

### Scientific exports

In **Results**, choose **Scientific JSON** or **Scientific CSV (ZIP)**. Both export the complete solved snapshot, including other Results views and density scan data when available. They also work for infeasible points with partial results. The export records whether the current rail differs from the solved inputs. Exporting reuses the cached result and current diagnostic. Result-dependent buttons are disabled until a result is available. Tables display floating-point values to seven significant digits. Copy table and scientific exports retain full numerical precision.

- **JSON** stores the independent scientific results schema version under `result.schema_version`. The `result` object includes solved inputs, model identifiers, grids, units, numerical metadata, quantities and masks. Missing and non-finite quantities use `null` with availability and reason fields. `export.inputs_stale` records the stale state.
- **CSV** writes a single ZIP with `manifest.json` and UTF-8 tables under `tables/`. Scalars, beamlines, components, profiles and multidimensional quantities are grouped by their ordered native dimensions and grid IDs. The manifest contains the original coordinates and integration weights and lists every table, quantity and shape. Each table uses zero-based `index_<dimension>` columns into the native grid. Read `value_json` as a JSON value to preserve precision, text, booleans and nulls. `sample_status` gives the effective sample state, and `mask_json` preserves the explicit per-sample flag. An unavailable whole quantity has one row with `row_kind=unavailable`. Grid locations and quantity normalization identify point samples and integrated values. No resampling occurs.

Use scientific exports for analysis or sharing. **Load and rerun record (JSON)…** uses the separate HI-FNS run-record format.

### Particle Balance

Expand **Particle balance diagnostics** at the bottom of the input rail. Set the particle confinement multiplier (0.01–1000, default 2.0) and effective gas temperature in kelvin (positive, default 273.15 K), then press **Run** to include the assumptions in the next solved snapshot. The multiplier acts on the solved electron energy confinement time. Presets and NEW MACHINE reset both fields. [Configuration settings](CONFIGURATION.md#particle-balance-settings)

In **Results → Particle Balance**, use **Species**, **Beamlines**, **Energy components**, **Reactions** or **Assumptions**. Species rows preserve zero inventories and negative external demand. Positive demand is required fuelling. Negative demand gives the additional isotope removal needed to hold the solved mix. Effective net exhaust includes recycling. Gas-equivalent throughput uses an ideal diatomic conversion and carries no estimate of actual pumping capacity or pump throughput. Select a row for its source, applicability and unavailable-data reason. **Copy table** copies the selected table with its metadata.

Scientific JSON and CSV ZIP carry the optional versioned `extensions.particle_balance` block with solved settings and assumptions. In JSON, the block contains named quantities. In CSV ZIP, its quantities use the existing manifest and CSV layout under the `particle_balance` table scope. The native scientific schema and NBI_OUT v1 format are unchanged. Exports of stale results retain the saved diagnostic settings.

### Current profile comparisons

The **Current** tab shows both shielded NBCD and the unshielded fast-ion current. Positive current flows along the prescribed plasma current. The shielding multiplier is applied locally to the signed fast-ion profile. Efficiency uses the signed NBCD, major radius, axis-to-edge radial average electron density, and injected beam power.

The bootstrap scalar uses the library's edge-clustered quadrature. The Current tab separately reports the integral of the returned native bootstrap samples, and the integral of the sampled assumed total current profile against prescribed Iₚ. Each residual is the profile integral minus its reference scalar. The relative residual divides by the magnitude of the reference and is undefined for a zero reference. The native profiles retain their original normalization.

The configured axis safety factor can differ from the effective axis value when the assumed current-profile exponent is clamped to zero. The q and electron collisionality curves use the assumed profile. **Results** and scientific exports include the comparisons and native-grid unshielded currents. The signed inductive remainder is a scalar.

### Fast Ions

In **Results → Fast Ions**, select **Total**, **Beamlines**, **Components** or the corresponding native-grid profile tables. The Total table lists native and reconstructed density, mean energy, energy, pressure and beta. Difference rows compare the reconstructed and native values shown in the row details. Relative differences use the magnitude of the native reference and are unavailable when it is zero. Use **Copy table** for numbers and source metadata.

In the input rail under **Fast-ion diagnostics**, choose **Birth pitch + scattering (approximate)** (default), **Isotropic**, or **Parallel only**. Press **Run** to adopt the setting for the next snapshot. Changing it marks earlier results stale. The setting affects diagnostic pressure only. **Profiles → Fast Ions** shows reconstructed density, population-weighted mean energy, energy density, and parallel, perpendicular and kinetic scalar pressure. Radial tables and plots use the solver's native nodes. Flat-mode radial shapes are estimates from deposited births in the uniform background.

The reconstruction uses one surviving residence measure. Perpendicular pressure is one transverse component. The kinetic scalar is one third of the pressure trace. Reconstructed betas use the corresponding volume-average fast-ion pressure and the on-axis magnetic pressure. The parallel and perpendicular moments carry the chosen angular assumption, including the limits of mean birth pitch and scalar survival.

Scientific JSON and CSV ZIP include the versioned `extensions.fast_ion_moments` block with solved settings, assumptions, grids, residuals and quantities. CSV uses the `fast_ion_moments` table scope. The native scientific quantities and the HOT-JASS NBI_OUT writer retain their separate definitions. [Configuration setting](CONFIGURATION.md#fast-ion-diagnostic-setting)

### Fast-ion spectra

**Results → Fast Ions → Spectra** offers total, species, beamline and energy-component spectra at native radial nodes or integrated over the plasma volume. Choose particle or stored-energy bin contents and per-keV averages, cumulative values and fractions, or the assumed energy-weighted pitch second moment. **Copy table** includes energy boundaries and source metadata. Empty pitch bins and fractions with zero or unavailable totals are marked unavailable. **Beam → Deposition and spectra** shows the volume-integrated particle spectrum for the active components and their total.

Scientific JSON and CSV ZIP include `extensions.fast_ion_spectra` version 1 for every volume-integrated group. When a local radius is selected in Spectra, the same groups at that radius are also included. **Include native residence samples in export** additionally includes all available component, radius and quadrature samples. This option starts off to limit file size. The extension records native time, speed, energy, survival and volume weights, weighted particle and energy contributions, and the assumed pitch moment. CSV uses the `fast_ion_spectra` table scope.

Bins include their right edge. The first includes zero, and each component injection energy is a boundary. Per-keV values are bin averages. Native residence contributions already include quadrature weights, including any contribution at the zero-energy endpoint. The pitch moment is an assumption and does not resolve a pitch distribution. [Fast-ion moments](#fast-ions)

### HOT-JASS NBI_OUT v1

The legacy NBI_OUT file is available with **Reduced 0.5D**. Use **Scientific JSON** or **Scientific CSV (ZIP)** to export BeamPlasma results with their equilibrium coordinates and weights.

In **Results**, select **NBI_OUT v1** and choose the grid size `NA1` (5–1000, default 100) and **Fast-ion pressure** convention. The default is **Birth pitch + scattering**. The other choices are **Isotropic** and **Anisotropic (parallel)**. Both choices apply to this export of the named solved case. The export reuses its operating point, effective beam components and current diagnostic. If the rail has changed since the solve, confirm the stale-result notice before writing the file. The v1 format has no field for this notice.

The file follows the HOT-JASS fixed-width layout with 15 scalars, one source record per physical beamline and 22 profile columns. The radial grid uses cell centres `ρ = (j − ½)/NA1` and writes `RHO = ρ a √κ` in metres for the prescribed elliptical geometry. The midpoint volume weights are `2 V ρ / NA1`. Source records contain injected power, shine-through, ionized power and losses in watts. Losses include prompt orbit, CX and delayed orbit losses. `TIME` and `NCALL` are zero.

| Fields | Units and meaning |
| --- | --- |
| `PINJ`, `PSHINE`, `PION`, `PLOSS`, `PHEAT` | W. Injected, shine-through, ionized, lost and reconstructed electron-plus-ion heating power. |
| `WFAST`, `IBM`, `TORQ`, `NRATE` | J, A, N m and s⁻¹, respectively. Integrated reconstructed fast-ion energy, cached beam-driven current, legacy torque relative to the plasma current and beam-target plus beam–beam neutron rate. |
| `PEBM`, `PIBM`, `PBEAM` | W m⁻³. Reconstructed electron, ion and summed heating. |
| `NIBM`, `PBLON`, `PBPER` | m⁻³ and Pa. Reconstructed fast-ion density and parallel and perpendicular fast-ion pressure. The energy density is `PBPER + PBLON/2`. |
| `CUFI`, `CUBM`, `SCUBM` | A m⁻² for unshielded and shielded current relative to the plasma current. N m⁻³ for the reconstructed force density in the same frame. |
| `SNEBM`, `SNIBM1–3` | m⁻³ s⁻¹. `SNEBM` is the confined birth source. `SNIBM1–3` are thermalizing H, D and T ion sources after delayed losses. ASTRA-NBI energy-component birth sources have a different meaning. |
| `STNBDP`, `SDNBDP1`, `SDNBDP2`, `SDNBTP` | s⁻¹ per target ion. Reconstructed T-on-D, D-on-D proton branch, D-on-D neutron branch and D-on-T rates. |
| `SNNBM`, `NNBM1–3` | Zero placeholders for bulk-ion CX sources (m⁻³ s⁻¹) and beam-neutral densities (m⁻³). |

`STATUS=0` means the export passed the writer's power-closure check. `STATUS=1` retains the reference warning when the reconstructed residual exceeds 1% of `max(PION, 1 W)`. Coarse grids and deposition cutoffs can both contribute. `STATUS=-3` means the required profiles are absent, as in flat or infeasible cases. The file then contains zero profile values except for `RHO`, and `IBM` is zero, even when HI-FNS has a native flat-mode current diagnostic. Legacy non-finite numeric values retain their fixed-width text representation. For missing component fractions the writer uses the HOT-JASS fallbacks of full capture, zero prompt and delayed orbit loss, and the configured CX fraction. Missing electron and ion heating shares use 0.5 and the complement of the electron share, respectively.

The reconstruction places heating and momentum at the birth radius and ignores the inclination projection in the legacy torque. It estimates fast-ion energy and pressure using a local slowing-down spectrum. The birth-pitch pressure model uses the mean birth pitch and an approximate pitch-scattering moment. The reconstructed heating, energy, current profile integrals and momentum can differ from the native scalar results. Use the scientific JSON or CSV ZIP for authoritative solver quantities and native grids. This export provides HOT-JASS file compatibility. ASTRA-NBI export remains deferred until the receiving specification is available.

To rerun the comparison against the actual HOT-JASS writer, set `HOT_JASS_REFERENCE` if the reference checkout is outside the sibling `HOT-Jass_web` directory.

```bash
.venv/bin/python -Bm unittest -v benchmarks.nbi_out_acceptance
xvfb-run -a -s '-screen 0 1920x1080x24' .venv/bin/python -Bm benchmarks.release_acceptance --case scientific
```
