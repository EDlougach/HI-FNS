# About this manual

This edition covers HI-FNS v0.2.0 with hotjass v0.9.0 and machine configuration schema 1.

For the current interface and Linux release workflow, see the [user guide](USER_GUIDE.md).

This manual explains how to start and use the HI-FNS desktop application, how
to interpret its results, and what physics is represented by those results. It
is written for the application in this repository, not for the HOT-Jass web
application.

The application window and launcher display the name **HI-FNS**. The project
and application were previously named HI-Jass. The physics engine is the separately maintained
[`hotjass`](https://github.com/EDlougach/hotjass) Python package. This manual
describes the application-facing model and is not a replacement for the
[hotjass v0.9.0 Physics Manual](https://github.com/EDlougach/hotjass/blob/v0.9.0/User_Manual.md),
which documents the underlying physics in greater depth.

The app's dependency is pinned in `requirements.txt` (currently hotjass
`v0.9.0`). Results can change when a deliberate package update is adopted.
The exported run record includes the HI-FNS Git revision and its inputs, but
not the installed hotjass version; record that package version separately
when comparing calculations.

> **Scope and caution.** HI-FNS is a compact, reduced plasma model for
> parameter studies and comparisons. It is not a transport code, an
> equilibrium reconstruction, an orbit-following code, or a substitute for
> experimental analysis. Device presets are starting points. Review the Assumptions tab and the [model applicability guide](MODEL_LIMITATIONS.md) before comparing a value with a specific discharge.

# How to Start Working

## Requirements and launch

Use a desktop session with a graphical display. The app uses Tkinter-based
widgets and opens a desktop window; a headless shell is not sufficient.

On Linux, open a terminal in the project folder and run:

```bash
./run_hi_fns.sh
```

The launcher creates `.venv` if needed, installs the dependencies from
`requirements.txt`, and starts the desktop application. On Windows, double-click
`run_hi_fns.bat`, or run it from Command Prompt in the project folder. Python
3.10 or later and the `py` launcher are expected.

To set up and launch manually:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python hi_fns_app.py
```

The first launch may take longer while Python packages are installed. Internet
access is required for the initial installation of the pinned `hotjass`
dependency. The shell launcher invokes pip on each launch. To start directly from an installed environment, run `.venv/bin/python hi_fns_app.py`.

## First run: a short workflow

1. **Start with a device preset.** The left-hand **Presets** section offers
   PONTE, ITER, JET, ST40, T-15MD, and TCV. A preset fills plasma, heating,
   beam, and model settings with representative values. Selecting a preset
   applies it and starts a run automatically.
2. **Inspect the inputs.** Expand **Plasma**, **NBI-1**, **NBI-2**, **Models**,
   and **Aux heating (ECRH / ICRH)** as needed. Check units, densities,
   confinement assumptions, beam energies, powers, directions, and tangency
   coordinates before interpreting the run.
3. **Choose a results view.** The segmented control at the top of the input
   rail switches between **Operating point** and **Scan**. The app starts in
   Operating point mode. A fresh launch opens an unsolved NEW MACHINE draft. A saved solved session can resume its calculation.
4. **Click Run after changing inputs.** The fields are text inputs; editing
   them marks the inputs as changed but does not itself solve the model. Press
   either Run button to validate and compute. While the calculation is in
   progress, the buttons are disabled and the status reads "Running".
5. **Read feasibility before reading the numbers.** Start in the **Dashboard**
   tab. If the point is infeasible, read the warning and the detailed reason
   in **Assumptions**. An infeasible point is not a physical prediction.
6. **Check the model choices and balances.** Review **Assumptions** for active
   models and warnings, then **Power flow** for the NBI power budget. Use
   **Deposition**, **Profiles**, and **Fusion** to inspect how inputs produce
   the reported values.
7. **Export a reproducible record.** Use **Save run record (JSON)** to save the
   inputs and result metadata. Use **Summary PNG** or **Summary PDF** for a
   compact figure sheet.

The app also starts by applying locally saved settings, so the first screen
may differ from a fresh installation. If values do not match a preset, click
the desired preset and run again.

## Beginner's checklist before comparing with data

- Confirm whether density means on-axis or volume-average density for the
  selected profile mode.
- Confirm that D/T fractions, effective charge, plasma current and field
  magnitudes match the case being studied.
- Check that each beam has the correct species, power, energy, co/counter
  direction, tangency radius, and vertical offset.
- Confirm whether first-orbit and charge-exchange losses are enabled and what
  model is selected.
- Check whether the point is feasible and whether the selected confinement
  scaling is appropriate to the device.
- Compare like with like: HI-FNS `Q` is defined using injected NBI power, not
  total heating power or wall-plug power.
- Read the warnings and limitations in **Assumptions**; do not infer
  experimental validation from a preset name.

# The application window

The application is a resizable desktop window with a scrollable input rail on
the left and results on the right. The default window is 1360 by 880 pixels;
the minimum size is 1100 by 720 pixels. Use the scale button at the top of
the rail to cycle the widget and plot text size when needed.

## Input rail

Sections with a heading can be collapsed or expanded. This keeps the many
inputs manageable; the input rail itself scrolls independently.

- **Presets** -- load representative machine and beam settings.
- **Plasma** -- geometry, field, current, densities, peaking, species mix, and
  profile averaging, and the assumed q0 for orbit and current evaluation.
- **NBI-1 / NBI-2** -- beam species, injected power and energy, tangency point,
  injection direction, and individual manual shine-through fraction.
- **Models** — common NBI stopping model, confinement, prompt and delayed orbit losses,
  charge exchange, rotation, equipartition, alpha heating, COM correction,
  and beam–beam fusion. A legacy mixed stopping pair is shown with both model names.
- **Aux heating (ECRH / ICRH)** -- auxiliary input powers and fractions
  assigned to electrons and ions.

Most numerical values are entered in the displayed units. Plasma current is in
MA; beam and auxiliary powers are in MW; beam energy is in keV; lengths are in
metres; densities are in \(\mathrm{m}^{-3}\); and fixed energy-confinement
times are in seconds. Species entries use H, D, or T. H/D/T fractions describe
the thermal fuel mix and are not the fast-ion fractions.

## Operating point results

Operating point mode shows these tabs:

- **Dashboard** -- numerical feasibility, thermal fit applicability, electron and ion temperatures, densities,
  beam power and loss budget, heating split, fusion, neutron rate, \(Q\),
  beta, rotation, and selected device checks.
- **Deposition** -- top-down beam geometry; neutral survival and birth rate
  along the chord; fast-ion birth versus normalized radius; and the volume-integrated
  residence-based particle energy spectrum.
- **Power flow** -- NBI power-flow audit as a combined view, waterfall,
  Sankey diagram, or pie chart.
- **Profiles** -- density and temperature profiles, cross-section,
  slowing-down time, neutral profile for applicable CX models, and radial
  fusion power density.
- **Current** -- signed beam-driven and bootstrap current, the inductive
  remainder, and profiles for the prescribed current model.
- **Fusion** -- breakdown of thermal, beam-target, and beam-beam D-T and D-D
  fusion power.
- **Results** -- scientific tables and full-snapshot exports.
- **Assumptions** -- active models, input-derived checks, warnings, and
  infeasibility explanations.
- **References** -- citations for the currently active models, plus links to
  feedback and the project.

The plot-heavy tabs are built the first time they are opened. Therefore, a tab
may take a moment to appear the first time; subsequent visits reuse it.

![PONTE Dashboard at 1360 by 880. Numerical feasibility and the thermal fit warning appear on separate rows.](figures/v0.2.0-dashboard.png "PONTE Dashboard with separate feasibility and applicability indicators.")

### Scientific results

Open **Results** after a run. **Scalars** groups quantities by physical category,
**Profiles** displays numerical tables on the native grids, **Beams** selects a
beamline, energy component or species, and **Provenance** shows solved inputs,
models, grid definitions and numerical residuals. **Particle Balance** shows
H/D/T inventories, component and beamline ledgers, fusion rates, signed
fuelling and removal, and diagnostic assumptions. The two particle diagnostic
inputs are saved with the solved case. For isotope \(s\), the diagnostic
reports the signed external demand

$$
\Gamma_{\mathrm{ext},s}=\frac{N_s}{\tau_p}
+\Gamma_{\mathrm{fusion},s}-\Gamma_{\mathrm{beam},s},
\qquad \tau_p=k_p\tau_{E,e}.
$$

Here \(N_s\) is the thermal inventory, and the two rate terms are aggregate
fusion consumption and surviving beam supply. Negative demand calls for
additional removal to hold the specified isotope mix. The gas equivalent
for a positive particle rate \(\Gamma\) is \(\Gamma k_B T_{\mathrm{gas}}/2\)
in Pa m\(^3\)/s for ideal diatomic gas. This convention estimates no actual
pump throughput. [Particle Balance guide](USER_GUIDE.md#particle-balance)

For delayed-loss survival,
select a component and radius to inspect its local speed grid. Quantity details
give units, reference frames, normalization, applicability and reasons for
unavailable data. **Copy table** copies the selected table and its metadata at full precision. The display rounds floats to seven significant digits.

**Scientific JSON** saves the complete scientific snapshot with its independent
schema version. **Scientific CSV (ZIP)** saves a ZIP with tables grouped by native grid
and dimensions. Its `manifest.json` holds coordinates, integration weights,
units and provenance. CSV sample indices are zero-based, and `value_json`
preserves numerical precision. Both formats include available density-scan
series, a particle balance extension, and the stale-result flag.
See the [export field guide](USER_GUIDE.md#scientific-exports).

The tab reuses the Current diagnostic and does not run the solver. Exports
retain partial results for infeasible points and leave unavailable data
explicit. Profiles retain their native sampling without interpolation.
The integral of displayed bootstrap samples can differ from the authoritative
scalar evaluated on the library's finer quadrature grid. The Current tab
and Results show signed residuals for both bootstrap and assumed total
current, along with native-grid unshielded current and the effective axis
safety factor. [Current profile comparisons](USER_GUIDE.md#current-profile-comparisons)

Scan profiles are limited to the data retained by the solver. Use **Save run record (JSON)** to save a case for later reloading.

**Fast Ions** provides native and reconstructed moments in Results, with
component and beamline tables, native-grid profiles and the solved angular
assumption. The Profiles tab has a Fast Ions plot view. Scientific exports
include the reconstructed diagnostic in a separate extension. See the [Fast Ions
guide](USER_GUIDE.md#fast-ions).

The **Spectra** selection in **Fast Ions** shows particle and stored-energy
distributions, cumulative quantities and the assumed pitch second moment.
Scientific JSON and CSV ZIP include binned spectra. Full native residence
samples are optional and increase file size.

![PONTE in Results, Fast Ions, Spectra at 1360 by 880. The volume-integrated table shows bin edges, bin contents, per-keV averages and status.](figures/v0.2.0-results-spectra.png "PONTE volume-integrated particle spectrum in Results.")

The reconstructed moments and spectra share the same residence-time samples.
For component \(j\), the population contribution is
\(dN_j=S_j\,s_j\,dt\), where \(S_j\) is the power-based confined birth rate and
\(s_j\) is survival during slowing down. For local moments \(S_j\) is per unit
volume. Volume integration uses native deposition weights. Energy weights
give \(dw_j=E_j\,dN_j\), with energy in joules for SI moments. The parallel
and single-component perpendicular pressures satisfy

$$
w_{\mathrm{fast}}=p_\perp+\frac{p_\parallel}{2},
\qquad
p_{\mathrm{kin}}=\frac{p_\parallel+2p_\perp}{3}.
$$

The default birth pitch plus scattering assumption estimates a pitch second
moment. Isotropic and parallel-only choices are also available. Binning
accumulates particle and energy weights independently without forcing either
integral to match an authoritative native scalar. Bin averages represent
weighted contents divided by bin width. See the [spectrum guide](USER_GUIDE.md#fast-ion-spectra).

**NBI_OUT v1** saves the HOT-JASS v1 compatibility file for the solved
operating point. Choose the grid size and fast-ion pressure convention in the
export dialog. Reconstructed quantities and placeholders follow the HOT-JASS
writer and can differ from the native Results tables. See the [NBI_OUT format
and limitations](USER_GUIDE.md#hot-jass-nbi_out-v1). ASTRA-NBI export remains
deferred until the receiving specification is available.

## Scan results

Scan mode presents:

- **Scan** -- selectable groups of observables plotted against electron density
  over the entered `Scan n_e min` to `Scan n_e max` interval. The adjacent
  text reports the requested range, the feasible range, and each observable's
  minimum and maximum among feasible points.
- **Summary** -- a multi-panel overview of geometry and the principal scan
  quantities.

This is a **density scan**, not a general scan over beam power, energy,
confinement, or geometry. Scan curves are useful for trends and for finding
where the reduced solver reports feasible points. Do not treat a scan curve as
an independent orbit-following calculation at every density.

## Run, status, and exports

The Run button is available at the top and bottom of the input rail. Validation
errors are shown in the status line and the corresponding input fields are
highlighted. A calculation error or an infeasible operating point is reported
in the interface rather than being presented as a successful result.

**Save input config** stores current editable inputs, including drafts.
**Load input config** accepts native or HOT-JASS files and awaits **Run**.
Native JSON retains both stopping models for legacy mixed configurations.
HOT-JASS export requires a common stopping model and enabled prompt orbit
losses. Conversion notes disclose defaults, omissions and normalization.
See the [configuration guide](CONFIGURATION.md).

The solved-output buttons are enabled once a snapshot is available. Editing
or loading inputs leaves the previous result accessible and marks it stale.

| Action | Purpose |
| --- | --- |
| **Summary PNG / Summary PDF** | Save the scan summary figure. |
| **Save run record (JSON)** | Save the solved inputs and operating point. |
| **Load and rerun record (JSON)…** | Restore inputs and run again. |

The application also saves its input settings locally between launches in the
`.hi_jass` folder under the user's home directory (in `settings.json`). Export
a run record when you need to share a calculation or preserve the inputs used
for a particular result; local settings alone are not a portable record.

# Inputs and model options

## Plasma and shape

- \(R_0\), \(a\) -- major and minor radii in metres.
- Elongation \(\kappa\), triangularity \(\delta\) -- parameters of the
  assumed poloidal cross-section. Positive and negative triangularity are
  allowed.
- \(Z_\mathrm{eff}\) -- effective charge used in plasma and stopping models.
- \(B_0\), \(I_p\) -- toroidal field in tesla and plasma current in MA. In
  this application they are magnitudes; co/counter is selected separately
  for each beam.
- Density peaking \(p_n\) -- exponent controlling the analytic density
  profile.
- Electron temperature peaking \(p_{Te}\) -- exponent controlling the
  electron temperature profile when profile correction is enabled.
- Ion temperature peaking \(p_{Ti}\) -- ion temperature exponent. A negative
  value means use the electron temperature peaking value.
- Centre-post radius -- a positive value sets the central column radius; a
  negative value uses the app's \(R_0-a\) default convention.
- Central \(n_e\) -- the operating-point density input. Depending on the
  profile-correction option, it is treated as an on-axis value or as a
  uniform 0-D value.
- Scan \(n_e\) min/max -- requested endpoints for the density scan.
- D fraction / T fraction -- thermal deuterium and tritium mix.

The cross-section is represented by a shaped analytic boundary, not a
reconstructed equilibrium:

$$
R(\theta)=R_0+a\cos\!\left(\theta+\arcsin(\delta)\sin\theta\right),
\qquad
Z(\theta)=\kappa a\sin\theta .
$$

The flux label \(\rho\) runs from 0 at the magnetic axis to 1 at the last
closed flux surface. The analytic shapes used by the profile model are

$$
n_e(\rho)=n_{e0}(1-\rho^2)^{2p_n},
\qquad
T_{e,i}(\rho)=T_{e,i0}(1-\rho^2)^{2p_{Te,i}} .
$$

These are simplified profiles. In particular, they do not represent measured
profile structure or an equilibrium's non-ideal flux surfaces.

## Profile-corrected 0-D option

When **profile-corrected 0-D** is off, the operating-point balance treats
density and temperature as uniform effective quantities; peaking inputs do
not shape the balance profiles. When it is on, the entered central density is
the on-axis \(n_{e0}\), while the energy balance is performed using the model's
analytic volume-average correction. For the adopted profile convention:

$$
\langle n_e\rangle=\frac{n_{e0}}{1+2p_n},
\qquad
T_{e0}=\langle T_e\rangle(1+2p_{Te}),
\qquad
T_{i0}=\langle T_i\rangle(1+2p_{Ti}) .
$$

The output \(T_e,T_i\) are the balance temperatures (volume-averaged in the
profile-corrected mode); the Dashboard separately shows \(T_{e0},T_{i0}\)
when available. Profile correction also affects profile-dependent fusion,
pressure, and deposition calculations. This is still a reduced 0-D balance
with prescribed shapes, not a radial transport solution.

## NBI inputs and stopping

Each beam has a species (H, D, or T), injected power \(P_{\mathrm{NB}}\), energy
\(E_b\), tangency coordinates \((R_t,Z_t)\), a stopping choice, and a
co-current or counter-current direction relative to \(I_p\). These inputs
describe idealized straight tangential chords through the plasma. The app's
Deposition tab visualizes the chords and their attenuation.

For beam path coordinate \(s\), the neutral intensity follows the
Beer--Lambert attenuation law:

$$
\frac{dI}{ds}=-n_e(s)\,\sigma_{\mathrm{stop}}(s)\,I(s),
\qquad
\tau_b=\int_{\mathrm{chord}}n_e(s)\sigma_{\mathrm{stop}}(s)\,ds,
$$

$$
f_{\mathrm{capt}}=1-e^{-\tau_b},
\qquad
f_{\mathrm{shine}}=e^{-\tau_b}.
$$

The stopping cross-section depends on beam energy per nucleon and on the
selected model's plasma inputs. Each beam offers:

- **Riviere** -- analytic stopping fit.
- **Janev** -- Janev/Suzuki stopping fit.
- **Manual** -- use the entered manual shine-through fraction instead of
  calculating it from a stopping fit.

The deposition plot uses a stopping model to draw a normalized birth profile;
in Manual mode it uses the Riviere fit for this plot only. The manual
shine-through fraction remains the input to the power calculation.

## First-orbit and charge-exchange losses

**First-orbit loss** can be enabled or disabled. The selected estimate is
applied after beam capture and before calculating useful beam power. The
available orbit models are:

- **Large-aspect (q* rho_Li)** -- a reduced large-aspect-ratio orbit-width
  estimate.
- **ST orbits - mean-shift (arbitrary A)** -- an analytic spherical-tokamak
  orbit estimate with a mean-shift treatment.
- **ST orbits - pitch-resolved** -- an analytic spherical-tokamak treatment
  that separates pitch classes.

These are analytic estimates, not numerical guiding-centre orbits. Large orbit
widths relative to \(a\), especially in compact low-aspect-ratio devices,
make the estimate uncertain; the Assumptions tab flags cases that warrant
caution.

For orientation, the large-aspect estimate uses the ion gyroradius
\(\rho_{Li}\) and cylindrical edge safety factor \(q_*\):

$$
\rho_{Li,j}=\frac{\sqrt{2m_jE_{b,j}}}{eB_t},
\qquad
q_*=\frac{2\pi a^2 B_t}{\mu_0 R_0 I_p}\frac{1+\kappa^2}{2},
\qquad
\Delta r_j \simeq q_*\rho_{Li,j}.
$$

Here \(E_{b,j}\) is converted to joules in the gyroradius expression. In the
simple mean-shift interpretation, the effective birth label is shifted inward
for co-current injection and outward for counter-current injection; a birth
is counted as lost when the shifted label lies outside the last closed flux
surface. The two ST options use different analytic width and pitch-class
treatments, so this large-aspect formula should not be used to interpret their
loss fractions. Use SI units in these equations, including \(I_p\) in
amperes. See the pinned hotjass manual for the ST model definitions.

**Charge-exchange (CX) loss** choices are:

- **Manual fraction** -- apply a user-entered flat loss fraction.
- **Manual n0** -- calculate the loss from a uniform background-neutral
  \(n_0/n_e\) ratio.
- **Penetration** -- estimate an edge-referenced neutral penetration profile
  from \(n_{0,\mathrm{LCFS}}/n_e\).

The latter two are more model-dependent than a manual fraction. The
penetration model and background-neutral rates are approximate; check the
Assumptions tab and the shared physics manual before using these options quantitatively.

The Models section also provides **Rotation model** choices: **Off**,
**Manual \(v_\phi\)**, and **Momentum balance**. Manual velocity is entered in
m/s, with positive values co-current. Momentum balance uses a specified
\(\tau_\phi/\tau_{E,i}\) ratio and is a simplified estimate, not a validated
momentum-transport calculation. The **Beam-beam fusion** checkbox enables a
reduced NBI-1 by NBI-2 contribution; it is not a full fast-ion spectrum
calculation.

For beam \(j\), a useful summary of the sequential power accounting is

$$
P_{\mathrm{capt},j}=P_{\mathrm{NB},j}f_{\mathrm{capt},j},
\qquad
P_{\mathrm{orbit},j}=P_{\mathrm{capt},j}f_{\mathrm{orbit},j},
$$

$$
P_{\mathrm{CX},j}
=\left(P_{\mathrm{capt},j}-P_{\mathrm{orbit},j}\right)f_{\mathrm{CX},j},
\qquad
P_{\mathrm{useful},j}
=P_{\mathrm{capt},j}-P_{\mathrm{orbit},j}-P_{\mathrm{CX},j}.
$$

Thus injected power that shines through, is lost promptly, or is removed by
the CX model does not heat the thermal plasma or sustain the modeled fast-ion
population.

## Confinement, heating, and power balance

The **Confinement** menu offers fixed input times, Kaye NSTX L-mode, Kaye NSTX
H-mode, and IPB98(y,2) ELMy H-mode. **Fixed** uses the entered
\(\tau_{E,e}\) and \(\tau_{E,i}\). Scaling choices are empirical fits and
should be used within a suitable device and regime; the Assumptions tab names
the active fit and flags relevant caveats.

Useful injected beam power is split between electron and ion heating by the
beam slowing-down model. ECRH and ICRH are additional specified sources:

$$
P_{\mathrm{aux},e}
=f_e^{\mathrm{EC}}P_{\mathrm{ECRH}}
 +f_e^{\mathrm{IC}}P_{\mathrm{ICRH}},
\qquad
P_{\mathrm{aux},i}
=(1-f_e^{\mathrm{EC}})P_{\mathrm{ECRH}}
 +f_i^{\mathrm{IC}}P_{\mathrm{ICRH}} .
$$

Any ICRH fraction not assigned to electrons or ions is not included in those
thermal source terms. If **e-i equipartition** is on, electron-ion exchange
couples the temperature balances. If **alpha self-heating** is on, a chosen
confined fraction \(f_\alpha\) of fusion alpha energy contributes to heating.
The alpha source is estimated from fusion power as

$$
P_\alpha
=f_\alpha\frac{E_\alpha}{E_f}P_{\mathrm{fus,total}}
=f_\alpha\frac{3.5}{17.6}P_{\mathrm{fus,total}},
\qquad
P_{\alpha,e}+P_{\alpha,i}=P_\alpha .
$$

At the level of global energy balance, the solved temperatures equate
confinement losses and sources:

$$
\frac{W_e}{\tau_{E,e}}
=P_{\mathrm{beam},e}+P_{\mathrm{aux},e}+P_{\alpha,e}-P_{ei},
\qquad
\frac{W_i}{\tau_{E,i}}
=P_{\mathrm{beam},i}+P_{\mathrm{aux},i}+P_{\alpha,i}+P_{ei}.
$$

Here \(W_e,W_i\) are the model's thermal energy inventories, and \(P_{ei}\)
is positive for net transfer from electrons to ions. The underlying solver
accounts for the thermal-ion density, fast-ion contribution, profile option,
and active source terms; these compact equations are a guide to the balance,
not a replacement for the solver's full definitions. For a uniform,
single-temperature species, the familiar inventory scale is

$$
W_e \simeq \frac{3}{2}\langle n_e\rangle T_e(10^3e)V,
\qquad
W_i \simeq \frac{3}{2}n_{i,\mathrm{thermal}}T_i(10^3e)V,
$$

where temperatures are in keV and \(e\) is the elementary charge in coulombs.

## Fast ions and fusion

The beam ions slow down through collisions with electrons and thermal ions.
For a beam ion of mass \(m_i\), the characteristic critical energy scales as

$$
E_c=\left(\frac{m_i}{m_e}\right)^{1/3}T_e .
$$

The package's classical slowing-down estimate is

$$
\tau_{se,j}=6.27\times10^8
\frac{A_j\,T_e[\mathrm{eV}]^{3/2}}
{n_e[\mathrm{cm}^{-3}]\ln\Lambda},
\qquad
\tau_{S,j}=\frac{\tau_{se,j}}{3}
\ln\!\left[1+\left(\frac{E_{b,j}}{E_{c,j}}\right)^{3/2}\right],
$$

where \(A_j\) is the beam-ion mass number, \(\ln\Lambda\) is the Coulomb
logarithm, and energies in the logarithm use consistent units. In the
uniform 0-D interpretation, the fast-ion density scales as

$$
n_{b0,j}\simeq
\frac{P_{\mathrm{useful},j}\tau_{S,j}}
{E_{b,j}(\mathrm{keV})\,10^3 e\,V},
\qquad
n_{b0}=\sum_j n_{b0,j}.
$$

Profile-corrected runs instead calculate deposition and slowing down with
radial profiles. HI-FNS computes each beam's contribution separately; the
Deposition tab shows the resulting distributions and mean fast-ion energy.
These are steady-state reduced distributions, not time-dependent particle
tracking.

The reported fusion channels include thermal D-T and D-D reactions,
beam-target reactions, and optionally a reduced beam-beam estimate. In general
the reaction rate density for species \(a,b\) is

$$
\mathcal{R}_{ab}
=\frac{n_a n_b}{1+\delta_{ab}}\langle\sigma v\rangle_{ab},
\qquad
P_{f,ab}=\int_V \mathcal{R}_{ab}E_{f,ab}\,dV .
$$

Here \(\langle\sigma v\rangle\) is the reactivity at the modeled temperature
or relative energy, \(E_{f,ab}\) is the reaction energy assigned to that
channel, and \(\delta_{ab}=1\) for identical reactants and 0 otherwise. The
beam-beam option is explicitly reduced; it is not a full integration over
two slowing-down spectra.

The Dashboard defines the fusion gain shown as \(Q\) by

$$
Q_{\mathrm{NB}}=\frac{P_{\mathrm{fus,total}}}{P_{\mathrm{NB,total}}}.
$$

This is not engineering gain: it excludes recirculating electrical power,
wall-plug efficiency, and the electrical conversion of fusion heat. Auxiliary
heating is not the denominator in this displayed definition.

## Other displayed quantities

- **Greenwald density:** the app estimates
  \(n_{\mathrm{GW}}[10^{20}\,\mathrm{m}^{-3}]
  =I_p[\mathrm{MA}]/(\pi a^2[\mathrm{m}^2])\) and compares it with a
  line-average estimate derived from the assumed profile. This is a reference
  limit, not a stability calculation.
- **Toroidal beta:** the reported \(\beta_t\) is the modeled pressure relative
  to the toroidal magnetic-field pressure, conventionally
  \(\beta_t=2\mu_0 p/B_0^2\). It is not a full MHD stability assessment.
- **Edge safety factor \(q_*\):** a reduced cylindrical estimate based on
  current, field, and plasma shape. It is not an equilibrium \(q\)-profile.
- **Rotation:** the model can leave rotation off, accept a manual toroidal
  velocity, or estimate it from momentum balance. The momentum-balance
  estimate uses a simplified momentum-confinement assumption; its absolute
  value is uncertain.
- **Neutron rate:** the sum of included neutron-producing channels. D-D
  branches and beam-beam approximations follow the physics package's
  assumptions.

# Reading results and warnings

## Feasible versus infeasible

**Feasible** means the numerical solver found an operating point satisfying
its implemented constraints. It does not mean the inputs are experimentally
validated or the model is complete. **Infeasible** means no accepted solution
was found for those inputs and assumptions. Read the displayed reason; do not
quote the plotted or partially populated values as a valid operating point.

If a point is infeasible, a practical diagnostic order is:

1. Check that the input text is numeric where required, the D/T fractions are
   sensible, and positive quantities such as dimensions and temperatures are
   physically meaningful.
2. Check the density range and central density.
3. Check beam powers, energies, species, tangency point, and stopping model.
4. Check the fixed confinement times or selected scaling, then review the
   auxiliary heating and optional loss/heating switches.
5. Rerun after changing one group of assumptions at a time.

The application can calculate a density scan even when the central operating
point is infeasible. In that case, use the scan only to inspect the model's
feasible density interval; it does not make the central point feasible.

## Power flow

The Power flow tab compares injected NBI power with shine-through,
first-orbit loss, charge-exchange loss, and power transferred to electrons and
ions. The closure error shown on the plot is an accounting check on these
displayed categories. It is not an independent conservation-law validation of
the physical models.

## Assumptions and References

The **Assumptions** tab is part of the result, not an optional appendix. It
records the selected confinement, orbit and CX treatments, flags large orbit
widths or questionable regimes, reports profile-mode interpretation and
feasibility, and gives further context for the output. The **References** tab
lists citations associated with active models. A citation identifies a model's
source; it does not establish that the model is accurate for every input.

# Limitations and intended use

HI-FNS is intended for fast 0-D / 1-D parameter studies. Important limits
include:

- It uses prescribed analytic profiles and a compact shaped cross-section,
  not a reconstructed magnetic equilibrium or transport simulation.
- Beam attenuation is integrated along idealized straight chords. The
  calculated birth profile and prompt-loss estimates remain simplified.
- First-orbit loss is an analytic estimate, not a Monte-Carlo or
  guiding-centre orbit-following calculation. It can be especially uncertain
  when orbit widths are a substantial fraction of the minor radius.
- Charge-exchange penetration and related neutral-rate estimates are
  approximate. The selected CX mode and its parameters should be reported.
- Confinement scalings are empirical fits; extrapolation outside their
  validation domains can be misleading.
- Profile-corrected 0-D uses chosen shape functions while retaining a global
  balance; it does not solve radial transport.
- The beam-beam fusion contribution is reduced and should not be read as a
  high-fidelity fast-ion distribution integral.
- Rotation and isotropic fast-ion pressure are simplified diagnostics, not
  self-consistent equilibrium or stability calculations.
- A device preset is an approximate starting configuration. The release-candidate report records cross-application numerical verification and its scope.

Use the model to compare trends and expose sensitivities. For design,
operational, or safety-critical decisions, use validated specialist tools and
independent review.

# Reproducibility and help

For a reproducible comparison, retain the exported JSON run record, the
HI-FNS source revision, the `hotjass` package version, and any external
experimental inputs. State the chosen preset, every changed input, profile
mode, confinement scaling, loss models, equipartition and alpha-heating
settings.

Relevant project resources:

- [Project README](../README.md) -- installation and project structure.
- [v0.2.0 release acceptance](../benchmarks/results/release-acceptance-v0.2.0.md) -- numerical verification and desktop acceptance.
- [Model applicability](MODEL_LIMITATIONS.md) -- limits of the diagnostics and interpretation.
- [Machine configuration](CONFIGURATION.md) -- input files and solved run records.
- [hotjass v0.9.0 Physics Manual](https://github.com/EDlougach/hotjass/blob/v0.9.0/User_Manual.md)
  -- detailed physics-model documentation.
- [hotjass package](https://github.com/EDlougach/hotjass) -- shared physics
  source, tests, and version history.
