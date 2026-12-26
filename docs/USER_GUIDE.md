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
| **Assumed q0** | In **Plasma**, q0 is a dimensionless input to orbit and current evaluation. Circular and fixed-q kinetics use it as the axis safety factor. Fixed-current kinetics derives a separate value. Its range is 0.3 to 20. |
| **Plasma profiles and fuel** | **profile-corrected 0-D** uses on-axis density and the entered peaking exponents for density and temperature. A negative ion-temperature exponent uses the electron exponent. Flat mode treats the profiles as uniform. H/D/T fractions refer to thermal fuel. With H present, the sum must be within 0.0001 of one. A positive D/T-only sum is normalized. Assumptions and Summary report the effective mix. |
| **NBI-1 / NBI-2** | Each line has H, D, or T species, injected power in MW, full energy in keV, and **E power [%]**, **E/2 power [%]**, and **E/3 power [%]**. Shares must total 100% within 0.01 percentage points and are normalized when expanded. **Injection vs Ip** selects co- or counter-current relative to the signed plasma current. |
| **Beam geometry** | Enter **Tangent R_t [m]** and **Tangent Z_t [m]**, full aperture width and height in m, and **Vertical tilt [deg]**. Positive tilt rises along travel. Zero width and height select a pencil beam. The **Beam → Geometry** view shows the axes, schematic envelopes, and representative traced rays. |
| **Equilibrium** | The first selector in **Models** applies to the operating point. **Reduced 0.5D** is the default. **Analytical Miller** and **Calculated 2D** use BeamPlasma. The density scan uses **Reduced 0.5D**. |
| **NBI stopping model** | In **Models**, choose **Riviere**, **Janev**, **Suzuki**, or **Manual** for both beams. **Manual** uses each beam’s own **Manual shine-through frac** entry for prescribed capture. |
| **Models** | Choose **Fixed tauE (input)**, **Kaye NSTX L-mode**, **Kaye NSTX H-mode**, or **IPB98(y,2) ELMy H-mode**. For a scaling, **Confinement enhancement h** sets H = 1 + h and multiplies the scaling by H. The range of (h) is −0.5 to 1.5. Fixed times use seconds. |
| **Orbit and CX losses** | Enable **First-orbit loss** and choose the large-aspect, ST mean-shift, ST pitch-resolved, or ST P_phi orbit-boundary model. **Delayed orbit loss k** ranges from 0 to 3, with 0 off and 1 nominal. **CX-loss model** offers **Manual fraction**, **Manual n0/ne**, and **Penetration (n0_LCFS/ne)**. |
| **Rotation** | Between **Models** and **Aux heating**, choose **Off**, **Manual v_phi**, **1D Momentum balance (τφ)**, **1D Momentum balance (χφ)**, [**Kinetic (Sorokina)**](#kinetic-rotation), **Momentum balance** (legacy 0D), **Native 1D**, **Parra intrinsic**, or **Native 1D + Parra**. Both [1D momentum balance](#1d-momentum-balance) modes offer radial diffusivity, convection, recycling, pinch, edge and thermal CX controls. Both Native 1D modes take positive momentum diffusivity, signed momentum pinch (negative is inward), and either an edge angular rotation or an optional edge radial electric field. |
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
| Operating point | **Rotation** | 1D Momentum balance and Native 1D show a 2×2 view of angular rotation, θ-averaged toroidal velocity, angular-velocity shear, and cumulative signed co-, counter- and net torque. The R–Z velocity map shows flux contours and the magnetic axis. Manual shows the signed mean, the ion-temperature-shaped velocity profile and local Mach number. Kinetic shows source profiles, density and temperature contributions, signed species fluxes, local velocities, E × B drift, Mach number, trapped pitch fraction, field-line q and midplane |Bp|. The 0D momentum balance reports a bulk velocity. |
| Operating point | **Fusion** | Thermal, beam-target, and enabled beam–beam fusion contributions, plus radial thermal and beam-target fusion power density. **Neutron source and first wall** shows the neutron source density map, wall loading, and poloidal profiles of normal current and scalar flux. |
| Operating point | **Power** | NBI accounting as **all**, **waterfall**, **sankey**, or **pie**. Distinguishes prompt losses, delayed losses, and net heating. |
| Operating point | **Results** | Scalars, Profiles, Beams, Provenance, Particle Balance and Fast Ions tables, with Copy table and scientific exports. |
| Operating point | **Assumptions** | Effective settings and normalizations, feasibility details, applicability warnings, and links for the rotation model used in the last calculation. |
| Operating point | **References** | Citations for the solved models and preset where available. |
| Scan | **Scan** | Selected quantities against central density over the entered interval. |
| Scan | **Summary** | Multi-panel density sweep and solved inputs. Export with **Summary PNG** or **Summary PDF**. |

**Beam → Geometry** shows the poloidal cross-section with a magnetic-axis marker. **Reduced 0.5D** shows the D-shaped boundary. **Analytical Miller** adds normalized poloidal-flux contours. **Calculated 2D** shows signed poloidal flux in Wb/rad with a color scale and flux contours.

**Current** evaluates on first view of a solved result and reuses its cache until a new result is available. The inductive remainder can be negative, and the decomposition uses the prescribed total current.

### 1D momentum balance

Use this steady model to ask how the same beam torque produces different rotation profiles as transport changes. Start with **Rotation → 1D Momentum balance (τφ)**, keep **Momentum confinement τφ / τE,i** at 1 and **Edge rotation** at 0 rad/s, and press **Run**. Record the inferred χφ and the radial profile. Select **1D Momentum balance (χφ)**, enter that diffusivity in m²/s and run again. With the same boundary and no extensions the two profiles coincide.

Open **Rotation → Transport extensions** to change one physical assumption at a time. To return to pure diffusion set **Edge / core χφ** to 1, set **Inward pinch λ**, **Slip length**, **Thermal CX torque** and **CX edge drag** to zero, and clear **Particle convection**. The separate **Momentum pinch [m/s]**, poloidal velocity and edge electric field entries apply only to Native 1D. Folded sections retain their settings.

| Question | Control and starting value | What to compare |
|---|---|---|
| Does weaker core diffusion explain the central peak? | **Edge / core χφ** 1 → 2 | Core shear, velocity and mean χφ |
| Does redistribution help at the same diffusivity? | **Inward pinch λ** 0 → 0.125 | Central peak and volume-wide error |
| What do escaping ions carry? | **Particle convection** off → on | Net particle flow and outward convection |
| How strongly do cold returns affect the edge? | **Recycling** 0 → 0.5, **Return depth** 0.014 m | Particle flow inside the source layer |
| Where do ions lose momentum? | **Layer share** 0 → 0.5 at 0.03 m, or **Slip length** 0 → 0.01 m | Layer torque, edge rotation and boundary stress |
| Does thermal neutral drag matter? | Enter a signed CX torque or a positive edge drag rate | Integrated CX torque and change in rotation |

These are sensitivity tests. The example values have no universal calibration. Save a run record for each comparison. Use **Results → Profiles** or scientific JSON/CSV ZIP to compare solutions on the same radial coordinate.

#### Conservation equation and geometry

Positive Ωφ is co-current. Flux is positive outward for positive angular momentum. For shell j with thermal fuel mass density ρₘ, volume ΔV and mean squared major radius ⟨R²⟩, the moment of inertia is Iⱼ = ρₘ,ⱼ ⟨R²⟩ⱼ ΔVⱼ. The source is the signed angular momentum of confined beam births deposited locally. The steady balance at each face is

$$
F_{\rm diff}+F_{\rm adv}+F_{\rm pinch}
= T_{\rm NBI}(<r)-C_{\rm CX}(<r)-T_{\rm exit}(<r).
$$

All terms are surface flows or cumulative torques in N·m. Axis flux is zero. Each shell receives the flux leaving its inner neighbour. Positive CX and exit terms remove co-current momentum. A negative term can occur in a counter-rotating region. The solver uses a fixed temperature and density background. Rotation has no feedback into the beam, thermal solution or density scan. The local source omits return-current torque, subsequent fast-ion redistribution and intrinsic rotation.

For **Reduced 0.5D**, nested similar ellipses share the lever arm R₀. The transport coordinate u is the enclosed volume fraction. Resolved equilibria use normalized poloidal flux u = ψₙ and contour integrals. In both cases the shape functions below use x = V(<r)/V, ρ = √x and approximate distance to the edge d = a(1 − ρ). Physical depth along a neutral trajectory can differ from d. The JET replay approximates ρ by normalized toroidal flux radius.

#### Diffusion and the two closure choices

The outward diffusive flux is the drop in Ω across a face times its conductance. With adjacent centres separated by Δu, the conductance is χφ ρₘ ∫ R² |∇u| dA / Δu. Interior face density is interpolated in u. The final interval ends at the edge and uses the last shell density. For q = **Edge / core χφ** > 0, the linear profile

$$
\chi_\phi(x)=\bar\chi_\phi\,\frac{2[1+(q-1)x]}{1+q}
$$

has volume mean χ̄φ. A ratio of 2 yields ⅔ of the mean on axis and 4/3 at the edge. A ratio below 1 reverses the trend.

- **χφ mode** fixes χ̄φ. The calculated response time is the excess angular momentum divided by the signed net beam torque. This mode is useful for balanced co- and counter-injection. The response time is unavailable when the net drive is too small to resolve.
- **τφ mode** sets τφ to the entered ratio times the solved ion energy time. The solver requires Σ Iⱼ(Ωⱼ − Ω_edge) = τφ T_NBI. This constrains the inertia-weighted mean above edge corotation. With pure diffusion, solve once at unit diffusivity and zero edge. The ratio of that response time to the requested time gives χ̄φ in m²/s. With extensions, solve the full equations at trial positive diffusivities and search for a single bracketed root. A prescribed time cannot determine the radial shape as well.

The time describes the total steady response to the applied beam torque. Adding another volume loss Lφ/τφ would count transport twice. A diffusivity inferred from an observed total response may already include convection, pinch and CX. Holding that coefficient fixed while enabling explicit losses is a sensitivity test. Use an independently constrained diffusive coefficient for prediction.

When |T_NBI| is at most 10⁻⁶ times the sum of absolute component shell torques, or the extended solve finds zero or multiple bracketed roots, use explicit χφ and check the signs and magnitudes of the drive and sinks. Pure diffusion with no local torque gives rigid edge corotation and an undetermined inferred diffusivity. Extended time inference requires a resolvable drive.

#### Particle confinement, recycling and convection

Select **Particle convection**. Set the **Particle confinement multiplier** under **Particle balance diagnostics**. With multiplier k (default 2), net τp = k τE,e. The thermal inventory N follows from the shell mass and the H/D/T mixture. For return fraction 0 ≤ ℛ < 1 the retained fresh supply S, gross exhaust G and gross residence time obey

$$
S=N/\tau_p,\qquad G=S/(1-\mathcal R),\qquad
S_{\rm return}=\mathcal R G,\qquad \tau_{\rm gross}=(1-\mathcal R)\tau_p.
$$

At 50% recycling two ions leave for each fresh ion supplied. Entering a gross time as a net time changes the physical source. The rotation model keeps one effective thermal species with the fuel-weighted ion mass. It uses the confinement convention of the particle diagnostic and neglects isotope-specific burn and removal. Its shell inventory and required supply can therefore differ from the separate species balance.

HI-FNS subtracts surviving beam particles from S. Each energy component uses its injection rate, capture, prompt orbit loss, CX particle loss and available delayed particle loss. The normalized confined-birth profile distributes this rate radially. The beam impulse is already in T_NBI. If the beam exceeds S, the assumed steady inventory needs additional removal. Review the particle time and beam supply before interpreting the result.

**Pellet share** splits the remaining fresh fuel between a Gaussian pellet source centred at ρ = 0.971 with width σ = 0.012 and gas. Gas and recycled births each follow exp(−d/ℓ) with independent **Gas depth** and **Return depth** in metres. Both default to 0.014 m. All source shapes are normalized using shell volume. These are effective ionization profiles. The model has no neutral trajectory, pellet ablation or wall retention calculation.

The outward current J across each face sums gas, pellet, beam and recycled births inside the surface and subtracts distributed exits. The angular momentum flow is F_adv = mᵢ ⟨R²⟩ J Ω_up, using the upstream shell for the direction of J. An inward current is possible close to a localized edge source. Cold returns enter with zero momentum. Accelerating them draws on the same conserved momentum budget, so a separate recycling drag would duplicate this loss.

#### Edge rotation, slip and distributed exhaust

With **Slip length** zero, **Edge rotation** prescribes Ω_edge. The remaining escaping ions cross with this angular velocity. A stationary boundary carries zero advected momentum even with a large particle current. Diffusive stress can still remove momentum there.

A positive slip length ℓ replaces the prescribed velocity with a stress against a stationary exterior. Solve K(Ω_last − Ω_edge) = H Ω_edge, where K is the final diffusive conductance and H = ρₘ,edge χ_edge ∫ R² dA / ℓ. HI-FNS uses the last shell density if the supplied boundary density vanishes. Increasing ℓ weakens stress at a given speed. Particle export uses the solved edge speed. This stress supplies the boundary condition once.

**Layer share** f between 0 and 1 moves fG departures into a density-weighted exponential layer proportional to nⱼ ΔVⱼ exp(−dⱼ / **Exit depth**). Each local exit rate Qⱼ removes mᵢ ⟨R²⟩ⱼ Qⱼ Ωⱼ. Subtracting Qⱼ from the current leaves (1 − f)G to cross the boundary. Layer share and recycling fraction have distinct meanings. Use the layer only for ordinary particle removal separate from charge exchange.

#### Thermal charge exchange and inward pinch

Thermal charge exchange can transfer momentum to an escaping neutral while replacing the ion with a cold ion. This can brake the plasma without a net particle loss. The **Models → CX-loss model** already acts on fast beam particles. The following controls apply only to additional thermal momentum transfer. Choose one law, or leave both at zero.

- **Thermal CX torque [N·m]** distributes a signed integrated braking torque in proportion to nⱼ ΔVⱼ exp(−dⱼ / **CX depth**). Positive values oppose co-current rotation. This imposed torque persists at zero speed. Check its sign wherever rotation reverses.
- **CX edge drag [1/s]** applies the local torque Iⱼ ν_edge exp(−dⱼ / **CX depth**) Ωⱼ. It changes sign with Ω and vanishes at rest. Neither law computes neutrals self-consistently. The JET benchmark supplies a signed published radial CX profile in place of both approximations.

An inward momentum pinch redistributes angular momentum independently of the net particle current. Its velocity is Vp = −λ P(ρ) χφ/R₀. The flux is ρₘ Vp Ω_up ∫ R² dA, with the upstream value chosen separately from particle convection. **Inward pinch λ** is dimensionless and nonnegative. P is piecewise linear through (ρ, P) = (0, 0), (0.25, 1), (ρ_peak, 5), (0.95, 0), (1, 0). Set **Pinch peak ρ** strictly between 0.25 and 0.95. Moving it inward from 0.85 moves the strongest normalized pinch toward the core. A varying χφ can shift the actual speed maximum. The interior scale comes from [Weisen et al. (2012)](https://doi.org/10.1088/0029-5515/52/4/042001). The taper and use of volume radius are modelling choices. The pinch has zero boundary flux. Its strength has no independent measurement for either replayed shot.

#### Reading the transport diagnostics

Press **Run**, then open **Operating point → Rotation → Transport** with any extension active. Compare the three outward fluxes, cumulative beam drive and losses, net particle current and shell residual. The shell residual is local beam torque minus CX, distributed exit torque and the outward flux difference. Its magnitude should be small compared with the applied torque scale. A small residual checks numerical conservation. It cannot establish that a source profile is physically correct.

**Results** includes the solved edge rate, effective time, face χφ, pinch velocity, particle rates and residuals. **Assumptions** records the selected laws. The radial electric field and R–Z map require a resolved equilibrium. In a comparison, keep the background, torque and edge conditions fixed unless they are the quantities being tested.

#### JET comparison and known discrepancy

The [JET replay and input assumptions](rotation/MOMENTUM_BALANCE.md) use approximate [Field et al. (2021)](https://doi.org/10.1088/1361-6587/ac1567) profiles. The desktop JET preset is a design point. The replay uses the two published discharges and their supplied beam and CX torques. The table gives angular-velocity RMSE in krad/s at 17 equally weighted radii from 0.10 to 0.90, without rescaling to the fitted mean.

| Model, 480 shells | #94980 gas | #96713 gas and pellets |
|---|---:|---:|
| Stage 2 diffusion only | 18.41 | 16.14 |
| Stage 3 reference, fixed τφ | 18.58 | 16.59 |
| Stage 3 reference, fixed χ̄φ | 11.26 | 17.11 |
| Fixed χ̄φ, q = 2 and 1 cm slip | 10.65 | 14.69 |
| Fixed χ̄φ, q = 2 and λ = 0.125 | 10.42 | 14.09 |
| Same weak pinch with half the exhaust in a 3 cm layer | 9.90 | 14.50 |

With fixed τφ, the zero-edge inertia-weighted means are already 62.47 and 80.91 krad/s, compared with fitted means of 47.82 and 70.85. Redistributing momentum can sharpen one core while increasing absolute error in the other shot. The weak-pinch settings were explored after inspecting these same two shots.

At ρ = 0.90, inserting the fitted rotation into the reference particle model gives convective flows of 1.22 and 1.33 N·m. The digitized TRANSP curves give about 4.44 and 4.72 N·m. Possible contributors include the assumed beam supply, neutral penetration, fuel retention, geometry and differences in particle accounting. The published TRANSP analysis omitted pellet ablation. Rotation agreement alone cannot select a unique recycling fraction, pinch or diffusivity. Use these comparisons to investigate sensitivity.

#### Stage 3D — why the particle current matters

The JET comparison separates two questions. How many ions cross a surface, and how much angular momentum does each carry? First use the published fitted rotation in both calculations. This holds angular velocity fixed and exposes differences in particle accounting. Then use the rotation solved by HI-FNS to test the combined prediction.

In the steady model, the net number of ions crossing a surface per second, J, equals the sum of births inside it minus the sum of removals. In the reduced JET geometry the corresponding angular momentum flow is approximately mᵢ R₀² Ωφ J. Dividing a published angular momentum flow by the fitted momentum per ion gives a **deuterium-equivalent current**. The inference depends on the species mixture, lever arm and rotation fit. Near a rotation zero this division is unreliable.

| Diagnostic at ρ = 0.90 | #94980 | #96713 |
|---|---:|---:|
| Stage 3C current (10²¹ ions/s) | 1.45 | 1.52 |
| Current inferred from the TRANSP curve (10²¹ ions/s) | 5.26 | 5.41 |
| Stage 3C effective particle diffusivity (m²/s) | 0.108 | 0.118 |
| Inferred effective particle diffusivity (m²/s) | 0.393 | 0.419 |
| Inferred net outward speed (m/s) | 0.742 | 0.754 |

**Particle diffusion and drift.** For a radial coordinate r in metres and effective surface area A, the outward particle flux density obeys

$$
\Gamma = J/A = -D_p\,dn/dr + n v_p .
$$

The effective diffusivity sets the drift to zero. The net speed Γ/n attributes the entire flux to flow. These are two ways of describing one current. For example, choosing Dₚ = 0.5 m²/s instead gives inward residual drifts of 0.20 and 0.15 m/s at ρ = 0.90. One density profile and one flux cannot determine both coefficients independently. The momentum diffusivity χφ and inward momentum pinch act on angular momentum. They describe different transport from Dₚ and the particle drift.

**Avoid counting the same flow twice.** With the sources and sinks held fixed, changing Dₚ and the drift changes the steady density required to carry the current. Adding a diffusion current to the source-derived J would violate particle balance. The [Stage 3D benchmark](rotation/MOMENTUM_BALANCE.md#stage-3d-particle-transport-audit) evaluates these alternatives separately. The desktop keeps the source-based current.

**Try a controlled comparison.** Enable particle convection, set recycling to 0.5 and both gas and return depths to 0.014 m. Save the result. Raise recycling to 0.9 with the same depths and compare the current at ρ = 0.90 and near the boundary. Restore 0.5 and change only the return depth to 0.05 m. A larger return fraction increases gross throughput. A larger penetration depth changes where ions are born. At the original depth only 0.071% of recycled births are inside ρ = 0.90 in the reduced JET geometry. The desktop preset has its own equilibrium and beam source, so its values can differ from the discharge replay.

**What the comparison establishes.** The two discharges give similar effective diffusivity profiles across much of the core. The inferred currents still require substantially more net particle supply inside ρ = 0.90. Changing recycling alone at the assumed short depth has little effect there. The reduced pellet source mainly affects the outermost region of #96713. The published runs used a Dα-based neutral influx and omitted direct pellet ablation. The source fits are diagnostic examples with substantial parameter trade-offs. Keep the default settings for a baseline comparison and record any assumptions used in a sensitivity test.

### Kinetic rotation

Choose **Rotation → Kinetic (Sorokina)** to study how an initially isotropic thermal population responds to a prescribed radial electric field. The model covers uniform and radially peaked sources in [Sorokina and Ilgisonis (2012), Figs. 2 and 8](https://doi.org/10.1134/S1063780X12040071). The fast calculation takes the weak-field, narrow-orbit limit. A separate benchmark follows full particle trajectories to check the approximation.

1. Select the **JET** design preset, leave the equilibrium selector unchanged and set **Plasma → Assumed q0** to **1**. Select **Circular reference** for this example. Its field uses q₀ as a constant pitch parameter.
2. Choose **Analytic (Section 5)** in the source selector and leave **Peaked source share** at **0** for the uniform control. In **Edge Eᵣ [V/m]**, enter **0** and press **Run**. Both velocity curves should vanish. This entry is required in kinetic mode. Only Native 1D can infer a boundary condition from a blank field.
3. As a sensitivity experiment, enter **−10000** V/m and run again. This specifies an inward field whose magnitude increases linearly from zero on axis. The value is illustrative. Replace it with an independent estimate for the plasma under study.
4. Open **Rotation → Midplane flows**. Compare the solid kinetic curves with the dashed local electric drift. At x = −0.8 the model gives **+2.61 km/s** toroidally. At x = +0.8 it gives **−5.64 km/s**. These are design-preset calculations. The archived profiles for discharges #94980 and #96713 supply no independent Eᵣ to test these values.
5. Change the field to **+10000** V/m. For the uniform source both components reverse in the linear approximation.

#### Surface-averaged rotation and Parra comparison

Choose **Rotation → Surface average** in **Kinetic (Sorokina)**. The left panel compares the flux-surface mean toroidal speed with the Parra intrinsic prediction. The right panel shows the corresponding outboard radial electric fields. Both use volume radius √(V/Vedge). A nonzero prescribed field adds a separate curve. The comparison uses the current background as a Stage 5 diagnostic and excludes beam torque.

For the PONTE check, select **Analytical Miller**, set both beam powers to zero, keep profile averaging on and choose **Fuel density + Ti** and **Mapped · q₀ + Ip**. Use q₀ = 1, leave the interior field blank and set **Edge Eᵣ** to zero. Run the operating point. At r/a = 0.4, volume radius ≈ 0.391, the zero-field kinetic mean is +46.4 km/s and Parra gives −149.9 km/s. The pressure-only field is −105.5 kV/m and cancels the first-order kinetic drive. Adding Parra flow gives −181.4 kV/m and a kinetic mean of −33.4 km/s.

The pressure-only reconstruction uses the selected source and zero flow. The Parra field adds −Vφ BZ at the outboard crossing with zero vertical flow. Parra uses the solved thermal Ti profile and plasma current, even when the kinetic source is analytic. The comparison requires a solved Ti profile and nonzero current for the Parra curves. The pressure and Parra fields are diagnostic inputs for this view. The prescribed field still controls the local kinetic solution. The [surface calculation](rotation/SHAPING.md#flux-surface-average) explains the weighting and limits.

#### Distribution at a midplane point

Choose **Rotation → Distribution** and select **Inboard −0.8**, **Axis 0** or **Outboard +0.8**. The solid curve uses the prescribed field profile. The dashed curve switches off the entire field with the same source and geometry. For Fig. 7 use **Peaked source share = 1**, **Circular reference**, **q₀ = 1**, a blank interior field and **Edge Eᵣ = −17987.55 V/m**. The paper uses protons at 3.36 keV, R₀ = 1.5 m, a = 0.3 m and B₀ = 2 T. HI-FNS uses the current operating point and fuel mixture.

This slice fixes the speed at the on-axis thermal speed and sets vR = 0 with the negative vertical branch for positive toroidal field. The horizontal axis is vφ/v. Each value averages the initial Maxwellian along a backward orbit over eight nominal transits. The result depends on the averaging window near the trapped–passing boundary. The first selection takes a few seconds and requires a C99 compiler available as `cc`. The plot reuses completed curves for the current run.

#### Radial force balance

Open **Rotation → Force balance** after a kinetic run. This view plots Eq. (7) of [Sorokina and Ilgisonis (2012), Fig. 3](https://doi.org/10.1134/S1063780X12040071) in kV/m. The four terms are $E_R$, $V_\phi B_Z$, $-V_Z B_\phi$ and $-(\nabla\cdot P)_R/(en)$. The dashed curve is their sum. The positive radial direction is increasing major radius, so the electric term changes sign between the two sides. For the paper's example use the uniform analytic source, circular geometry, q₀ = 1, no interior field samples and an edge field of −17987.55 V/m.

The plot uses full orbits for all moments. The momentum flux $P_{ij}=m\int v_i v_j \bar f\,d^3v$ includes bulk motion. The calculation evaluates $\partial_R P_{RR}+\partial_Z P_{RZ}+(P_{RR}-P_{\phi\phi})/R$ using centered differences on both sides of the observation point. The pressure term is independent of the other three terms. The first calculation runs in the background and may take a minute or more. It requires `cc` and caches the result for the current run.

For the paper's proton case at 3.36 keV, R₀ = 1.5 m, a = 0.3 m and B₀ = 2 T, the RMS sum across 11 positions was 3.87% of the edge field. The desktop uses 512 paired Sobol velocities, four nominal transits, 16 steps per gyroperiod and a difference half-spacing of 0.03a. The following checks change one setting at a time. The remaining variation is mainly sensitive to velocity sampling and the finite averaging window.

| Change | RMS sum / edge field |
|---|---:|
| 32 steps per gyroperiod | 3.87% |
| Half-spacing 0.015a | 4.17% |
| 1,024 velocities | 2.37% |
| Eight transits | 3.27% |
| Different Sobol scramble (seed 646 instead of 2012) | 2.02% |
| 1,024 velocities and eight transits | 2.08% |

#### Try the Section 5 density gradient

Set **Peaked source share** to **1** and **Edge Eᵣ** to **0**. Press **Run** and choose **Rotation → Source flux**. The left panel shows the toroidal number fluxes of positive ions and their hypothetical equal-mass negative partners. The right panel separates the two contributions to positive-ion flux. The solid half-sum is the common flow. The dashed half-difference measures the density-gradient contribution. Fluxes are normalized to the on-axis initial density times the thermal speed.

The source is an isothermal Maxwellian with initial density n₀/nA = 1 − s + s(1 − ρ²)², where ρ is minor radius divided by a. The entered share s varies continuously from uniform (0) to the profile in Section 5 (1). Changing s leaves the on-axis source density fixed. It changes the number of particles integrated over the volume. This setting is independent of **Plasma → Density peaking** and leaves the heating calculation unchanged.

**Why can ions move at zero field?** At a fixed point, opposite toroidal velocities sample different orbit histories. Particles arriving from denser regions have more weight. The effect reverses with charge. Thus the two number fluxes cancel at zero field, while the two electric currents add. A single-species velocity can be nonzero even when the pair has no net rotation.

Now repeat the run with an inward field. In the first-order solution the two fluxes shift by the same amount. In the paper’s example this reduces the positive-ion flux magnitude and increases the negative partner’s. Reversing the field reverses only the common contribution. Compare s = 0, 0.5 and 1 at a fixed field to separate the effect of source peaking from the effect of changing Eᵣ.

**Use flux near the edge.** Midplane velocity and Mach number refer to positive ions. HI-FNS leaves a gap where the source vanishes or the dimensionless gradient drive reaches one. The first-order expansion can lose accuracy before that cutoff. The raw normalized flux remains available. At the nominal edge finite-width trajectories can sample the dense interior even when the local source vanishes.

In the paper’s proton example at x = +0.6, the full-orbit positive-ion velocity with the same inward field changes from −12.9 km/s for the uniform source to +36.9 km/s for the peaked source. The equal-mass pair still moves in the negative direction. This is why an ion velocity and a bulk rotation estimate can give different signs.

See the [Section 5 equations and full-orbit comparison](rotation/DENSITY_GRADIENT.md) and [assessment of the five experimental references](../reports/Density%20gradients%20and%20plasma%20rotation.md).

#### Vary ion temperature and fuel density separately

Select **Plasma → profile-corrected 0-D**, choose **Kinetic (Sorokina)** and enter an edge field. Keep the operating point, field and q₀ fixed between runs. Change the source below **Peaked source share**, press **Run** each time and compare the same signed midplane position. These four controls use the solved thermal fuel density after fast-ion subtraction and the ion temperature. The analytic share is inactive.

| Source | Initial density | Initial ion temperature | What to check |
|---|---|---|---|
| **Uniform at axis values** | n(0) | Ti(0) | Field response alone |
| **Fuel density only** | n(ρ) | Ti(0) | Density drive at fixed temperature |
| **Ion temperature only** | n(0) | Ti(ρ) | Temperature drive without a density slope |
| **Fuel density + Ti** | n(ρ) | Ti(ρ) | Both parts of the ion pressure gradient |

**Check the desktop run.** With the JET design preset, Circular reference, Reduced 0.5D, q₀ = 1 and edge Eᵣ = −10000 V/m, the thermal calculation gives Ti(0) ≈ 8.89 keV. At x = +0.4 the four rows above give −2.82, −1.68, +2.70 and +3.58 km/s respectively. At x = −0.4 the combined profile gives −2.04 km/s. The outer endpoints are blank for this combined case because both n and Ti vanish there.

Open **Rotation → Profiles and gradients**. The left panel divides each input by its own axis value. The right panel splits the positive-ion toroidal flux into density, temperature and electric-field terms. Their signed sum is the positive curve in **Source flux**. All fluxes use the same initial n(0) and thermal speed at Ti(0). Open **Midplane flows** for the dimensional velocities.

**Why hotter regions matter.** Raising Ti at fixed density broadens a Maxwellian. It reduces the population at low speeds and increases the fast tail. Passing and trapped ions with opposite toroidal velocities sample different radii. The faster ions carry more momentum and typically travel farther radially. The two changes in population cancel in a simple particle count but leave a directed velocity moment. In this approximation the two gradient terms are proportional to Ti d ln n/dr and dTi/dr. Together they equal (1/n) dpᵢ/dr with Ti in energy units.

**Why the controls do not add directly.** With Ti falling outward, the temperature slope contributes to co-current flow on the outboard side for the examples below. The lower local Ti also weakens the existing density term. Switching from **Fuel density only** to **Fuel density + Ti** measures both changes. Near the edge the second change can be larger and the velocity can decrease. A hollow temperature profile reverses the direct temperature contribution. The electric field can oppose or reinforce the combined pressure response.

For the digitized #94980 profile at x = +0.4 and an assumed edge field of −10 kV/m, the reduced model gives +1.51 km/s from density, +5.12 km/s from temperature and −2.80 km/s from the field. The total is **+3.83 km/s**, compared with **−0.53 km/s** for density alone at the axis temperature. For #96713 the corresponding totals are **+9.24** and **+2.52 km/s**. The [two-discharge comparison and derivation](rotation/TEMPERATURE_GRADIENT.md) gives the full-orbit results, convergence checks and replay commands. The desktop JET preset solves its own profiles. Selecting it does not load a discharge.

#### Reading the midplane plots

#### Elongation and triangularity at fixed q or fixed current

Choose a geometry below the kinetic source selector. All five source options work with all four geometries. The choice affects the kinetic diagnostic only. The thermal solver retains its own current, q input and equilibrium settings.

| Geometry | Held fixed in the kinetic calculation | What to check after Run |
|---|---|---|
| **Circular reference** (default for older files) | κ = 1, δ = 0 and the entered q₀ | Reproduces the original circular calculation. The implied current can differ from the machine value. |
| **Shaped · fixed q** | The entered q₀ and, at fixed a/R₀, the same field-line q profile across shapes | The implied current changes with κ and δ. |
| **Shaped · fixed Ip** | The magnitude of the entered plasma current | The edge Ampère integral determines the kinetic q₀. Changing **Assumed q0** can still change the solved thermal source. |
| **Mapped · q₀ + Ip** | Both the entered q₀ and current magnitude | The pitch changes across surfaces. Solved thermal profiles use the enclosed volume of the analytic surfaces. |

1. Set **Elongation kappa** and **Triangularity delta** under the machine inputs. To isolate elongation, set δ = 0 and compare κ = 1, 1.2, 1.4, 1.7 and 2. For triangularity, keep κ = 1.7 and try δ = −0.4, −0.2, 0, 0.2 and 0.4.
2. Start with **Analytic (Section 5)**, share 0, and an inward edge field of −10000 V/m. Run each shape with **Shaped · fixed q** at q₀ = 1. Repeat with **Shaped · fixed Ip** at 3.5 MA. Inspect **Magnetic geometry** for q and |Bp|. A fixed q profile can still rise towards the edge. The readout gives the kinetic current and axis q₀.
3. Compare **Midplane flows** at x = −0.4 and +0.4. Repeat with **Fuel density + Ti** to see how the pressure gradient changes the sign. Desktop shape edits can also change the thermal solution. Use the [controlled JET comparison](rotation/SHAPING.md) to hold the source profiles identical across shapes.

**Why the trend reverses.** At fixed q, elongation increases the midplane poloidal field. A given change in toroidal mechanical momentum then requires less radial displacement, so passing ions sample a smaller difference in source and potential. At fixed current the longer shaped contour changes the field normalization. For these JET inputs, q₀ increases faster than κ, the midplane poloidal field weakens and the response grows. Triangularity also changes the time spent at different field strengths around the surface.

**JET example with both gradients.** At x = +0.4, raising κ from 1 to 2 at δ = 0 lowers the full-orbit velocity from 3.91 to 2.13 km/s for #94980 and from 9.09 to 4.93 km/s for #96713 at fixed q. At fixed current it rises from 6.77 to 8.69 and from 15.46 to 19.88 km/s respectively. HI-FNS reproduces both trends. The [radial plots and error table](rotation/SHAPING.md) show where the profile agreement deteriorates. These are controlled calculations using digitized JET sources, a = 1 m and a prescribed electric field. The JET design preset uses a = 1.25 m and solves its own profiles.

#### Nonuniform electric fields and equilibrium mapping

**Interior Eᵣ [V/m]** accepts outward-positive samples at equally spaced interior radii. The axis field is zero. Enter the last value separately in **Edge Eᵣ**. For example, enter `3000, 5000, -2000`, and set the edge to −10000 V/m. This places the three samples at r/a = 0.25, 0.50 and 0.75. A blank interior keeps the original linear field. To switch the field off, clear the interior and set the edge to zero.

Choose **Mapped · q₀ + Ip** for the current-constrained analytic field with radial shear. Use **Eᵣ and mapping** to inspect the outward field and compare the source radius with r/a. Both midplane branches show the same signed outward field. The radial component in cylindrical coordinates reverses on the inboard side. **Magnetic geometry** shows the resulting q and |Bp|. Check the source coordinate before interpreting pressure gradients. In this mode the desktop maps thermal volume radius and local Te through the shaped volume integral. The analytic Section 5 source remains a function of r/a.

The [JET field and mapping benchmark](rotation/JET_MAPPING.md) uses the published toroidal-flux coordinate for both discharge sources. It estimates Eᵣ from pressure and fitted rotation with zero poloidal velocity. Use it to test sensitivity to the field and orbit width. Fitted rotation enters the calculation, so agreement cannot independently validate measured rotation. The benchmark uses an analytic equilibrium constrained by the published current and magnetic field. Shot-specific EFIT files and independent Eᵣ samples were unavailable. At x = +0.4, HI-FNS and full orbits give 62.20 and 63.16 km/s for #94980, and 101.93 and 102.36 km/s for #96713. See the benchmark for the inboard differences, time-window checks and full profiles.

#### Reading the midplane diagnostics

The horizontal coordinate is **x = (R − R₀)/a** at Z = 0. Negative x is inboard and positive x is outboard. Select equal |x| on either side to compare the same magnetic surface. Positive toroidal velocity follows the plasma current. Positive vertical velocity points up on both sides. **Mach number** uses bulk Ti and Te for the analytic source. For profile controls it uses the selected source Ti and the local solved Te. **Trapped fraction** gives the fraction of local isotropic pitch directions that mirror in the unperturbed field. It does not measure particle loss.

**Check the approximation before interpreting a run.** For a linear field both the response parameter |Eᵣ(a)|q₀R₀/(κa|B₀|vT) and the orbit scale q₀ρL/(κa) should be small compared with one. Large shifts of the trapped boundary, finite orbit widths near the axis and orbits crossing the plasma edge require extra care. For tabulated fields the reference uses the axis limit of Eᵣ/(r/a). With shear or a varying electric field, inspect the local response across the full profile. For the four profile controls the field and orbit scales use the axis temperature. **Max local response** gives the largest of the four local ratios over nonzero source samples. Check the local field, density, temperature and combined gradient parameters in **Results → Profiles** as well. Each should be much smaller than one. Gaps mark zero n or Ti or a velocity response parameter of at least one. The profiled flux also has gaps at zero n or Ti. Use the kinetic q₀ and κ shown above the plot. The kinetic field is prescribed independently of the thermal equilibrium.

Each local source Maxwellian is isotropic and initially at rest. Its collisionless relaxation samples the field along whole orbits. Trapped particles reverse their parallel motion, while passing particles retain a signed transit average. Their combined toroidal flow can change sign across the midplane even where the toroidal component of E × B drift has the same sign on both sides.

**Comparison with other models.** The 1D momentum model solves for angular velocity on a flux surface. The kinetic model gives local velocities at two different points on that surface. Comparing either point directly with a fitted surface angular velocity can give a misleading discrepancy. Kinetic mode leaves the thermal balance and reactivity unchanged. Beam power can heat the background, but this calculation adds no NBI torque. It does not solve for Eᵣ or model collisions, wall interception, recycling or replenishment.

**Results → Profiles** and the scientific export retain both branches on `rotation_midplane_x`. See the [derivation, full-orbit check and numerical example](rotation/KINETIC.md) for the assumptions and reference calculation.

### Native 1D and other rotation options

For **Native 1D**, click **Run**. If **Models** is set to **Reduced 0.5D**, Run switches the operating point to **Analytical Miller**. You can also select **Calculated 2D**. HI-FNS builds the steady rotation solution from its equilibrium, thermal profiles and signed beam deposition. The radial axis uses normalized poloidal flux. The R–Z view uses the same solution to evaluate vφ = RΩφ. The radial velocity uses a uniform geometric poloidal angle about the magnetic axis. Positive rotation is co-current. Native rotation quantities appear under **Results → Scalars → Rotation** and on the rotation grids in **Results → Profiles**. **Assumptions** lists the transport settings and source limits, and **References** links to the solver documentation.

Select **Radial electric field** in the **Rotation** tab to plot the main-ion pressure-gradient, toroidal-flow, poloidal-flow, and total contributions at the outboard magnetic midplane. The plot uses kV/m and positive values point outward. Positive poloidal velocity is along the geometric toroidal unit vector crossed with the outward normal. The poloidal velocity is a prescribed constant and defaults to zero. HI-FNS converts its co-current-positive angular velocity to the geometric toroidal convention for the force balance.

Select **Mach number** for the signed radial profile. HI-FNS divides the θ-averaged toroidal velocity by the local isothermal ion sound speed, √[e (Tₑ + Tᵢ)/mᵢ] with temperatures in eV and the fuel-composition-weighted mean ion mass. Positive is co-current. Results include the profile and peak absolute value. Manual and 0D momentum-balance modes report a bulk Mach number using the bulk temperatures.

Leave **Edge Eᵣ [V/m] (+ outward)** blank to use the edge angular velocity. Enter an independently supplied outward-positive field at the last closed flux surface to infer the edge angular velocity. The conversion takes the pressure derivative per unit charge density from the last interior shell centre and applies the edge magnetic geometry. It works with both Native 1D modes and both resolved equilibria. With NBI off, the pressure and any prescribed flow still contribute. The readout shows signed beam torque power, the sum of shell beam torque times angular velocity, as a diagnostic. The power is calculated after the rotation solve and has no feedback into the thermal calculation.

The native calculation assigns the angular momentum of confined beam births locally. It omits return-current torque, delayed losses and post-birth orbit redistribution. Native 1D runs after the operating-point solve with stationary-target reactivity.

For **Parra intrinsic**, set both NBI powers to zero and supply auxiliary heating as needed for a feasible operating point. Use an ion-temperature profile with radial variation. Run uses Analytical Miller when the input equilibrium is Reduced 0.5D. The model applies the hollow-profile scaling locally to the solved ion temperature, with zero edge velocity and no pedestal correction. It uses −18 (km/s)·MA/keV multiplying the temperature difference divided by the plasma-current magnitude in the co-current-positive convention. This radial extension and the use of the LCFS as the reference are HI-FNS assumptions. The published fit covers core differences in selected hollow profiles. [Parra et al. (2012), open preprint](https://arxiv.org/abs/1108.6106)

**Native 1D + Parra** adds the zero-edge intrinsic estimate to the Native 1D response on the same solved thermal and equilibrium background. The prescribed edge rotation applies once to the combined result. The radial velocity plot and Results show the two contributions and the total. The R–Z velocity map shows the total, and the torque map shows only enclosed NBI torque. This superposition keeps transport coefficients and the thermal background fixed and does not model feedback from the combined flow. With NBI and edge velocity set to zero, it recovers the Parra profile up to radial sampling.

**Manual v_phi** takes the signed mean ⟨vφ⟩ in m/s. Positive values are co-current. In **Rotation**, compare the radial profile with its dashed mean, or select **Mach number**. With profile averaging off, the velocity is uniform. With profiles on, the model uses

```
⟨X⟩ = ∫ X n_fuel m_ion dV / ∫ n_fuel m_ion dV
vφ(ρ) = ⟨vφ⟩ Ti(ρ) / ⟨Ti⟩
```

The thermal fuel density excludes fast ions. The H/D/T mixture is constant across the radius, so its mean ion mass cancels. The volume coordinate uses dV = 2 V ρ dρ. A peaked Ti profile gives an axis speed larger in magnitude than the entered mean. No edge value is imposed. A nonzero mean requires positive mass-weighted Ti.

**Results → Scalars → Rotation** and the scientific export retain the input mean as `rotation.velocity` and report the axis velocity separately. **Results → Profiles** includes the local velocity and Mach number. Mach is undefined where the sound speed vanishes. The 0D operating point, density scans and beam–target reactivity continue to use the prescribed mean. The radial profile is diagnostic and requires no equilibrium switch.

**Momentum balance** computes a bulk velocity and net NBI torque using a positive ratio of momentum confinement time to ion energy confinement time. Both models show their scalar results in **Rotation** and **Results → Scalars → Rotation**. Positive velocity is co-current.

The **Assumptions** buttons and the **References** entries follow the last calculated rotation model. Kinetic, Native 1D and Parra each link to their own source. The combined Native 1D + Parra model shows both of its sources. To arrange external verification, share the [Stage 6 benchmark handoff](rotation/TGYRO.md#files-to-request-from-run-teams).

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

Expand **Particle balance diagnostics** at the bottom of the input rail. Set the particle confinement multiplier (0.01–1000, default 2.0) and effective gas temperature in kelvin (positive, default 273.15 K), then press **Run** to include the assumptions in the next solved snapshot. The multiplier acts on the solved electron energy confinement time. It also sets the net particle time for 1D momentum balance when **Particle convection** is enabled. Presets and NEW MACHINE reset both fields. [Configuration settings](CONFIGURATION.md#particle-balance-settings)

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
