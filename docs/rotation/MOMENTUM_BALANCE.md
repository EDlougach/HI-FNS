# Steady 1D momentum balance

## Diffusion baseline

The desktop uses a fixed thermal background. In a shell with thermal fuel mass density ρₘ, volume ΔV and mean square major radius ⟨R²⟩, the moment of inertia is I = ρₘ ⟨R²⟩ ΔV. A beam birth deposits signed angular momentum locally. The desktop integrates each confined birth profile and multiplies its shell rate by the signed angular momentum per particle. The JET replay supplies the already integrated TRANSP beam torque instead.

Let x increase outward. The outward angular momentum flow F across a face in N m equals the cumulative torque applied inside that surface. With F = 0 on axis and Tⱼ the signed shell torque,

    Fⱼ = Σ(k ≤ j) Tₖ
    Kⱼ = ρₘ,face ∫face R² |∇x| dA / Δx
    Fⱼ = χφ Kⱼ (Ωⱼ − Ωⱼ₊₁)

Interior Δx is the spacing of adjacent shell centres. The last interval ends at the prescribed edge Ωₑ and uses the last shell density. The solver interpolates interior face densities linearly in x. The velocity rises inward wherever F is positive. The shell solution is the sum of these steps starting at the edge.

For resolved equilibria x is normalized poloidal flux and the metrics use the actual contours. Reduced 0.5D uses similar concentric ellipses, x = ρ² = V_enclosed/V, a constant lever arm R₀ and the operating-point volume V. The squared coordinate gradient averaged at fixed x is 2 x (1 + κ⁻²)/a² for elongation κ and minor radius a. The face integral becomes V R₀² times this factor. The internal case format uses the existing psi_n_edges array for x. Plots and exports explicitly identify reduced volume fraction.

## What the time input determines

Only the angular momentum above rigid edge corotation is attributed to the drive. For fixed coefficients, pure diffusion has a simple scaling. At χ₀ = 1 m²/s and Ωₑ = 0, solve for u. At any positive constant χφ the velocity steps are multiplied by χ₀/χφ.

    τ₀ = Σ Iⱼ uⱼ / T_net
    τφ = (τφ / τE,i) × solved τE,i
    χφ = χ₀ τ₀ / τφ
    Ωⱼ = Ωₑ + (χ₀ / χφ) uⱼ

The solver computes the final response and reports Σ Iⱼ (Ωⱼ − Ωₑ) / T_net. There is no separate volume damping or shear time. This is a steady response time for the applied torque shape. It need not equal a free-decay eigenmode time. The time alone cannot determine a radial function χφ(x). The baseline uses a single constant. With extensions the prescribed shape has only one free amplitude.

With zero shell torque the response is rigid and an inferred coefficient is unavailable. When the net torque is at most 10⁻⁶ of the sum of all absolute component shell torques, or the signed trial time is nonpositive, specify χφ directly. The threshold is a numerical guard. The explicit mode handles torque dipoles even with zero net drive.

## Stage 2 JET replay

Run from the checkout with the project Python environment.

```sh
python -m benchmarks.jet_momentum_balance
```

The two JSON files under `output/jet_momentum_balance` include the sampled velocity, angular velocity, torque, error and budget checks for 40, 120, 240, 480 and 960 shells. The script checks the solution against direct radial integration, verifies the effective time, repeats it with explicit χφ and tests the finite edge shift.

[Field et al. (2021)](https://doi.org/10.1088/1361-6587/ac1567), UKAEA-CCFE-PR(21)35, Fig. 2, Table 3 and Figs. C1–C4. The [archived input readings](../../benchmarks/examples/jet-rotation-profiles.json) are approximate digitizations at intervals of 0.05 in normalized toroidal flux radius. The earlier benchmark identifies the 10–12 s profiles with the 50–52 s energy table after a time shift. The #96713 axis reading of 149 krad/s differs from about 130 in the text. The comparison excludes the inner and outer 10% and uses the same 17 points for each case. There is no independent measurement of intrinsic torque in this comparison.

We take ρ² as volume fraction, R₀ = 2.96 m, a = 1 m, κ = 1 and m = 2 atomic mass units. The volume is fixed from Wᵢ = 1.5 V ∫ nᵢ Tᵢ dx with temperature in joules. The torque input is the enclosed NBI torque. Local readings were digitized separately and serve only as a plot reference. The electron background and injected power fields required by the solver interface are unused placeholders. The replay tests transport with supplied torque and assumes zero intrinsic torque, pinch, convection and CX drag.

| 480-shell result | #94980 | #96713 |
|---|---:|---:|
| Wᵢ / Pᵢ (MJ / MW) | 3.35 / 9.3 | 4.84 / 11.5 |
| τφ = τE,i (s) | 0.3602 | 0.4209 |
| Unit-diffusivity response time (s) | 0.22925 | 0.26228 |
| Inferred χφ (m²/s) | 0.6364 | 0.6232 |
| Net torque (N m) | 24.10 | 28.96 |
| Previous mean-constrained diffusion RMSE (krad/s) | 19.09 | 15.53 |
| Zero-edge RMSE (krad/s) | 18.41 | 16.14 |
| Fitted edge at 9 krad/s, RMSE (krad/s) | 27.00 | 21.40 |
| Mean-matched 1D shape RMSE (krad/s) | 3.18 | 17.48 |
| Mean-matched Manual shape RMSE (krad/s) | 13.38 | 10.61 |

The older diffusion calculation set the total momentum and used a reference drive proportional to inertia to set the shear scale. The new one fixes the edge and uses the actual drive to set that scale. Only the shape scores use measured mean rotation. Differences in these two shots alone cannot establish a universal transport coefficient.

## Stage 3 JET replay

The [User Guide](../USER_GUIDE.md#1d-momentum-balance) defines the extended steady equations, sign conventions and desktop controls. Use the project Python environment from the checkout.

```sh
python -m benchmarks.jet_stage3
python -m benchmarks.jet_stage3 --scan
```

Both commands call the same `solve_momentum_balance` as the desktop. The first runs seven cases with two closures for each discharge. The second includes a 120-setting factorial scan. Output in `output/jet_stage3/{94980,96713}.json` includes the Stage 2 reference, all sampled angular velocities and scores, the 480-shell flux decomposition for named cases, particle rates, time, inferred or fixed mean χφ and conservation errors.

**Inputs.** The replay uses Stage 2 thermal profiles, enclosed drive, 2 u ions and the same 17-point absolute score. Each of the signed CX profiles is digitized from the middle panel of Fig. C3 or C4. The final reading near 0.99 continues to the last face. The measured-fit target and interpretive torques share data. This tests the transport equations with prescribed inputs, independently of desktop beam tracing.

**Particle sources.** Use ℛ = 0.5 and nominal net time 2 Wₑ/Pₑ, with (3.18 MJ, 10 MW) and (3.71 MJ, 11 MW). The beam rate is 20% of N divided by this nominal time and follows the positive part of local beam torque density. Keep its absolute rate when changing the time convention. Divide the remaining supply between gas and pellets in ratios 2.3:0 and 1:1.3. In the gross-time experiment the same nominal number is interpreted as gross, giving twice the net time at this recycling fraction. This varies the physical source. A consistent conversion of both time and definition would yield identical flows.

**Scan.** Cross the two time conventions with four edge choices (stationary, 9 krad/s, 1 cm slip, all exits in a 3 cm layer), three edge/core χ ratios (1, 2, 0.5) and five pinch multipliers (0 to 1 by 0.25). For each shot, `fixed` uses the Stage 2 diffusivity as a mean. The `total` option instead varies that mean until the momentum above edge corotation divided by applied NBI torque equals Wᵢ/Pᵢ. The numerical search samples half-octaves from 2⁻¹⁴ to 2¹⁴ times the absolute unit-response estimate, falling back to a scale of 1 m²/s for a zero estimate. A single bracketed root is required. This scan cannot rule out roots outside the search or unresolved tangencies.

| Shared settings improving both discharges | Fixed mean χ | Fixed time |
|---|---:|---:|
| Relative to Stage 2 | 14 | 0 |
| Relative to Stage 3 reference | 4 | 0 |
| Relative to both | 2 | 0 |

The two settings overcoming both baselines use 1 cm slip and an edge/core ratio of 2 without pinch. Their net-time scores are 10.65 and 14.69 krad/s. The gross-time test gives 11.24 and 14.48. The later `weak` and `weak_half` tests are outside the initial scan. Interpret the small gains cautiously given the approximate curves, assumed volume coordinate and absent discharge-specific neutral model.

## Stage 3D particle transport audit

Run the audit separately from the Stage 3C scan. Its two JSON files contain the comparison and the individual controls. The second run checks grid sensitivity.

```sh
python -m unittest -v benchmarks.jet_stage3d_acceptance
python -m benchmarks.jet_stage3d
python -m benchmarks.jet_stage3d output/jet_stage3d/refined --shells 960
```

### Inputs and physical conventions

The spectra of ion sources and raw TRANSP run files for 94980H07 and 96713H04 were unavailable. The audit uses [Field et al. (2021)](https://doi.org/10.1088/1361-6587/ac1567), Fig. 2, Tables 1–3 and Figs. 5(b) and 6(b) of the journal article. The preprint calls these C3(b) and C4(b). The magenta curve is the **surface integrated** convective angular momentum flow in N·m. Local divergence and surface flow have different units. The digitized values stop at ρ = 0.99. No value at 1 is inferred. Interpolate the angular velocity from the existing 21-point replay. The figures show 10–12 s averages. As in Stage 3C, use the stored energies in the 50–52 s table under an assumed time shift.

In the fixed, single-ion geometry use J* = Fconv / (m R₀² Ωfit), with m = 2 u and R₀ = 2.96 m. With enclosed volume Vρ² and r = aρ, the effective area is 2Vρ/a. This is an equivalent circular representation of flux-surface transport. Real geometry, a species-weighted sum of flows, motion of surfaces and correlations between fluctuating quantities can change the inferred current. The ratio of time averages need not equal the mean of instantaneous ratios. A 20% change in momentum per ion rescales J* inversely. To explain the entire ρ = 0.90 discrepancy at fixed current by the lever arm or rotation alone would require multipliers of 3.63 and 3.56 on their product R²Ω.

The [TRANSP balance equations](https://arxiv.org/abs/2406.07781), §IV, Eqs. 25–27 and Table V, start from the volume integral of net sources less the density storage term. The [particle balance](https://transp.pppl.gov/modules/ptcl_balance.html) includes species, beam, gas and recycling rates. The electron and ion settings can differ. In HI-FNS the steady source integral includes the confined beam, retained gas and pellets and recycled ions minus local exits. The Stage 3D replay sets local exits to zero. It keeps the Stage 3C gas/pellet split, net time and imposed beam and CX torques unless a control explicitly changes the particle source. Beam torque and particle deposition have different radial shapes in general. The replay uses the positive local beam torque density as a particle shape proxy.

### What follows from the inferred current

At ρ = 0.90, the enclosed inventories are 4.24 and 4.63 × 10²¹ ions. Supplying the shortfall from inventory alone for two seconds would require more ions than these reference inventories. Instantaneous storage and moving flux surfaces still merit checking in the run files.

Define Γ = J/A, D_eff = −Γ/(dn/dr), v_eff = Γ/n and the drift consistent with any trial D as v = (Γ + D dn/dr)/n. The slope at 0.90 uses the 0.85 and 0.95 readings. The two one-sided choices give 0.315–0.525 and 0.348–0.528 m²/s for D_eff. This sensitivity is a discretization check. It does not include measurement errors. Avoid inversion at a flat density profile or zero rotation. A separate forward calculation integrates dn/dr = (v n − Γ)/D inward from the supplied edge density using piecewise constant midpoint Γ. Particle sources stay fixed. Under these assumptions D and v change n, keeping J identical.

In the transfer test, infer a coefficient on one shot and apply it to the other shot's density, geometry and fitted rotation. Scores cover 13 equal-weight radii from 0.30 to 0.90. A constant D and a piecewise linear D through 0.30, 0.60 and 0.90 are least-squares fits in torque units to the source shot only. The pointwise D uses centred density differences. The wider check uses a local linear fit to up to five knots, excluding the last closed flux surface.

| Convection RMSE (N·m) | Target #94980 | Target #96713 |
|---|---:|---:|
| Stage 3C source balance | 1.233 | 1.836 |
| Constant D from other shot | 0.800 | 1.402 |
| Net speed profile from other shot | 0.551 | 0.744 |
| Three-node D from other shot | 0.167 | 0.248 |
| Pointwise D from other shot | 0.159 | 0.262 |
| Pointwise D, wider slope | 0.133 | 0.231 |

The three-node D curves inferred on #94980 and #96713 are respectively (0.128, 0.176, 0.412) and (0.103, 0.195, 0.433) m²/s. Applying these curves across shots still needs an additional 4.34 and 3.79 × 10²¹ ions/s inside 0.90 in the target shots. This is a consistency test between two interpretive curves. Both share analysis assumptions, and the transfer uses the target rotation.

### Neutral penetration and recycling

The model normalizes each birth profile with shell volume. At 14 mm depth the fraction of returns inside 0.90 is 0.000710. Raising recycling from 0.5 to 0.9 multiplies the returned rate by nine at fixed retained fresh supply. The resulting convection at 0.90 is only 1.26 and 1.36 N·m. At 0.99 it rises to 12.35 and 12.93 N·m, compared with 12.08 and 6.67 from the figure. The return fraction that would close the 0.90 deficit at 14 mm is approximately 0.9986 in each case. This is a diagnostic of the assumed shape. Such a large gross rate would severely overshoot the edge. Removing the pellet births at fixed gas and beam changes the second shot by only −0.002 N·m at 0.90 and by −1.62 N·m at 0.99. Reassigning those births to gas instead holds the total fresh supply fixed.

For a separate neutral survival check, set nₑ,ped to 5.9 and 4.8 × 10¹⁹ m⁻³, nₑ,sep/nₑ,ped to 0.23 and 0.20, and Tₑ,ped to 810 and 760 eV (Table 2). Linearly ramp nₑ and Tₑ from the edge at 100 eV across 2, 4 or 6 cm. Hold the pedestal values through the remainder of a 10 cm radial path. The [Voronov H I fit](https://doi.org/10.1006/adnd.1997.0732) uses u = 13.6/Tₑ[eV] and k = 2.91 × 10⁻¹⁴ u^0.39 exp(−u)/(0.232+u) m³/s. The single-pass survival probability for a D atom with kinetic energy E and speed v₀ = √(2E/m) is exp(−∫ nₑ k ds / v₀). Use the H fit as a D approximation.

For a 4 cm ramp, radial 3 eV atoms survive to 0.90 with probabilities 0.079% and 0.285%. At 30 eV these rise to 10.46% and 15.67%. If every survivor ionizes inside that surface, supplying the deficit solely from the original recycled population would require about 51% survival. At 80% recycling the required survival falls to about 13%. A fitted exponential depth is an effective birth distribution. It does not measure the mean free path of a particular neutral. The check omits molecular processes, oblique trajectories, CX redistribution, secondary neutral production and wall physics. [FRANTIC](https://transp.pppl.gov/nml/neutrals.html) distinguishes warm recycling, cold gas and volume sources. The published analysis determined boundary influx from midplane Dα with S/XB = 10 and omitted direct pellet ablation.

### Sensitivity fits and limits

The settings below minimize squared **torque** residuals with fitted angular velocity. Bounds are 0–0.98 for return fraction, 3–300 mm for effective return depth, and 0.25–3 times the original beam particle rate where that rate varies. All runs use the same imposed NBI torque. Holding net supply fixed while increasing the broad source reduces retained non-beam fuelling. The broad term can represent missing volume sources. No independent measurement of a beam correction is available.

| Fit | #94980 fraction / depth (mm) | #96713 fraction / depth (mm) |
|---|---:|---:|
| Two radii 0.90 and 0.99 | 0.844 / 44.4 | 0.683 / 75.0 |
| 22 equal-weight points 0.20–0.99 | 0.835 / 39.5 | 0.611 / 133.4 |
| Trapezoidal radial weights | 0.791 / 55.0 | 0.528 / 195.3 |
| Shared parameters, 22 points per shot | 0.757 / 58.9 | 0.757 / 58.9 |
| Free broad source, 22 points | 0.847 / 31.9 | 0.685 / 54.3 |

The free broad-source factors are 1.91 and 2.03. Interpreted literally at an assumed mean energy of 80 keV with complete retention, they would require 36.8 and 40.0 MW, exceeding even the total auxiliary powers 29 and 33 MW. The beam energy distribution and deposition must be verified before assigning this term to NBI. With direct pellet births removed and the remaining supply refitted, #96713 gives 0.833 / 45.5 mm and a factor of 2.08. The alternative fits show the ambiguity.

The separate ten-point fits use 0.20–0.80 in steps of 0.10, then 0.92, 0.95 and 0.97. The twelve other radii, including 0.90 and 0.99, give convection RMSE of 4.48 / 2.83 N·m for Stage 3C, 1.14 / 0.78 for return fraction and depth, and 0.73 / 0.24 with a free broad source. These held-out radii belong to the same smooth data. They provide a check on interpolation, not independent discharge validation. Perturbing the two target torques by ±20% independently changes the two-point lengths to 35–59 and 51–148 mm. The perturbations are scenarios, not confidence intervals.

Solving the momentum equation again with the 22-point return fits changes the 17-point rotation RMSE at fixed mean χφ from 11.26 / 17.11 to 7.84 / 20.38 krad/s. At fixed τφ it changes from 18.58 / 16.59 to 19.84 / 15.64. The two closures give opposite shifts. Keeping the Stage 3C reference lets users distinguish numerical reproduction from physical validation.

### Output fields and direct TRANSP check

Each JSON file gives the radial knots, digitized curve, equivalent current, fit masks, transport diagnostics, neutral test, transfer results and a 42-case recycling/depth scan. The main scenario arrays use the common fitted rotation. The nested rotation entries use the **solved** rotation and include convective flow on the comparison knots, angular rates at 21 positions 0–1 and the shell residual. Rates ending in _1e21_s use 10²¹ ions/s. The raw source rates use ions/s and the two confinement times use seconds. The diagnostics and transfer arrays have their own radii.

The decisive follow-up is to align the H07 and H04 time bases, shell volumes, flux-surface metrics, species and angular velocity. Integrate volumetric MCONV with each time slice's matching zone volumes before averaging. Check units, signs and grid locations in the files. Compare against ion balance (IPBAL), inventory changes, boundary Dα normalization, beam births, halo, recombination, gas and recycling ionization, CX returns, DIFFD and VELD. Use MDOT, M0NET, MVISC and TQIN to check the remaining torque balance. Never add DIFFD and VELD as independent fluxes when each represents the same total current.
