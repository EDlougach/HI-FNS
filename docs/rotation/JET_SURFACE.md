# Stage 5 JET flux-surface comparison

The [replay](../../benchmarks/jet_surface.py) compares #94980 and #96713 on the same analytic surfaces. It extends the [midplane benchmark](JET_MAPPING.md) to a full poloidal integral. The two shots share the geometry and transport controls, while their measured profiles and TRANSP torque inputs differ.

| Discharge | Surface comparison | Field and transport sensitivity | Numerical profiles | Summary | Full-orbit samples |
|---|---|---|---|---|---|
| #94980 | [Plot](../../benchmarks/results/jet-surface/94980-comparison.png) | [Plot](../../benchmarks/results/jet-surface/94980-sensitivity.png) | [CSV](../../benchmarks/results/jet-surface/94980-profiles.csv) | [JSON](../../benchmarks/results/jet-surface/94980-summary.json) | [JSON](../../benchmarks/results/jet-surface/94980-orbits.json) |
| #96713 | [Plot](../../benchmarks/results/jet-surface/96713-comparison.png) | [Plot](../../benchmarks/results/jet-surface/96713-sensitivity.png) | [CSV](../../benchmarks/results/jet-surface/96713-profiles.csv) | [JSON](../../benchmarks/results/jet-surface/96713-summary.json) | [JSON](../../benchmarks/results/jet-surface/96713-orbits.json) |

## Inputs and conventions

[Field et al. (2021), Fig. 2(a–b), Table 3 and Figs. 5–6](https://doi.org/10.1088/1361-6587/ac1567) provide the basis for the [digitized inputs](../../benchmarks/examples/jet-rotation-profiles.json). The fitted 10–12 s profiles use normalized toroidal flux radius. The energy table uses the corresponding shifted 50–52 s interval. Electron temperatures are approximate readings of the red curves in Fig. 2(a) at 0.05 intervals, with the 0.1 keV separatrix assumption from Table 2. The Mach comparison inherits the uncertainty of these readings. The script interpolates the profile knots in squared toroidal radius with a monotone cubic.

The geometry is the same as in the mapped JET benchmark. R₀ = 2.96 m, a = 1 m, κ = 1.6, δ = 0.25, B₀ = 3.3 T, Ip = 3.5 MA and q₀ = 1. The shape and current profile are representative. The 1D solver uses a reduced volume coordinate and constant inertia lever arm. The kinetic solver maps the same input knots by toroidal flux. The volume mapping is used for the manual and 1D calculations. All plotted velocities use the shaped geometry and the same co-current convention.

For rigid rotation on each surface, the measured, manual and 1D velocities are Ω times ⟨R²⟩θ/⟨R⟩θ, where θ is the surface parameter. The kinetic model averages its local toroidal moment using the same volume Jacobian. See the [derivation](SHAPING.md#flux-surface-average). The fitted angular velocity is projected onto the assumed geometry, so its surface speed is an estimate. The kinetic result describes local collisionless relaxation averaged over a surface. It lacks the torque-driven momentum inventory of the 1D solution.

The manual input is R₀ times the measured thermal-ion mass-weighted mean angular velocity. The 1D reference uses the Stage 3D source assumptions, 960 shells, zero edge rotation and τφ = Wi/Pi. The transport controls vary the edge rate to the last digitized value, halve or double the confinement time, or use inward pinch multipliers 0.125 and 0.5. Each scan recalculates the 1D solution and the corresponding kinetic field.

The kinetic cases use zero electric field, pressure-only balance, and pressure balance with 1D or measured rotation. The outboard reconstruction assumes zero vertical flow. The measured-rotation case is a diagnostic since it reuses the rotation data. Neither an independent radial electric field nor a shot-specific EFIT equilibrium is available in this replay.

## Comparison

Scores use the 17 toroidal-radius knots from 0.10 to 0.90. The absolute score is the RMS difference in km/s. For shape, divide each curve by its own arithmetic mean on those knots and take the RMS difference. The pressure-only curve has no meaningful normalized shape because its first-order mean vanishes. The shear is the radial derivative of the surface-averaged speed in units of 10³ s⁻¹. Angular velocity gradients for the rigid profiles are also provided. The toroidal Mach number uses the local deuterium sound speed √[(Ti + Te)/mD] with temperatures in energy units.

| Model | #94980 speed RMS | #94980 shape RMS | #96713 speed RMS | #96713 shape RMS |
|---|---:|---:|---:|---:|
| Manual with measured mean | 38.86 | 0.192 | 30.77 | 0.100 |
| 1D momentum | 58.84 | 0.068 | 48.51 | 0.181 |
| Kinetic, zero field | 166.06 | 0.626 | 272.83 | 0.715 |
| Kinetic, pressure only | 167.61 | — | 274.99 | — |
| Kinetic, 1D field | 148.09 | 0.618 | 253.24 | 0.787 |
| Kinetic, measured-rotation field | 152.91 | 0.638 | 255.91 | 0.688 |

For #94980 the 1D profile follows the measured shape closely but overestimates its amplitude. The steeper core of #96713 is better represented by the manual temperature scaling. The kinetic profile tends to zero on axis and peaks further out. The pressure term cancels the gradient-driven contribution in the linear model. With the 1D flow term added, the kinetic response is only a fraction of the input speed because the averaged orbit kernel is small.

At r/a = 0.6, the projected speeds are 147.4 and 197.9 km/s for #94980 and #96713. The 1D predictions are 215.2 and 274.4 km/s, and the kinetic predictions with the 1D field are 31.9 and 40.6 km/s. The corresponding Mach numbers are 0.294 and 0.360 for the projected data, 0.430 and 0.500 for the 1D model, and 0.064 and 0.074 for the kinetic case. The 1D and measured shear are negative there while the kinetic speed is still rising.

The half and double confinement controls change the 1D speed at r/a = 0.6 by roughly a factor of two. The edge and pinch variations have smaller effects at this radius. Doubling the confinement time raises the maximum field response within r/a ≤ 0.8 to 0.80 and 0.91. Those cases approach the limit of the linear approximation and are sensitivity tests.

## Full-orbit checks

The Cartesian Boris calculation uses the independently tabulated magnetic and electric fields and PCHIP source profiles from the mapped JET benchmark. Each position samples 512 paired velocities from a mixture of local and hot Maxwellians, with three Sobol scrambles. The common velocity sample is reused across 12 surface angles. At each angle, divide the toroidal moment by the relaxed density before taking the R-weighted angular mean. The axis uses one location. Six nominal transits use the reference 6.4 keV deuteron speed and 16 steps per gyroperiod. The sample spread describes seed sensitivity only. The refined checks use 1,024 velocities, 24 angles or 12 transits with the same seed.

| r/a | #94980 reduced | #94980 full orbit | #96713 reduced | #96713 full orbit |
|---:|---:|---:|---:|---:|
| 0.0 | -0.00 | -1.71 ± 0.01 | -0.00 | -2.89 ± 0.04 |
| 0.1 | 3.26 | 1.82 ± 0.09 | 4.21 | 1.94 ± 0.10 |
| 0.4 | 22.84 | 25.41 ± 1.13 | 29.39 | 31.16 ± 0.52 |
| 0.6 | 31.87 | 37.54 ± 2.30 | 40.63 | 47.27 ± 1.77 |
| 0.8 | 29.45 | 32.50 ± 2.18 | 36.46 | 41.52 ± 2.40 |

The averages above use the 1D-derived field and are in km/s. At the magnetic axis the narrow-orbit model enforces zero, while the full trajectories sample surrounding gradients. The discrepancy at r/a = 0.6 persists when the marker count, poloidal resolution or time window is doubled.

| Shot | 512 markers, six transits | 1,024 markers | 24 angles | 12 transits |
|---|---:|---:|---:|---:|
| #94980 | 34.89 | 34.82 | 34.72 | 34.27 |
| #96713 | 45.23 | 44.74 | 45.47 | 44.55 |

The second table uses seed 32 at r/a = 0.6, with one change per run. The zero-field and pressure-only full-orbit controls at this radius give the following means in km/s.

| Shot | Zero field | Pressure only |
|---|---:|---:|
| #94980 | 2.44 ± 0.30 | 0.20 ± 0.16 |
| #96713 | 3.98 ± 0.29 | 0.11 ± 0.10 |

## Stage 5 closeout

**Closed on 27 December 2026 as a model comparison and numerical benchmark.** The two-shot replay, transport scans, surface averages and full-orbit checks are complete. The PONTE comparison is a design prediction with both beams off. The [surface-average view](../USER_GUIDE.md#surface-averaged-rotation-and-parra-comparison) compares it with Parra on the same volume weighting.

The manual curve uses the measured mean and tests the temperature-based shape. The 1D solution tests transport with supplied TRANSP torque and the chosen edge and confinement conditions. The kinetic calculation tests the collisionless response to a prescribed field. The field inferred from measured rotation reuses the target data. The 1D-derived field inherits the transport assumptions. Full orbits check the reduction under matching inputs. Their agreement does not establish experimental accuracy or supply a kinetic torque closure.

The [published analysis](https://doi.org/10.1088/1361-6587/ac1567) and [UKAEA report, Appendix C](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-PR2135.PDF#page=53) describe pressure-constrained EFIT++ mapping of CXRS and thermal profiles. The local files and public search did not yield the shot-specific equilibrium grids or independent radial field measurements. The [repository named in the data availability statement](https://git.ccfe.ac.uk/afield) timed out during the check. This leaves access unresolved. The existing comparison uses representative geometry and reconstructed fields.

**Reopen experimental validation** when the [matched inputs](BENCHMARKS.md#jet-surface-comparison-follow-up) become available. Use a common time window and coordinate mapping. Compare a kinetic run using an independent field with held-out rotation, preserving the original benchmark as a control. Report diagnostic, mapping and sampling uncertainties separately.

Stage 6 covers extended particle and neutral transport. Stage 7 covers self-consistent particle, energy and momentum coupling, including any kinetic intrinsic torque closure. This benchmark leaves those extensions for their respective stages.

## Reproduction

Run the following commands from the project root in the HI-FNS environment. The first reads the archived full-orbit samples and writes the profiles, plots and summaries to output/jet_surface. The second regenerates the checks using a C99 compiler and checkpoints after every ensemble. Use a fresh directory for a new calculation. The last command verifies the mapping, transport controls and archive.

~~~bash
python -m benchmarks.jet_surface
python -m benchmarks.jet_surface output/jet_surface_fresh --orbits
python -m unittest benchmarks.jet_surface_acceptance
~~~

The CSV files include signed velocity, normalized shape, shear, Mach number, radial fields and validity parameters on 101 surfaces. The JSON summaries report model errors, sensitivity, the full-orbit means and the paired resolution changes. The plots restrict the radial range to avoid the sharp edge gradients. Velocity gaps are retained where the kinetic response exceeds the model limit.
