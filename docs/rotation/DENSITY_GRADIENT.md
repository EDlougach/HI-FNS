# How a density gradient changes collisionless rotation

[User Guide](../USER_GUIDE.md#kinetic-rotation) · [Uniform-source derivation](KINETIC.md) · [Five experimental references](../../reports/Density%20gradients%20and%20plasma%20rotation.md) · [Full-orbit archive](../../benchmarks/results/sorokina-density.json) · [Code](../../benchmarks/sorokina_density.py)

**At zero field, a radially peaked source can produce local toroidal ion flow.** In the equal-mass charge-pair experiment of [Sorokina and Ilgisonis (2012), Section 5 and Fig. 8](https://doi.org/10.1134/S1063780X12040071), the other species moves in the opposite direction. The two species carry current while the pair has zero net particle flux. The imposed electric field drives an additional flow shared by the two species. This distinction matters when interpreting a rotation measurement on one ion species.

![Toroidal fluxes for the two charge signs, their difference and their half-sum, with and without an inward field.](sorokina-density.png)

The lines are HI-FNS calculations. The markers come from independent integration of the Lorentz equations. Both methods use the same idealized magnetic field, electric potential and initial source. All points were computed from trajectories, independently of the reduced formula.

## Which density enters the calculation?

Here ρ = r/a is the distance from the magnetic axis in units of the minor radius. The signed horizontal coordinate is $x=(R-R_0)/a$ at $Z=0$, so $\rho=|x|$. At birth the distribution is isotropic in velocity with no mean flow. The temperature is constant. With $y=\rho^2$,

$$
 f_0(r,\mathbf v) = \frac{n_A g(y)}{\pi^{3/2}v_T^3}\exp(-v^2/v_T^2),
 \qquad g(y)=1-s+s(1-y)^2,\qquad v_T=\sqrt{2T_i/m}.
$$

The **Peaked source share** s is 0 for the earlier uniform control and 1 for the paper’s $n_2$ source. Intermediate values are a HI-FNS interpolation at fixed on-axis density $n_A$. The initial temperature and shape of the velocity distribution are identical at all radii. Changing this share does not change the thermal plasma profile, the power balance or the magnetic equilibrium. A density scan at fixed total particle content would need a different normalization.

Each full orbit carries the initial weight of the points it visits when traced backward. An orbit sampling smaller radii can receive a much larger weight than one sampling larger radii. At a given observation point the two signs of toroidal velocity usually correspond to different radial excursions. Weighting those orbits unequally changes the first velocity moment even though the initial local mean velocity was zero. The effect depends on a radial gradient. A uniform rescaling of all densities leaves the velocity unchanged.

## Why the charge sign matters

Use the magnetic field, angle conventions and transit integral H of the [uniform-source model](KINETIC.md). Let $\sigma=\pm1$ denote charge in units of $e>0$. Both test species have the proton mass in this benchmark. Write $v_\phi$ in the co-current frame and use $B_0>0$ for the field magnitude. Conservation of canonical toroidal momentum gives the difference between a point on a trajectory and the observation point,

$$
\Delta y = \frac{2qm}{\sigma e B_0 a^2}\Delta(Rv_\phi).
$$

In the prescribed potential $\Phi=-E_a a y/2$, energy conservation gives a Maxwellian weight factor $\exp(\sigma e\Delta\Phi/T_i)$. The backward trajectory samples $g(y+\Delta y)$ as well. To first order the complete weight relative to a unit-density local Maxwellian is

$$
g(y)+\left[g'(y)-g(y)\frac{\sigma e E_a a}{2T_i}\right]\Delta y .
$$

The density derivative $g'(y)=-2s(1-y)$ multiplies a displacement that reverses with charge. The potential contribution includes another factor of charge, so that sign cancels. The resulting normalized particle flux $F_{\alpha,\sigma}=n_\sigma V_{\alpha,\sigma}/(n_Av_T)$ is

$$
F_{\alpha,\sigma}=\frac{K_\alpha}{v_T}\left[gU_E+\sigma U_g\right],\qquad
U_E=-\frac{q R_0 E_a}{aB_0},\qquad
U_g=\frac{2T_i qR_0}{eB_0 a^2}g'(y).
$$

The dimensionless geometry factors are $K_\phi=H-(1+d)$ and $K_Z=-s_B dH/q$, where $d=ax/R_0$ and $s_B$ is the sign of the toroidal field. $T_i/e$ is in volts. The gradient and field contributions use the same geometry factor in this narrow-orbit expansion. This is the HI-FNS reduction. The paper evaluates the distribution by following particle trajectories.

For positive ions where $g>0$, the gradient replaces $E_r$ in the local drive by $E_r-(T_i/e)\,d\ln n_0/dr$. This is a convenient expression for the first-order weight. It does not change the imposed electric field or the plotted local electric drift. A locally Boltzmann slope $d\ln n_0/dr=eE_r/T_i$ cancels the positive-ion drive. A true isothermal Maxwell–Boltzmann distribution with this relation everywhere is stationary. For the peaked source the slope becomes very steep toward the edge.

### Reading the four panels

| Quantity | Meaning | First-order prediction |
|---|---|---|
| $F_+$ | Positive-ion number flux | $K_\phi(gU_E+U_g)/v_T$ |
| $F_-$ | Equal-mass negative partner | $K_\phi(gU_E-U_g)/v_T$ |
| $F_+-F_-$ | $j_\phi/(e n_A v_T)$ | $2 K_\phi U_g/v_T$ |
| $(F_++F_-)/2$ | Common particle flux per species | $K_\phi gU_E/v_T$ |

For a peaked profile $U_g<0$. In the reference case the inboard $K_\phi$ is positive and the outboard $K_\phi$ is negative. At zero field the positive species therefore flows counter-current inboard and co-current outboard. The negative species flows the other way. An inward field makes $U_E>0$ and reduces the magnitude of the positive-ion flux for the Section 5 parameters. It reinforces the negative species. A sufficiently large opposing drive could cancel and then reverse a component, subject to the weak-perturbation limit.

The **sum** $F_++F_-$ is the total normalized number flux. For equal masses the bulk velocity divided by $v_T$ is this sum divided by $(n_++n_-)/n_A$. In the reduced model the pair density is $2g$ in units of $n_A$. Thus the gradient cancels out of the common velocity at this order, although it changes both species velocities and the density weighting of the common flux. In a real plasma the masses, charge states, collisions and sources differ. This construction supplies neither a self-consistent bootstrap current nor a torque for the momentum solver.

**Figure 8 normalization.** Page 287 describes the sum. At $x\approx0.5$, approximate readings of panels a and b are +0.018 and −0.032 for the field-on case. Panel c is close to their difference of 0.050, and panel d reads about −0.007, close to their half-sum. This is an inference from the plotted scales. HI-FNS supplies both conventions. The right-hand desktop panel pairs the half-sum with the half-difference, whose sum reconstructs $F_+$.

For radially varying ion temperature the half-difference includes **both** density and temperature gradients. The [temperature-gradient study](TEMPERATURE_GRADIENT.md) explains why adding the two separate control runs would give the wrong total.

## Numerical comparison

The reference uses protons and fictitious negative particles of the same mass at 3.36 keV. The major and minor radii are 1.5 and 0.3 m, $B_0=2$ T, $q=1$, and $v_T=802.31$ km/s. The two field settings are zero and $E_a=-17.98755$ kV/m. At $x=+0.6$ the source density is 0.4096 of its central value. Its logarithmic gradient is −12.5 m⁻¹. The equivalent gradient field is −42.0 kV/m and the prescribed local field is −10.79 kV/m. The reduced positive-ion flux should decrease by about 25.7% when the field is applied.

**Separating the two effects.** Compare each pair of rows at fixed field, then change the field at fixed source. The following full-orbit positive-ion velocities are ratios of the mean toroidal flux and mean relaxed density from the same samples. Positive is co-current.

| Initial density | Edge field | Inboard at x = −0.6, km/s | Outboard at x = +0.6, km/s |
|---|---|---:|---:|
| Uniform | Zero | 0.0 | 0.0 |
| Peaked | Zero | −31.0 | +49.5 |
| Uniform | Inward | +7.9 | −12.9 |
| Peaked | Inward | −23.0 | +36.9 |

The full-orbit result at fixed inward field changes sign on **both** sides when the source changes from uniform to peaked. The density weighting is strong enough to overcome the electric contribution for positive ions. Meanwhile the equal-mass pair at x = +0.6 moves at about −12.8 km/s with the peaked source and inward field. The sign of the positive-ion velocity alone would give the wrong direction for the pair.

**Outboard at x = +0.6.** All entries use the per-species normalization above. The uncertainty shown is one standard deviation across four independently scrambled velocity ensembles.

| Observable | Narrow-orbit | Full orbit, mean ± SD |
|---|---:|---:|
| Positive, field off | +0.025785 | +0.025228 ± 0.000358 |
| Positive, field on | +0.019159 | +0.018778 ± 0.000182 |
| Negative, field on | -0.032410 | -0.031854 ± 0.000479 |
| Current, field off | +0.051569 | +0.050455 ± 0.000715 |
| Current, field on | +0.051569 | +0.050632 ± 0.000570 |
| Flux sum, field on | -0.013252 | -0.013076 ± 0.000448 |
| Half-sum, field on | -0.006626 | -0.006538 ± 0.000224 |

In the full-orbit calculation the positive-ion number flux falls by **25.6%**. Dividing the mean flux by the mean relaxed density gives a local positive-ion velocity of 49.5 km/s without the field and 36.9 km/s with it. The density in this conversion comes from the zeroth velocity moment. It can differ from the source density.

The normalized current change at this point is +0.000176 ± 0.000331 across paired runs. The first-order model gives exactly zero. The particle calculation tests this prediction with finite excursions and averaging time. Observed differences in the simulation cannot establish field independence outside this case.

**Inboard at x = −0.6.** The positive-ion flux changes from -0.015795 to -0.011696. The field-on negative partner carries +0.019866. Both signs reverse relative to the outboard side, and the response is unequal in magnitude on the two sides.

**Across the midplane.** The following root-mean-square errors use all nine interior positions from −0.8 to +0.8 with equal weights, without fitting any amplitude. The last column is the larger absolute toroidal error at the two endpoints.

| Case | Toroidal RMSE | Vertical RMSE | Edge toroidal error |
|---|---:|---:|---:|
| Positive, zero field | 0.000368 | 0.000229 | 0.001950 |
| Positive, inward field | 0.000341 | 0.000203 | 0.001655 |
| Negative, inward field | 0.000467 | 0.000286 | 0.002239 |
| Half-sum, inward field | 0.000235 | 0.000090 | 0.000292 |
| Difference, inward field | 0.000669 | 0.000461 | 0.003894 |

At x = 0 the narrow-orbit model imposes zero velocity. The field-on mean positive-ion flux there is +0.000586. Near a zero crossing, use absolute errors. A large relative error can reflect a small denominator.

### Finite orbits and numerical checks

The independent benchmark uses a Cartesian time-centred Boris integrator, with synchronized positions and velocities in the source weights. At every sampled time the weight is $g(y_{-t})\exp[(v^2-v_{-t}^2)/v_T^2]$. The flux moment uses the velocity at the observation point. The density is the zeroth moment of the same weights. For the peaked source the weight is zero outside the circular plasma. Trajectories may return. There is no absorbing wall or collisional reinjection. The uniform control continues beyond the nominal edge as in the earlier benchmark.

All four field and charge combinations are integrated. The negative species uses reflected initial $(v_R,-v_\phi,-v_Z)$ samples to exploit the zero-field symmetry. The exact cancellation at zero field is therefore a symmetry check with paired samples. The field-on results are not constrained to cancel. A separate cylindrical NumPy implementation checks the Cartesian calculation with the same samples for both profiles and signs.

- **Time step.** With 512 velocities per point over two nominal transits, going from 16 to 32 steps per gyroperiod changed any of the four normalized peaked toroidal fluxes by at most 1.23 × 10⁻⁶. The maximum sampled energy error in units of $T_i$ fell from 2.20 × 10⁻⁵ to 5.49 × 10⁻⁶. The canonical momentum error in units of $mR_0v_T$ fell from 1.96 × 10⁻⁴ to 4.90 × 10⁻⁵.
- **Averaging time.** At fixed 512 velocities, doubling the window from two to four nominal transits changed the toroidal flux by up to 0.00134. The window matters much more than the time step here. Final values use six nominal transits, about 70.5 μs. Individual trapped and passing particles have different periods. These are finite-time comparisons.
- **Sampling.** Each point uses four scrambled Sobol ensembles, each with 1,024 velocities including antithetic pairs. Error bars are the population standard deviation across the four estimates. Differences and sums are calculated within each ensemble first. The spread excludes common modelling and finite-time errors.
- **Edge.** At $|x|=1$, both $g$ and $g'$ vanish in the peaked model. The linear flux is zero, while simulated finite-width orbits can sample a nonzero density inside. Near this boundary use fluxes. A division by small initial density can amplify a small flux error into an apparent high speed.

## Desktop and export conventions

The **Source flux** view uses the toroidal components. **Midplane flows** and **Mach number** refer to positive ions. Check the field and orbit scales described in the uniform model and the local gradient parameter $|U_g|/(g v_T)$. This parameter should be small compared with one. HI-FNS withholds velocity and Mach where it reaches one or where $g=0$. This is a display safeguard, not a guarantee of validity below one. No density floor is added. The flux remains available independently.

Scientific profiles use the signed grid `rotation_midplane_x`. The keys `rotation.profile.flux_phi_plus` and `rotation.profile.flux_phi_minus` give the two signed fluxes. Suffixes `field`, `gradient`, `sum` and `difference` denote half-sum, half-difference, sum and difference. Replace `phi` with `z` for the vertical components. The initial profile is `rotation.profile.source_density_ratio`. The local validity measure is `rotation.profile.gradient_parameter`.

## Reproduction

Run from the repository root using the HI-FNS Python environment. The archive can be read without a compiler. A fresh orbit calculation uses a POSIX C99 compiler named `cc` and writes a checkpoint after each four-case ensemble. Repeat the same command to resume a partial archive.

```bash
python -m benchmarks.sorokina_density --plot comparison.png --summary comparison.json
python -m benchmarks.sorokina_density --run --archive new-orbits.json --plot new-comparison.png
python -m unittest benchmarks.kinetic_rotation_acceptance
```

The [experimental review](../../reports/Density%20gradients%20and%20plasma%20rotation.md) examines the five supplied sources. Two-sided spectroscopy can detect poloidal asymmetries. Distinguishing a radial density-gradient drive from an electric-field change requires both quantities to be constrained independently.
