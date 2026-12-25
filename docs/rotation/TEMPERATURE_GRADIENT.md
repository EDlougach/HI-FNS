# How the ion temperature profile changes rotation

[User Guide](../USER_GUIDE.md#vary-ion-temperature-and-fuel-density-separately) · [Kinetic equations](KINETIC.md) · [Density control](DENSITY_GRADIENT.md) · [Orbit code](../../benchmarks/sorokina_temperature.py) · [Saved ensembles](../../benchmarks/results/sorokina-temperature.json)

**The effect depends on radius.** At the outboard point $x=+0.4$ the temperature profile reverses the local deuteron flow in the #94980 example and strengthens the co-current flow in #96713. Farther out, cooling can weaken the density contribution more than the temperature slope adds. The direction of a change in velocity therefore cannot be inferred from the sign of the temperature gradient alone.

![Local predictions and full deuteron orbits with fixed and variable temperature, followed by their paired differences](sorokina-temperature.png)

The comparison uses the same density profile for the two curves in each upper panel. The lower panels subtract the fixed-temperature case from the variable-temperature case. They answer what changes when the actual temperature profile replaces a uniform source at the central temperature. This difference includes a change in the density term.

## What enters the calculation

The [analytic source](DENSITY_GRADIENT.md) retains the uniform temperature and adjustable density shape used to explore Section 5 of [Sorokina and Ilgisonis (2012)](https://doi.org/10.1134/S1063780X12040071). The temperature treatment below is an HI-FNS extension of their collisionless averaging prescription. It starts from a local, isotropic, zero-flow Maxwellian with no imposed toroidal rotation.

- **Desktop.** Select **Plasma → profile-corrected 0-D** and **Rotation → Kinetic (Sorokina)**. Choose **Fuel density + Ti**. HI-FNS takes the operating point's thermal H/D/T fuel density after fast-ion subtraction and its ion temperature. It uses a single mean fuel mass and unit positive charge. The model identifies normalized volume radius with circular $r/a$. The electric field is prescribed independently. The heating solution receives no kinetic rotation feedback.
- **Discharge profiles.** The benchmark reads [21 digitized samples for each discharge](../../benchmarks/examples/jet-rotation-profiles.json) at intervals of 0.05. The source is the fitted deuterium density and ion temperature in [Field et al., Figure 2](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-PR2135.PDF#page=13). The paper uses $\rho_{\rm tor}=\sqrt{\Phi_N}$. The replay identifies it with $r/a$ without an equilibrium transformation. It uses pure deuterons. Measured rotation, beam torque and heating data play no role in the orbit weights.
- **Common test geometry.** Both solvers use $R_0=2.96$ m, $a=1$ m, $q=1$ and $B_0=3.45$ T. The radii follow the [momentum replay](../../benchmarks/jet_momentum_balance.py). The field magnitude follows the design preset. The [published pulses](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-PR2135.PDF#page=18) operated at 3.3 T. A separate paired check below uses that field. Both toroidal field and current point along positive geometric $\phi$. We test zero field and $E_r=E_a r/a$ with $E_a=-10$ kV/m. There is no independent radial field in the input archive. These are controlled comparisons of solvers using experimental profile shapes. They cannot establish the cause of the measured rotation or reproduce a full JET equilibrium.

| Source | Central nD, 10¹⁹ m⁻³ | Central Ti, keV | nD at ρ = 0.4, 10¹⁹ m⁻³ | Ti at ρ = 0.4, keV | Ti at ρ = 0.8, keV |
|---|---:|---:|---:|---:|---:|
| #94980 | 7.65 | 6.40 | 6.50 | 4.26 | 1.77 |
| #96713 | 8.55 | 9.40 | 7.06 | 5.78 | 1.92 |

The signed coordinate is $x=(R-R_0)/a$ at $Z=0$. Let $y=x^2=\rho^2$, $g(y)=n_i(y)/n_A$ and $n_A=n_i(0)$. The profile curves use monotone piecewise cubic Hermite interpolation (PCHIP) separately on $g$ and $T_i$ as functions of $y$. Differentiation in $y$ avoids dividing a numerical radial derivative by zero at the axis. It does not smooth digitization noise. Sparse knots, shoulders and pedestal fits can strongly affect a local derivative. The fine structure of the lines between orbit points reflects that interpolation.

## Why a temperature gradient drives a velocity moment

With $T_i$ in energy units and $v_T=\sqrt{2T_i/m}$, the source is

$$
f_0(y,\mathbf v)=\frac{n_Ag(y)}{\pi^{3/2} v_T(y)^3}
                 \exp\left(-\frac{v^2}{v_T(y)^2}\right).
$$

Consider a particle observed at $y$ and trace it back to $y+\Delta y$. At fixed speed the logarithmic temperature derivative of $f_0$ is $v^2/v_T^2-3/2$. Heating spreads the same particle count over a broader velocity distribution. Below $v=\sqrt{3/2}\,v_T$ the density in velocity space falls. Above this speed it rises. Looking only at the exponential would miss the negative normalization term.

Energy conservation in $\Phi=-E_a a y/2$ changes the backtracked kinetic energy by $\sigma eE_a a\Delta y/2$ for charge $\sigma e$ with $\sigma=\pm1$. To first order, with primes denoting derivatives in $y$,

$$
\frac{\delta f}{f_0}=
\left[\frac{g'}{g}
+\left(\frac{v^2}{v_T^2}-\frac32\right)\frac{T_i'}{T_i}
-\frac{\sigma e E_a a}{2T_i}\right]\Delta y,\qquad
\Delta y=\frac{2qm}{\sigma eB_0a^2}\Delta(Rv_\phi).
$$

The second relation uses conserved canonical toroidal momentum in the co-current frame. Particles with opposite observing velocities generally sample different radii. The orbital displacement supplies one power of speed and the measured velocity supplies another. At leading order the pitch and geometry factor is speed independent. Hence the temperature coefficient in the velocity integral is

$$
\frac{\left\langle v^2(v^2/v_T^2-3/2)\right\rangle}
     {\langle v^2\rangle}
=\frac{15/4}{3/2}-\frac32=1 .
$$

This identity explains why temperature enters with unit weight. At fixed density the unweighted temperature perturbation integrates to zero. In the velocity moment the faster particles carry more weight. The finite-orbit calculation below integrates the Maxwellian directly and makes no use of this identity.

## Computing the separate terms

In the following formula $T$ is the **numerical temperature in keV**. Write $v_{T0}=v_T(0)$, $C=2000qR_0/(B_0a^2)$ and $U_E=-E_a qR_0/(aB_0)$. The factor 2000 converts keV per elementary charge to volts and accounts for $y=\rho^2$. For either component $\alpha=\phi,Z$, use the [passing and trapped response](KINETIC.md#semi-analytical-reduction-used-in-the-desktop) $K_\phi=H-(1+d)$ and $K_Z=-s_B dH/q$ with $d=ax/R_0$. The normalized number flux and local positive-ion velocity are

$$
F_{\alpha,\sigma}=\frac{n_\sigma V_{\alpha,\sigma}}{n_A v_{T0}}
=\frac{K_\alpha}{v_{T0}}\left[gU_E+\sigma C(Tg'+gT')\right],
\qquad
V_{\alpha,+}=K_\alpha\left[U_E+C\left(T\frac{g'}g+T'\right)\right].
$$

The desktop **Profiles and gradients** view shows the three terms in $F_{\phi,+}$. The field term is even under charge reversal. The two pressure terms are odd. In **Source flux**, the half-difference includes both gradients. The negative partner has the same mass as the positive ion and is a diagnostic device. Only D⁺ is integrated in the discharge benchmark.

For $r>0$ one can write the positive-ion drive in terms of the effective field $E_r-(en_i)^{-1}dp_i/dr$, with $p_i=n_iT_i$ in SI units. A pressure profile falling outward can offset an inward field. At $x=+0.4$ the imposed local field is −4.00 kV/m. The pressure terms $(en_i)^{-1}dp_i/dr$ are −9.47 and −17.19 kV/m respectively. They exceed that field in magnitude for both sources. For this geometry $K_\phi<0$ outboard and $K_\phi>0$ inboard, so the same pressure slope drives opposite toroidal directions at the two crossings. On axis the local kernels vanish. Finite-width orbits can produce a small central offset.

### Why the temperature-only run differs from the change at fixed density

Switching from a uniform temperature $T_0$ to the full temperature profile at the same density and field changes the velocity by

$$
\Delta V_{\alpha,+}
=K_\alpha C\left[T'+(T-T_0)\frac{g'}{g}\right].
$$

The first term is the direct temperature effect. The second is the change in the density contribution. For peaked profiles, $T'<0$, $T<T_0$ and $g'<0$, so these effects oppose one another. A hollow density or temperature profile can change their relative sign. When $T$ is flat the extension recovers the density-only expression. For constant pressure the two gradients cancel locally at this order. Finite orbit width and higher moments can still matter.

| Source and position | Direct Ti slope | Change in density term | Net change | Final density term | Field term | Final Vφ |
|---|---:|---:|---:|---:|---:|---:|
| #94980, +0.4 | +5.12 | −0.76 | +4.36 | +1.51 | −2.80 | +3.83 |
| #96713, +0.4 | +8.77 | −2.05 | +6.72 | +3.27 | −2.80 | +9.24 |
| #94980, +0.8 | +3.36 | −3.27 | +0.09 | +1.25 | −5.68 | −1.06 |
| #96713, +0.8 | +3.11 | −6.96 | −3.85 | +1.79 | −5.68 | −0.78 |

All entries are reduced velocities in km/s for the inward field. The final velocity adds the direct Ti slope, final density term and field term. In #96713 at +0.8 the local temperature is only 20% of its central value. The density term drops from +8.75 to +1.79 km/s. Adding the positive direct term cannot make up for that drop. This is why a falling Ti can increase the co-current flow in the core yet weaken it farther out.

## Independent full-orbit calculation

The [Cartesian Boris integrator](../../benchmarks/sorokina_orbit.c) backtracks the full Lorentz equations without bounce averaging. At synchronized positions and velocities it evaluates $g(y)\,[T_{\rm ref}/T(y)]^{3/2}\exp[-(v^2/v_{\rm ref}^2)T_{\rm ref}/T(y)]$. Here $T_{\rm ref}=6.4$ keV and $v_{\rm ref}=\sqrt{2T_{\rm ref}/m_D}$ are common sampling units. Both density and temperature vary **along each orbit**. Each set of trajectories supplies all four source controls for both discharges because the fields and charge-to-mass ratio are identical.

The proposal is an equal mixture of a hot axial Maxwellian and a local one, using the higher temperature of the two discharges for each. Each sampled velocity has its negative partner. The calculation divides by the proposal density and subtracts the local Maxwellian, whose first moment is exactly zero. It restores the known local density in the zeroth moment. Each replicate's velocity divides the first moment by its own relaxed density. The numerator uses the velocity at observation. The orbit history supplies only the time-averaged weight.

The field continues beyond $r=a$. The initial distribution is zero there for all four controls, and trajectories can return. This prescription has no wall loss. The comparison stops at $|x|=0.8$ to reduce sensitivity to edge assumptions. The nominal gyroperiod is $2\pi m_D/(e B_0)$. Production runs use 16 steps per gyroperiod, sample the source every seventh step and linearly interpolate a table of 8,192 intervals in $y$. The averaging window spans six nominal reference transits, or 142.49 μs. A trapped or slow particle need not complete six bounces in this time.

### What the trajectories show

All velocities below are in km/s and positive in the co-current direction. The values after ± are population standard deviations across four independently scrambled Sobol ensembles, each with 4,096 velocities per observation point including opposite pairs. Differences use paired samples within each scramble. This spread measures velocity sampling only. The profile fits, field assumption and finite averaging window have additional uncertainties.

**The four controls at x = +0.4.** Each entry is the full-orbit mean. Zero field isolates the effect of the source.

| Profile set | Edge field, kV/m | Uniform | Density only | Ti only | Density + Ti |
|---|---:|---:|---:|---:|---:|
| #94980 | 0 | 0.000 | +2.242 | +5.076 | +6.569 |
| #94980 | −10 | −2.798 | −0.556 | +2.278 | +3.771 |
| #96713 | 0 | 0.000 | +5.274 | +8.685 | +11.942 |
| #96713 | −10 | −2.782 | +2.497 | +5.889 | +9.147 |

For #94980 the direct temperature drive overcomes the remaining counter-current flow. For #96713 the density gradient alone already overcomes the electric contribution here. The full-orbit change at this point is nearly the same with the field off and on. The local linear model predicts exact equality for a fixed source. Finite-width trajectories need not respect that separation.

**Both profiles at an inward edge field of 10 kV/m.** The last column compares with the same density at uniform Ti(0). The two signs of x refer to different points on the same circular surface.

| Source | x | Local Vφ | Orbit Vφ | Orbit change from adding Ti(ρ) |
|---|---:|---:|---:|---:|
| #94980 | −0.4 | −2.304 | −2.279 ± 0.014 | −2.614 ± 0.015 |
| #94980 | 0 | 0 | +0.192 ± 0.005 | +0.129 ± 0.003 |
| #94980 | +0.4 | +3.832 | +3.771 ± 0.034 | +4.327 ± 0.036 |
| #94980 | +0.6 | +1.818 | +1.793 ± 0.061 | +2.373 ± 0.064 |
| #94980 | +0.8 | −1.064 | −0.996 ± 0.031 | +0.174 ± 0.036 |
| #96713 | −0.4 | −5.554 | −5.518 ± 0.028 | −4.013 ± 0.034 |
| #96713 | 0 | 0 | +0.298 ± 0.023 | +0.228 ± 0.022 |
| #96713 | +0.4 | +9.240 | +9.147 ± 0.075 | +6.650 ± 0.076 |
| #96713 | +0.6 | +5.642 | +5.798 ± 0.115 | +3.041 ± 0.120 |
| #96713 | +0.8 | −0.783 | −0.788 ± 0.029 | −3.904 ± 0.044 |

At +0.8 in #96713 the full orbits change from +3.117 to −0.788 km/s. For #94980 the two effects almost cancel there. Its small positive change is sensitive to interpolation and averaging. On axis both orbit means are measurably different from the zero enforced by the local model. Use absolute errors at the axis and near reversals.

**Across the midplane.** Root-mean-square differences between the reduced prediction and the full-orbit mean use all nine equally weighted positions from −0.8 through +0.8, including the axis. No amplitude or offset was fitted. These errors are in **m/s**.

| Source | Edge field, kV/m | Vφ, both profiles | VZ, both profiles | Change in Vφ from adding Ti |
|---|---:|---:|---:|---:|
| #94980 | 0 | 71.9 | 35.4 | 55.4 |
| #94980 | −10 | 75.6 | 28.4 | 57.8 |
| #96713 | 0 | 147.2 | 65.3 | 107.9 |
| #96713 | −10 | 142.6 | 58.3 | 112.7 |

### Sensitivity and numerical checks

The following maxima use both profiles, both discharges, both electric fields and all nine positions. Each resolution pair uses identical initial samples. No source sample landed outside the circle in any archived run.

| Check | Maximum change in Vφ | Maximum change in VZ |
|---|---:|---:|
| 16 → 32 steps per gyroperiod, two transits | 1.25 m/s | 1.14 m/s |
| Every seventh → every step and twice as many source intervals, two transits | 1.98 m/s | 1.45 m/s |
| Two → six transits | 886 m/s | 229 m/s |
| Six → twelve transits | 60.5 m/s | 166.5 m/s |
| 1,024 → 4,096 velocities, four-scramble means | 627 m/s | 332 m/s |

The time and source-resolution checks use 512 velocities per point. Halving the time step lowers the maximum sampled energy error from $3.62\times10^{-6}$ to $9.01\times10^{-7}$ in units of the reference thermal energy. The canonical momentum defect falls from $1.65\times10^{-4}$ to $4.11\times10^{-5}$ in units of $m_D R_0 v_{\rm ref}$. The window and sampling checks matter more than another reduction in the time step. In particular the vertical moment still shows appreciable sensitivity to the averaging window. The results do not establish convergence to infinite time.

**Magnetic field.** In the paired 512-velocity, six-transit check, reducing $B_0$ from 3.45 to 3.30 T changes the combined inward-field orbit result at +0.4 by +0.168 km/s for #94980 and +0.406 km/s for #96713. The local prediction scales as $1/B_0$, giving changes of +0.174 and +0.420 km/s. Use these paired shifts as a sensitivity estimate. The main table uses 3.45 T throughout.

**Profile differentiation.** A central difference in ρ using the two neighboring digitized knots instead of the spline slope at +0.4 changes the local totals to +3.827 and +9.224 km/s. At +0.8 they become −1.015 and −0.696 km/s. This alternative checks sensitivity to estimating derivatives from the tabulated values. It does not include uncertainty in the profile measurements or radial coordinate.

## Limits and use in HI-FNS

- Local velocity uses the source density to first order. The full trajectory calculation retains the relaxed density. The orbit comparison includes finite averaging, finite radial excursions and the response to the applied field. A residual between the two calculations cannot automatically be assigned to any single effect.
- In **Results → Profiles**, inspect the absolute values of $U_E$, $CTg'/g$, $CT'$ and their combined pressure drive $C(Tg'/g+T')$, each divided by the local $v_T$. All must be small compared with one. HI-FNS masks velocity and Mach when any reaches one or when source density or temperature is zero. Large opposite gradients can cancel in the sum and still invalidate the expansion. Profile flux is masked at zero n or Ti. The analytic Section 5 profile retains its known zero-flux edge limit.
- The field and orbit reference scales on the Rotation tab use the axis temperature for profile sources. The thermal orbit scales $q\rho_L/a$ here are 0.00474 and 0.00574. A small global scale does not ensure that individual orbits are narrow relative to a local gradient length. An edge feature, a hollow core or a change in the radial mapping merits a separate resolution check.
- This local relaxation calculation does not evolve ion heat, predict a self-consistent radial electric field or solve for global angular momentum. It includes no collisions, turbulent momentum transport, beam torque, recycling or wall. Avoid adding the local flow to a 1D torque balance or comparing it directly to a fitted flux-surface rotation frequency.

## Reproduction

Run from the checkout with the HI-FNS environment. The first command replays the archive without a compiler. The second uses a C99 compiler and writes a new archive, checkpointing after each ensemble. Repeating it resumes an interrupted run with matching inputs. Use a fresh archive when changing the integration algorithm.

~~~bash
python -m benchmarks.sorokina_temperature --summary comparison.json --plot temperature.png
python -m benchmarks.sorokina_temperature --run --archive new-orbits.json
python -m unittest benchmarks.kinetic_rotation_acceptance
~~~

The summary reports velocities in m/s for all controls, the paired increment, both components and both fields. The archive retains the normalized fluxes, density moments, invariant checks, sampling settings and input profiles. The Tk acceptance check requires a display or Xvfb.
