# JET kinetic rotation with a mapped source and a radial electric field

[User Guide](../USER_GUIDE.md#nonuniform-electric-fields-and-equilibrium-mapping) · [Shaped field derivation](SHAPING.md) · [Benchmark](../../benchmarks/jet_kinetic_mapping.py) · [Full-orbit samples](../../benchmarks/results/jet-mapped)

**What can be tested?** These calculations compare the HI-FNS narrow-orbit approximation with Cartesian particle trajectories under matching fields. [Field et al. (2021), Fig. 2 and Table 1](https://doi.org/10.1088/1361-6587/ac1567) supply the basis for the [digitized profiles](../../benchmarks/examples/jet-rotation-profiles.json) and the 3.5 MA, 3.3 T operating conditions. The shot-specific EFIT++ reconstructions and an independent radial electric field were unavailable. The profiles below estimate Eᵣ from fitted angular velocity. Comparing the predicted flow to that same velocity would be circular.

![Estimated electric field, prescribed shear, toroidal flux mapping and signed full-orbit comparison for both discharges](jet-mapped.png)

## Magnetic coordinates

The two discharges share an up-down symmetric analytic geometry. Assumed inputs are R₀ = 2.96 m, a = 1 m, κ = 1.6, δ = 0.25 and q₀ = 1. These are representative choices. The safety factor is not a fitted JET q profile. The [edge Ampère loop](SHAPING.md#what-is-held-fixed) sets the edge pitch parameter pₐ = 3.2872. With y = (r/a)², the new option uses

$$
p(y)=q_0+(p_a-q_0)y,\qquad q(y)=p(y)/\sqrt{1-y(a/R_0)^2}.
$$

This gives edge q ≈ 3.49. The local inverse flux slope is p/(κH), so changing shear changes the midplane field and orbit width even for unchanged source data. The field-line q at the edge differs from q at 95% poloidal flux. No measured q₉₅ constraint was imposed.

Using D = R/R₀ on the shaped surfaces, the two different mappings are

$$
\rho_{\rm tor}^2(y)=
\frac{\int_0^y\langle 1/D\rangle\,dy'}{\int_0^1\langle 1/D\rangle\,dy'},\qquad
\rho_V^2(y)=\frac{y(1-\delta a y/(4R_0))}{1-\delta a/(4R_0)}.
$$

The poloidal area Jacobian is κr. Weighting it by Bφ gives toroidal flux and by R gives volume. The JET benchmark uses toroidal flux. The desktop uses volume for solved thermal profiles and minor radius for analytic sources. At r/a = 0.4 the JET source is sampled at ρtor = 0.3912. Derivatives of density and Ti include the derivative of the mapping with respect to y. This distinction matters wherever pressure varies rapidly. The analytic surfaces do not include a Shafranov shift, an X-point or shot-specific current redistribution.

## Outward field convention

At the outboard midplane for positive current and toroidal field, BZ is negative. Deuteron radial force balance gives

$$
E_R=\frac{1}{e n_D}\frac{dp_D}{dr}-V_\phi B_Z+V_Z B_\phi,\qquad
V_\phi=R\Omega,\quad V_Z=0 .
$$

The code differentiates monotone cubic fits of nD and Ti in normalized toroidal flux. The pressure term in V/m is 1000 times the sum of dTi/dr and Ti d ln nD/dr for Ti in keV. The other term is ΩκB₀rH/p. The estimate assumes the fitted rotation applies to bulk deuterium, omits poloidal flow and uses a static potential constant on a surface. The reconstruction uses the outboard crossing only. Applying it at the inboard crossing assumes a flux-function potential.

For #94980 the sampled field reaches +88.3 kV/m at r/a = 0.40. For #96713 it reaches +143.7 kV/m at 0.38. Both reverse near the edge, where the pressure slope dominates. The edge estimates of −22.3 and −27.9 kV/m are especially sensitive to the last digitized knots and omitted poloidal flow. The orbit comparison stops at |x| = 0.8 and does not test the narrow edge reversal.

**A consequence of using force balance.** At each field knot the reconstructed pressure term cancels the explicit pressure-gradient drive in the linear velocity formula, up to interpolation error. The remaining local flow is approximately −R₀Ω times the velocity kernel. Thus the large response relative to the old inward linear field is expected. This experiment does not independently isolate a causal density or temperature effect. The full-orbit calculation samples the surrounding Maxwellians and potential over finite radial widths, so the cancellation need not hold there.

## Numerical comparison

Velocities are in km/s. Each pair gives HI-FNS / full-orbit mean. RMS differences weight the nine signed positions from −0.8 to +0.8 equally.

| JET | Vφ at −0.4 | Vφ at +0.4 | RMS Vφ | RMS VZ |
|---|---:|---:|---:|---:|
| 94980 | −34.07 / −33.07 | 62.20 / 63.16 | 1.56 | 0.50 |
| 96713 | −55.84 / −51.73 | 101.93 / 102.36 | 3.23 | 0.55 |

At x = +0.4 the full-orbit seed standard deviations are 0.99 and 0.68 km/s respectively. Changing just the source coordinate back to r/a with the reconstructed field held fixed raises the reduced predictions to 62.46 and 102.28 km/s. Keeping the mapping but restoring the old −10 kV/m linear edge-field control gives 3.23 and 8.08 km/s. The changed electric drive accounts for most of this contrast. These controls do not recompute force balance after changing the source.

**Where agreement is weaker.** For #96713 the orbit mean is −4.60 km/s on axis and +103.17 km/s at x = +0.6. The local calculation gives zero and +98.58 km/s. The largest sampled electric response parameters are 0.26 and 0.40 for #94980 and #96713. These values warrant caution with the linear approximation. The comparison alone cannot apportion the residual between finite orbit width, nonlinear response, finite sampling and incomplete phase mixing.

**Resolution checks.** Halving the time step changes Vφ at x = ±0.4 by at most 0.0032 km/s. Doubling the time window changes the outboard value by −0.30 and −0.81 km/s respectively. The largest energy residual across production runs is 0.0030 in units of 6.4 keV and the largest canonical momentum residual is 0.00043 in units of mR₀vref. These checks describe numerical sensitivity within the assumed model. They do not bound the uncertainty of the reconstructed field.

## Reproduction and limits

The desktop and Python solver use a shape-preserving interpolant of Eᵣ/(r/a) in y with the first ratio extended to the axis. Axis Eᵣ is zero. For these two cases the input spacing is 0.01 in r/a. The particle solver independently integrates the toroidal flux on a 4,097-point radial grid. It tabulates both the electric coefficient and the magnetic flux slope and uses exact primitives of the piecewise linear tables for energy and canonical momentum checks. Outside the boundary the source vanishes and the coefficients hold their last value. The calculation excludes wall absorption, collisional relaxation and torque feedback.

For each shot the four independent Sobol scrambles use 1,024 paired markers at each of nine positions, with 16 steps per reference gyroperiod over six nominal transits. The window is set from a common reference speed and q₀. Slow trapped and high-q passing orbits may sample fewer circuits. The error bars show the standard deviation across seeds. They exclude field uncertainty, source digitization and time-window effects. A separate 512-marker seed at x = ±0.4 tests step and window changes. A sample near zero is particularly sensitive to finite-width effects because the reduced model enforces zero velocity on axis.

Run the following commands from the project root. The first uses the archived moments. The second regenerates them using a C99 compiler.

~~~bash
python -m benchmarks.jet_kinetic_mapping --plot docs/rotation/jet-mapped.png --json /tmp/jet-mapped.json
python -m benchmarks.jet_kinetic_mapping --generate --refine
~~~

The comparison JSON includes the interior and edge samples, source coordinates, local q, velocities in km/s, seed scatter and paired sensitivity tests. The desktop accepts the interior array as comma-separated values under **Interior Eᵣ**. Use **Mapped · q₀ + Ip** and enter the edge separately. The JET design preset solves its own thermal profiles. Use the benchmark script for exact reproduction of these digitized discharge inputs.
