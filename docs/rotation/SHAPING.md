# Shaped kinetic rotation in two JET discharges

[User Guide](../USER_GUIDE.md#kinetic-rotation) · [Circular derivation](KINETIC.md) · [Source profiles](TEMPERATURE_GRADIENT.md) · [Comparison script](../../benchmarks/sorokina_shaping.py) · [Orbit archive](../../benchmarks/results/sorokina-shaping.json)

**Which quantity stays fixed matters.** For both JET sources, increasing elongation reduces the outboard co-current velocity at x = +0.4 when q is held fixed. It increases the velocity when the total plasma current is held fixed. The shaped geometry is an HI-FNS extension of the [Sorokina and Ilgisonis (2012)](https://doi.org/10.1134/S1063780X12040071) circular calculation.

## Reading the profiles

The horizontal axis runs from inboard to outboard through the magnetic axis. A positive velocity follows the current. Each line joins nine local calculations. Symbols give the mean of four independently scrambled full-orbit ensembles. Error bars show the between-seed sample standard deviation, which excludes systematic errors such as the finite averaging time. All panels use the same inward edge field of 10 kV/m.

![Elongation at zero triangularity for JET 94980 and 96713, with fixed q on the left and fixed current on the right](kinetic-elongation.png)

**Elongation.** At x = +0.4 the change from κ = 1 to 2 reverses direction between columns. The table gives HI-FNS / full-orbit velocities in km/s. The inboard crossing at x = −0.4 shows that this trend in magnitude also occurs where the velocity is negative.

| JET | Constraint | x = −0.4, κ = 1 | x = −0.4, κ = 2 | x = +0.4, κ = 1 | x = +0.4, κ = 2 |
|---|---|---:|---:|---:|---:|
| 94980 | q₀ = 1 | −2.30 / −2.35 | −0.95 / −0.99 | 3.83 / 3.91 | 2.07 / 2.13 |
| 96713 | q₀ = 1 | −5.55 / −5.45 | −2.29 / −2.26 | 9.24 / 9.09 | 4.99 / 4.93 |
| 94980 | 3.5 MA | −4.35 / −4.38 | −5.63 / −5.81 | 6.57 / 6.77 | 8.29 / 8.69 |
| 96713 | 3.5 MA | −10.48 / −10.25 | −13.56 / −13.44 | 15.85 / 15.46 | 20.00 / 19.88 |

**Why do the signs differ from the circular uniform example?** With uniform n and Ti the inward field drives positive inboard and negative outboard rotation for the circular control. For these profiles the pressure term opposes and exceeds the field term at |x| = 0.4. Both branches reverse. Near the edge the balance changes again, and a small calculated velocity can change sign with finite orbit width. A single flux-surface velocity would hide this structure.

![Triangularity at elongation 1.7 for JET 94980 and 96713, with fixed q on the left and fixed current on the right](kinetic-triangularity.png)

**Triangularity.** The table gives the change in outboard velocity at x = +0.4 when δ increases from −0.4 to +0.4 at κ = 1.7. Units are km/s. Positive triangularity moves the top and bottom of the surface towards smaller R. The midplane crossings stay fixed.

| JET | Fixed q, HI-FNS | Fixed q, full orbit | Fixed current, HI-FNS | Fixed current, full orbit |
|---|---:|---:|---:|---:|
| 94980 | +0.13 | +0.14 | +1.95 | +1.91 |
| 96713 | +0.32 | +0.31 | +4.70 | +4.35 |

At fixed current the inboard change at x = −0.4 is much smaller. For #94980 HI-FNS gives about +0.02 km/s and the orbit mean about −0.04 km/s. For #96713 they give about +0.04 and +0.001 km/s. The data do not establish a robust sign there. Compare paired changes using common seeds, since closely spaced points in these plots share marker samples.

## What is held fixed

The benchmark uses D⁺, R₀ = 2.96 m, a = 1 m, |B₀| = 3.45 T, positive current and toroidal field, and Eₐ = −10,000 V/m. The [digitized JET inputs](../../benchmarks/examples/jet-rotation-profiles.json) provide the density and Ti shapes. The calculation identifies their normalized radial label with ρ = r/a, interpolating in ρ². This identification approximates the mapping from volume radius, especially at finite δ. The geometry and radial electric field are prescribed. These curves test the reduction against particle dynamics. They cannot validate measured JET flow or infer its cause.

Write ε = r/R₀, c = cos θ, t = δρ and D = R/R₀. The nested surfaces and electrostatic potential are

$$
R=R_0+r[c-t(1-c^2)],\quad Z=\kappa r\sin\theta,\quad
\Phi=-E_a r^2/(2a).
$$

Thus κ is constant and the triangularity grows linearly to its edge value. On the midplane the outward field is Eₐρ. Elsewhere the field is normal to the surfaces with magnitude |Eₐ|ρ|∇r|. The surface label is recovered from $r^2=U^2+(Z/\kappa)^2$ with $U=R-R_0+\delta(Z/\kappa)^2/a$. Define $W=(Z/\kappa^2)(1+2\delta U/a)$. For positive signs the field is

$$
H=\sqrt{1-\epsilon^2}\langle1/D\rangle_\theta,\qquad
(B_R,B_\phi,B_Z)=\frac{B_0}{R}
\left(\frac{\kappa H W}{q_0},R_0,-\frac{\kappa H U}{q_0}\right).
$$

Brackets denote a uniform angular average. The field is tangent to the surfaces. The poloidal flux slope has magnitude κB₀rH/q₀ per radian. Integrating the toroidal advance over one poloidal circuit gives $q(\rho)=q_0/\sqrt{1-\epsilon^2}$. In the circular control H = 1 and κ = 1. The constant pitch input in the original field is the axis q₀. The field-line safety factor has a geometric radial variation even there.

Define $L=\kappa^2 c^2+(1-c^2)(1+2tc)^2$. The edge Ampère loop gives

$$
I_*=\frac{2\pi B_0 a^2 H(1)}{\mu_0}
\left\langle\frac{L(1,\theta)}{R(1,\theta)}\right\rangle_\theta,\qquad
|I_p|=I_*/q_0.
$$

* **Fixed q** uses the entered q₀. At δ = 0, κ = 1 to 2 raises the implied current from 6.19 to 15.76 MA for q₀ = 1. These large currents illustrate the constraint and are not operating recommendations.
* **Fixed current** sets q₀ = I*/|Ip|. At 3.5 MA the same scan raises q₀ from 1.769 to 4.503. At κ = 1.7, changing δ from −0.4 to +0.4 raises q₀ from 3.333 to 4.001. This additional change amplifies the outboard triangularity response.

The relevant inverse flux slope is $Q=q_0/(\kappa H)$. At a fixed midplane point $|B_p|=B_0 |x|a/(R Q)$. Increasing κ at δ = 0 reduces Q at fixed q and increases it at fixed current. Neither mode enforces local pressure balance or a measured current-density profile. The desktop equilibrium provider supplies thermal inputs but does not replace this kinetic field.

## How the local velocity is calculated

Set $m=\sqrt{1+(\epsilon H/q_0)^2L}$, so $b=|B|/B_0=m/D$. The field-line length element is proportional to m dθ on each surface. HI-FNS checks both midplane crossings and interior extrema of b for the mirror maximum. With u the absolute parallel pitch at that maximum, the pitch elsewhere is $\xi=\sqrt{1-(1-u^2)b/b_{\max}}$. The transit average weights the orbit by $m/\xi$. The trapped population has zero bounce-averaged parallel momentum.

At the observation point let d = ax/R₀, $m_o=\sqrt{1+(d/Q)^2}$ and $j=b_o/b_{\max}$. The local trapped pitch fraction is $\sqrt{1-j}$. The passing moment and the two dimensionless velocity kernels for positive toroidal field are

$$
P=\frac{3j}{m_o}\int_0^1
\frac{u(1-\epsilon t/2)}{\langle m/\xi\rangle_\theta}\,du,\quad
K_\phi=P-(1+d),\qquad K_Z=-dP/Q .
$$

The numerator includes the mean major radius. Shaping changes the transit time, the pitch boundary and the velocity projection as well as Q. With y = ρ², g = n/n(0) and T in keV, the positive-ion velocity in m/s is

$$
V_i=K_i\frac{Q R_0}{B_0a}
\left[-E_a+\frac{2000}{a}\left(T\frac{d\ln g}{dy}+\frac{dT}{dy}\right)\right].
$$

Reversing the toroidal field reverses the vertical velocity. The toroidal component remains co-current positive. The model sets both velocities to zero on axis by symmetry of the local limit. A finite particle orbit can sample gradients across the axis. The [source validity checks](../USER_GUIDE.md#reading-the-midplane-diagnostics) apply to every geometry.

## Flux-surface average

For the shaped surfaces above the volume Jacobian is proportional to $D=R/R_0$. The local passing term is $C/D$, where $C$ is the outboard passing term multiplied by $1+\epsilon$. This follows because the mirror factor contains $m/D$ and the toroidal projection contributes $1/m$. The full-surface mean of the toroidal kernel is

$$
\langle K_\phi\rangle_V =
\frac{C-\langle D^2\rangle_\theta}{\langle D\rangle_\theta},
\quad \langle D\rangle_\theta=1-\epsilon t/2,\quad
\langle D^2\rangle_\theta=1-\epsilon t+\epsilon^2(1/2+3t^2/8).
$$

The brackets on the right are uniform in the surface parameter θ. The volume weighting gives the outboard side more weight than the inboard side. The two midplane velocities alone cannot determine this average by arithmetic averaging.

The Parra branch prescribes a geometric-angle mean $V_P=-18000(T_i-T_{i,\mathrm{edge}})/|I_p[\mathrm{MA}]|$ in m/s with Ti in keV. Its equivalent angular speed is $V_P/\langle R\rangle_{\mathrm{geom}}$. On the same kinetic surfaces the plotted mean is this angular speed times $R_0\langle D^2\rangle_\theta/\langle D\rangle_\theta$.

For zero flow, the outboard pressure field is $E_p=2000\rho(T_i\,d\ln g/dy+dT_i/dy)/a$. With Parra flow the field becomes $E_p+\Omega_P B_0 r/Q$. Both assume zero vertical flow. The pressure part cancels the explicit gradient drive by construction at first order. This cancellation does not prove that finite-width orbits have zero flow. The comparison is diagnostic, with no intrinsic torque feedback. Each kinetic curve applies the same response limits independently. The exported grid is `rotation_kinetic_volume_radius`.

## Agreement and uncertainty

Each RMS difference below weights all nine distinct shapes and all nine midplane positions equally (81 points per cell). The velocities use both gradients. The final column is the largest absolute toroidal discrepancy among those points. All values are km/s.

| JET | Constraint | RMS Vφ | RMS VZ | Max abs. Vφ error |
|---|---|---:|---:|---:|
| 94980 | Fixed q | 0.179 | 0.094 | 0.603 |
| 96713 | Fixed q | 0.220 | 0.126 | 0.697 |
| 94980 | Fixed current | 1.093 | 0.126 | 3.074 |
| 96713 | Fixed current | 1.148 | 0.312 | 2.643 |

The larger fixed-current q₀ increases transit times and, at a given κ, the radial orbit scale. The local reduction assumes phase mixing and small orbit widths while the particle calculation samples a fixed 142.49 μs. A prior single-seed fixed-current window check from six to 24 nominal transits changed some mid-radius results by up to 1.51 km/s. The comparison cannot separate that sensitivity from finite-width and nonlinear effects. Use the trends with more confidence than small residuals or near-zero signs.

## Reproduction

Run from the repository root with the HI-FNS environment active.

~~~bash
python -m benchmarks.sorokina_shaping --plot-dir docs/rotation --json /tmp/jet-shaping.json
python -m benchmarks.sorokina_shaping --verify-orbits subset
~~~

The first command recomputes the reduced solution for both shots, both components and all four Maxwellian controls. It divides each archived full-orbit flux by its own relaxed density before averaging. The second compiles the independent Cartesian Boris integrator and repeats seed 32 at x = ±0.4 for (κ, δ) = (2, 0), (1.7, −0.4) and (1.7, +0.4) under both constraints. Use **--verify-orbits all** to reintegrate every archived ensemble.

The scans use κ = 1, 1.2, 1.4, 1.7, 2 at δ = 0 and δ = −0.4, −0.2, 0, 0.2, 0.4 at κ = 1.7. The shared case is counted once per constraint. Each of 72 ensembles uses 1,024 paired velocities per position, seeds 32, 75, 211 and 646 across replicates, 16 steps per reference gyroperiod and a source sample every seventh step. The full-orbit solver tabulates the source in 8,192 intervals, extends the fields beyond the boundary and sets the exterior source to zero. It uses an independently fitted H and its integral for the canonical momentum check. There is no absorbing wall, collision operator, recycling, beam torque or self-consistent electric-field evolution.
