# Kinetic rotation across the magnetic midplane

[User Guide](../USER_GUIDE.md#kinetic-rotation) · [Section 5 density-gradient extension](DENSITY_GRADIENT.md) · [Variable ion temperature and JET profiles](TEMPERATURE_GRADIENT.md) · [Implementation](../../rotation_kinetic.py) · [Benchmark](../../benchmarks/sorokina_rotation.py) · [Numerical results](../../benchmarks/results/sorokina-midplane.json)

**Question.** How does a thermal population with zero initial flow respond to a radial electric field before collisions redistribute its momentum? On a circular surface the inboard and outboard populations sample different sets of orbits. The toroidal velocity can reverse between those two points even though the local toroidal electric drift has the same sign at both.

![Local toroidal and vertical velocities and the electric drift compared with independent orbit integration](sorokina-midplane.png)

The curves are HI-FNS calculations using the parameters of Fig. 2 of [E. A. Sorokina and V. I. Ilgisonis, Plasma Physics Reports 38, 279–289 (2012)](https://doi.org/10.1134/S1063780X12040071). The points come from a separate full-orbit calculation in this repository. Neither series uses digitized values from the figure.

## What the model measures

In the uniform control (peaked source share 0), the initial source is spatially uniform, isotropic and Maxwellian. Its thermal speed is $v_T=\sqrt{2T_i/m}$ with temperature in energy units. At observation point $\mathbf{x}$ and velocity $\mathbf{v}$, let $(\mathbf{x}_{-t},\mathbf{v}_{-t})$ denote the inverse Lorentz characteristic in static fields. Equations (2)–(5) of the paper give the local distribution and velocity moments

$$
\bar f(\mathbf{x},\mathbf{v})=\frac{1}{\tau}\int_0^\tau f_0(\mathbf{x}_{-t},\mathbf{v}_{-t})\,dt,
\qquad
\mathbf{V}(\mathbf{x})=\frac{\int \mathbf{v}\bar f\,d^3v}{\int\bar f\,d^3v}.
$$

The velocities in the numerator are those at the observation point. Replacing them with the time-averaged velocities of particles launched there changes the observable. The averaging window must be long enough to sample transits and bounces and short compared with collisional relaxation. The desktop takes the phase-mixed limit.

The initial density matters. A Maxwell–Boltzmann density proportional to $\exp(-Ze\Phi/T_i)$ makes the distribution a function of total energy alone. It is stationary and has zero mean flow. The benchmark instead starts with **uniform density** at fixed temperature in the prescribed field. The induced flow describes relaxation from that initial condition. An electric field alone cannot specify the rotation of an arbitrary plasma.

## Geometry and signs

The following derivation covers **Circular reference**. See [shaped surfaces at fixed q and fixed current](SHAPING.md) for the generalized transit average, Ampère normalization and both JET comparisons.

Use cylindrical coordinates $(R,\phi,Z)$ and $r^2=(R-R_0)^2+Z^2$. The signed plot coordinate is $x=(R-R_0)/a$ at $Z=0$. Write $s_I$ and $s_B$ for the signs of plasma current and toroidal field in the geometric toroidal direction. The constant $q$ is the positive input **Assumed q0** in the circular field model. With $B_0$ a positive magnitude and $E_a$ the outward-positive edge field, the SI fields are

$$
(B_R,B_\phi,B_Z)=\frac{B_0}{R}\left(s_I Z/q,\ s_B R_0,\ -s_I(R-R_0)/q\right),
\qquad \Phi=-\frac{E_a r^2}{2a},\qquad E_r=E_a r/a.
$$

The paper uses positive $E_0$ for an inward field, so enter $E_a=-E_0$ after conversion to V/m. The desktop reports $V_\phi$ along the current. Reversing current reverses the geometric toroidal velocity, leaving the co-current value unchanged. Reversing $B_\phi$ reverses $V_Z$. A positive vertical velocity always points upward. The local poloidal basis changes orientation between the two midplane crossings.

## Semi-analytical reduction used in the desktop

This derivation is the HI-FNS approximation to the homogeneous-source calculation in the paper. In SI units the invariants for a particle of charge $Ze$ are

$$
\mathcal E=mv^2/2+Ze\Phi,\qquad
P_\phi=mR v_\phi^{\rm geom}-s_I Ze B_0 r^2/(2q).
$$

Energy conservation gives $f_0(\mathbf{v}_{-t})/f_0(\mathbf{v})=\exp[Ze(\Phi_{-t}-\Phi)/T_i]$. Use the canonical momentum to replace the potential difference. Keeping the first-order perturbation gives

$$
\frac{\bar f-f_0}{f_0}\simeq
\frac{2U}{v_T^2 R_0}
\left(\overline{R v_\phi}-R v_\phi\right),
\qquad U=-\frac{E_a q R_0}{aB_0},
$$

where both toroidal velocities use the co-current frame. The unperturbed first moment is zero, so a first-order density change does not enter the velocity at this order. The subtraction includes **all** local gyro phases and pitch directions. Dropping the perpendicular part of the local velocity would lose the electric drift.

To calculate the orbit average, evaluate the parallel motion on the unperturbed circular surface, retaining the first-order orbit displacement through the invariant above. Put $d=ax/R_0$, $\epsilon=|d|$, $R_{\min}=R_0(1-\epsilon)$ and $R(\theta)=R_0(1+\epsilon\cos\theta)$. The magnetic field magnitude is proportional to $1/R$ on this circle. Magnetic moment conservation gives the passing condition $|\xi|\ge\sqrt{1-R_{\min}/R}$ for local pitch $\xi=v_\parallel/v$. Trapped particles reverse their parallel motion and their leading bounce-average parallel momentum vanishes. The local isotropic fraction in this interval is $\sqrt{1-R_{\min}/R}$.

For passing particles let $u$ be the absolute pitch at $R_{\min}$. At a given radius, $\xi\,d\xi=(R_{\min}/R)u\,du$. Along a field line the arc length per unit poloidal angle is constant. The reciprocal pitch therefore supplies the transit-time weight

$$
D(u,\epsilon)=\frac{1}{\pi}\int_0^\pi
\frac{d\theta}{\sqrt{1-(1-u^2)R_{\min}/R(\theta)}}.
$$

The transit average of $R v_\parallel$ is $\operatorname{sgn}(\xi)v R_0/D$. Gyro averaging the passing term, using the isotropic Maxwellian speed moment $\langle v^2\rangle=3v_T^2/2$, and subtracting the local moment yields

$$
H=\frac{1-\epsilon}{(1+d)[1+(d/q)^2]}\,3\int_0^1\frac{u}{D(u,\epsilon)}\,du,
\qquad
V_\phi=U[H-(1+d)],\qquad V_Z=-s_B U\frac{d}{q}H.
$$

Both integrals use Gauss–Legendre quadrature with 48 nodes by default. The angle substitution $\theta=\pi(1-y^2)$ resolves the transit-time peak near the mirror boundary. On axis $D=1/u$ and $H=1$, so both flows vanish in this approximation. At zero field the initial Maxwellian is stationary everywhere. For finite fields the perpendicular part agrees with $\mathbf E\times\mathbf B/B^2$ and the remaining velocity is parallel to $\mathbf B$. The dashed profiles show the drift alone.

## Independent orbit check

Use the paper's proton example, $T_i=3.36$ keV, $R_0=1.5$ m, $a=0.3$ m, $B_0=2$ T and $q=1$. The inward field of 0.6 statvolt/cm corresponds to $E_a=-17987.54748$ V/m. Both field and current are positive in geometric coordinates. This calculation is independent of the desktop heating and fueling presets.

The benchmark backtracks full Lorentz trajectories with symmetric drift and Boris velocity updates. A scrambled Sobol sample and its negative sample the local Maxwellian. The weight correction is $\exp[(v^2-v_{-t}^2)/v_T^2]-1$. Subtracting the known equilibrium contribution reduces noise. The density denominator includes the equilibrium part and the averaged correction. The benchmark uses the full electric field, gyro motion and finite radial excursions. It extends the analytic fields and uniform source through the nominal boundary. There is no absorbing wall.

The thermal speed is 802.31 km/s. The response parameter is 0.0560 and the orbit scale is 0.0140. One nominal transit takes 2πqR₀/vT. Individual bounce and transit times depend on pitch and speed.

| x | Reduced Vφ/vT | Full orbit Vφ/vT | Reduced VZ/vT | Full orbit VZ/vT |
|---:|---:|---:|---:|---:|
| -0.8 | +0.012589 | +0.012503 ± 0.000025 | +0.009547 | +0.009556 ± 0.000066 |
| -0.4 | +0.007077 | +0.006979 ± 0.000015 | +0.004691 | +0.004669 ± 0.000055 |
| 0 | 0 | −0.000379 ± 0.000019 | 0 | −0.000094 ± 0.000037 |
| 0.4 | −0.010579 | −0.010720 ± 0.000109 | −0.003996 | −0.003977 ± 0.000124 |
| 0.8 | −0.021807 | −0.021858 ± 0.000330 | −0.006914 | −0.006823 ± 0.000143 |

The points and error bars give the mean and population standard deviation across 4 independently scrambled ensembles. Each ensemble uses 2,048 velocities per position, eight nominal transits (94.0 μs) and 16 steps per on-axis gyroperiod. This spread measures sampling variability. It does not include systematic errors from finite averaging time, neglected physics or the source assumptions.

The largest absolute difference between a reduced moment and an ensemble mean over these five points is 0.00038 vT. On axis the full orbits give Vφ ≈ -304 m/s. The narrow-orbit approximation forces zero there. Use absolute differences near a reversal.

**Time-step check.** With 1,024 velocities per point, identical initial samples and four nominal transits, increasing resolution from 16 to 32 steps per gyroperiod changes either normalized velocity by at most 2.09e-07. The maximum sampled energy error divided by Ti falls from 1.75e-05 to 4.38e-06. The corresponding canonical momentum error divided by mR₀vT falls from 0.000156 to 3.91e-05. Invariants are sampled once per nominal gyroperiod and at the endpoint. These checks establish integration accuracy for this example. They do not prove convergence to infinite averaging time.

Run from the repository root with the HI-FNS Python environment.

```bash
python -m benchmarks.sorokina_rotation
python -m benchmarks.sorokina_rotation --orbits
python -m benchmarks.sorokina_rotation --convergence --plot midplane.png > check.json
python -m benchmarks.sorokina_rotation --replay benchmarks/results/sorokina-midplane.json --plot replay.png
python -m unittest benchmarks.kinetic_rotation_acceptance
```

The first command evaluates the fast model. The second adds a finite-time check. The third repeats the full refinement study and can take several minutes. The fourth redraws the comparison from the archived orbit samples. Desktop acceptance requires a display or Xvfb.

## Applicability and comparisons

- **Field strength.** The response parameter is $|U|/v_T$. Values approaching unity invalidate the linear expansion. Field-induced changes of the trapped boundary and the small central offset in the particle solution are omitted.
- **Orbit size.** The second diagnostic is $q\rho_L/a$, with $\rho_L=mv_T/(eB_0)$. It is a scale estimate for singly charged thermal ions. Local radial excursions can be important near the axis, trapped boundary and plasma edge even when this global ratio is small.
- **Thermal inputs.** The analytic source uses the solved bulk ion temperature and mean H/D/T fuel mass for these diagnostics. It uses bulk ion and electron temperatures for $c_s=\sqrt{(T_i+T_e)/m}$. For uniform density and temperature at fixed field and geometry the leading dimensional velocities are independent of temperature and ion mass. This property need not survive changes of orbit width or source profile.
- **Geometry and sources.** The circular model uses the operating-point major and minor radii. It omits shaping and prescribes the field-line q variation geometrically. A resolved equilibrium selection still affects the thermal solve. The [Section 5 extension](DENSITY_GRADIENT.md) adds an isothermal, radially peaked source. The [HI-FNS profile extension](TEMPERATURE_GRADIENT.md) also accepts solved thermal fuel density and ion temperature. The calculation excludes losses, recycling, replenishment and collisions.
- **Interpreting JET.** Establish an independent radial electric field, measurement location, species and sign convention before comparing against a discharge. The [archived profiles for JET #94980 and #96713](../../benchmarks/examples/jet-rotation-profiles.json) contain fitted angular velocity, temperature, density, heating and torque data. They supply no independent radial electric field. A rotation fit used to infer the field cannot then serve as an independent validation of the response. Local midplane velocities cannot be substituted for the flux-surface angular velocity or added as a torque to the 1D momentum equation.
