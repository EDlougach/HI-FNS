# Stage 4 kinetic handoff

The profile-case runner can export weighted fast-ion birth markers. Add this
field to a case that uses a BeamPlasma equilibrium.

```json
"kinetic_handoff": {"max_markers_per_component": 32}
```

This also requests the Stage 3 field grid and LCFS. Read the markers under
`feedback.kinetic_handoff` and the magnetic field under `feedback.field`.
Each marker is one neutral attenuation segment midpoint before prompt,
charge-exchange, and delayed orbit loss. Its weight is a steady birth rate
in particles per second. The component weights sum to the solver's raw
capture rate, including manual capture normalization when selected. The
handoff does not replace the reduced results in the profile case.

Columns give cylindrical R, toroidal angle, Z, physical cylindrical
velocity, signed v·B/(vB), and weight. The toroidal origin is set to zero
by axisymmetry and the velocity retains the corresponding local direction.
Each component supplies its ID, beamline index, isotope, mass, charge, and
energy in SI units. The physical velocity provides the gyrophase for
full-orbit launch. When the cap is below the number of segments, the exporter
takes deterministic equally weighted quantiles of the native rate distribution.
Check convergence by increasing the cap, especially for losses near the LCFS.

## Reference adapter

The optional BeamPlasma adapter consumes the same serialized fields and
markers available to an external FastOrbits implementation. Install the BeamPlasma commit pinned in
`requirements.txt` to use the Stage 4 API.

```sh
python -m profile_case case.json /tmp/kinetic-births.json
python -m orbit_case /tmp/kinetic-births.json /tmp/gc.json \
  --model gc --duration-s 1e-7
python -m orbit_case /tmp/kinetic-births.json /tmp/fo.json \
  --model fo --duration-s 1e-7
python -m unittest benchmarks.kinetic_handoff_acceptance
```

The reference uses static axisymmetric magnetic fields with cylindrical
components bilinearly interpolated on the exported R–Z grid. Nearest valid
nodes fill the masked halo needed for interpolation and event localization.
Full orbit integrates the magnetic Lorentz equation from the physical birth
position and velocity. Guiding centre uses first-order magnetic drifts and
mirror acceleration with constant magnetic moment. It shifts the physical
birth position by the first-order gyroradius to initialize the centre and
sets its magnetic moment to match the initial energy at the displaced centre.
The local field interpolation can affect both loss estimates and invariant
accuracy. The adapter reports the maximum relative energy error per component.

An event is the first outward LCFS polygon crossing within the requested
horizon. Full orbit detects a particle crossing and guiding centre detects a
centre crossing. A launch outside the LCFS is counted separately as an
immediate loss. Loss powers use the marker's birth energy. Per-marker
outcomes retain launch order and report elapsed time and terminal position.
Survivors are reported at the horizon. Near the LCFS, the two events can disagree because
the full orbit resolves the gyroradius. Short grazing excursions can be
sensitive to time resolution, field resolution, and the LCFS polygon.

The moment maps are cell averages over full toroidal bin volumes in [Z,R]
order. Each marker contributes its birth rate times its time in the bin,
integrated by midpoint quadrature along the orbit. Pressure is the parallel
and perpendicular second moment in the laboratory frame. The signed
toroidal current is the fast-ion charge flow. The GC current omits
magnetization and both modes omit the electron return current. The adapter
models collisionless finite-horizon transport with no electric field. It
provides no steady-state slowing-down solution or net NBCD prediction.
