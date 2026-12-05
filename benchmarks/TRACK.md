# Deterministic beam-ion tracking

The desktop **Track** tab uses BeamPlasma's fixed-surface tracker. The Linux launcher installs the BeamPlasma revision pinned in
`requirements.txt`.

```sh
./run_hi_fns.sh
.venv/bin/python -m unittest benchmarks.tracking_acceptance
```

Select **Analytical Miller** or **Calculated 2D**, solve an operating point,
then open **Track** and press **Start**. The tab uses that solved snapshot.
Choose **Pause** to pause both beamlines after their current marker. **Start**
resumes the paused run. **Stop** returns partial accumulated results. Operating
points with Reduced 0.5D can use the existing analytical fast-ion diagnostics.
Birth maps are available as soon as the worker prepares its markers. The
other views refresh with accumulated results as markers finish and flag the
plots as partial until tracking completes.

**Progress** shows a separate cross-section for each NBI. Open circles are
queued births, filled circles are tracked births, and faded circles are
rejected or unresolved. Colors distinguish the energy components. **Births**
shows the raw birth map and raw/retained radial sources. **Pressure** shows
parallel and perpendicular second moments. **Residence** shows fast-ion
density and signed toroidal charge-flow density. **Energy–pitch** shows the
population per bin accumulated along the trajectories. **Comparison** shows
heating powers and radial profiles alongside the operating-point values.

## Model and interpretation

- Neutral rays are divided into fixed-length attenuation segments with a
  shortened last segment where needed. Birth weights are scaled per component
  to the solved total ionization. The existing analytical prompt-loss
  probability determines the surviving weight at each segment. Track uses
  this prompt-retained source. The operating point may also include CX and
  delayed loss, so the comparison labels those source definitions.
- Each retained marker follows a fixed magnetic surface. The code integrates
  the poloidal transit or bounce measure using the local magnetic field and
  resolves mirror points with a linear crossing within a field-line segment.
  The pitch reverses at a mirror. The fast-ion speed decreases with the
  existing reduced drag law. At fixed energy the field-line geometry is
  independent of speed, so the calculation can skip complete cycles and
  accumulate their residence analytically. Partial cycles retain the
  marker's phase. There is no radial drift, Coulomb diffusion, or pitch
  scattering in Track. The display is axisymmetric and uses toroidal bins.
- The solved radial background supplies density and temperature on the birth
  surface. Drag power is partitioned into electron and ion channels and
  integrated to the local threshold E = Ti in keV. The residual energy at
  the threshold is reported separately. Unresolved markers and stopped work
  remain in the power accounting.
- Beam-target D–T and D–D rates use a stationary thermal target approximation.
  Track estimates fast-ion toroidal charge flow and drag torque. The existing
  operating-point NBCD and rotation models supply the shielded current and
  momentum-transport closure.
