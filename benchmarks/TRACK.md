# Deterministic beam-ion tracking

The desktop **Track** tab uses the BeamPlasma installed in HI-FNS's virtual
environment. The launchers use a sibling checkout named `BeamPlasma` (or the
checkout specified by `BEAMPLASMA_DIR`) when available. Standalone installs
use the pin in `requirements.txt`.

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
population per bin accumulated along the trajectories and the residence-weighted
radial mean energy. Each NBI has one energy–pitch map and one radial curve.
Shells with zero tracked population remain blank. **Comparison** shows
heating powers and radial profiles alongside the operating-point values.
Its **Density and pressure** view overlays shell-averaged Track density,
parallel, perpendicular and kinetic scalar pressure with the reconstructed
profiles from **Profiles → Fast Ions** on the same volume-radius axis.

## Sampling and radial drifts

The controls beside **Stop** apply to the next tracking run. Leave **Rays /
beam** and **Step [mm]** blank for automatic aperture sampling and the existing
birth step. A pencil beam always has one ray. Explicit counts for a finite
aperture use deterministic equal-weight sampling of its truncated Gaussian
power profile. The caption reports the number of rays and markers actually
used by each beamline.

**Radial drifts** enables finite-horizon guiding-centre integration for
passing and trapped ions. It uses curvature and grad-B drifts, mirroring,
and local classical drag, with the GC launched at the birth position.
Enter a **Horizon fraction** from 0 to 1. Each marker has its own time limit:
the fraction times the classical slowing-down time from its birth energy
to the local ion temperature, estimated with density and temperatures at
its birth position. During orbit integration the drag and thermal cutoff
use the local plasma profiles. A fraction of 1 uses the full birth-local
estimate, so an ion can still reach the time limit before thermalizing.
A fraction of 0 gives zero orbit residence. Tracking ends at the thermal
cutoff, an outward LCFS crossing, or the time limit. Comparison shows
the residual energy at crossings and the time limit separately.
This option is more expensive than fixed-surface tracking. Its residence
profiles can be sensitive to the horizon, field interpolation, and the
guiding-centre approximation near the LCFS.

Long drift integrations check **Pause** and **Stop** within each marker.
A stopped marker contributes no unfinished trajectory to the results.
The Track caption reports the active marker's simulated time and horizon
while it integrates. The processed count and the residence plots update
when the marker finishes.

## Model and interpretation

- Neutral rays are divided into fixed-length attenuation segments with a
  shortened last segment where needed. Birth weights are scaled per component
  to the solved total ionization. The existing analytical prompt-loss
  probability determines the surviving weight at each segment. Track uses
  this prompt-retained source. The operating point may also include CX and
  delayed loss, so the comparison labels those source definitions.
- In the default mode, each retained marker follows a fixed magnetic surface. The code integrates
  the poloidal transit or bounce measure using the local magnetic field and
  resolves mirror points with a linear crossing within a field-line segment.
  The pitch reverses at a mirror. The fast-ion speed decreases with the
  existing reduced drag law. At fixed energy the field-line geometry is
  independent of speed, so the calculation can skip complete cycles and
  accumulate their residence analytically. Partial cycles retain the
  marker's phase. Both modes use drag without Coulomb diffusion or pitch
  scattering. The display is axisymmetric and uses toroidal bins.
- The solved radial background supplies density and temperature on the birth
  surface. Drag power is partitioned into electron and ion channels and
  integrated to the local threshold E = Ti in keV. The residual energy at
  the threshold is reported separately. Unresolved markers and stopped work
  remain in the power accounting.
- Beam-target D–T and D–D rates use a stationary thermal target approximation.
  Track estimates fast-ion toroidal charge flow and drag torque. The existing
  operating-point NBCD and rotation models supply the shielded current and
  momentum-transport closure.
