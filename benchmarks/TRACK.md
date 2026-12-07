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

Choose a **Tracking method**. **Fixed surface** is the default.
**Direct GC** integrates the drift orbit and is the reference method.
**Hybrid GC** uses the same drift model and can reuse complete transits
or bounces when its orbit checks pass. Both GC methods use curvature
and grad-B drifts, mirroring and local classical drag from the birth
position. Enter a **Horizon fraction** from 0 to 1 for either GC method.
Each marker has its own time limit:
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
The Track caption reports the active marker's simulated time and horizon.
For Hybrid GC it also shows tracing, cycle reuse and direct integration.
The beamline status counts markers that reused cycles and markers that
needed fallback, with the reason. A routine final partial cycle after
successful reuse is part of Hybrid GC. It adds no fallback count. The
processed count and residence plots update when the marker finishes.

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

## PONTE direct-GC baseline

Run the Stage 1 benchmark with the matching local BeamPlasma checkout installed
in HI-FNS's virtual environment:

```sh
.venv/bin/python -E -s -m benchmarks.ponte_direct_gc --study --output ponte-gc.json
```

The benchmark uses the coupling guide's 5 MW PONTE setup at fixed 10 ms
confinement. It uses both the analytical Miller field and the accepted
current-fit field from the same operating point. Each field has five
deterministic 120 keV deuterium launches. Co- and counter-passing launch with
pitch +0.94 and -0.94. The trapped launch has pitch -0.20. The barely trapped
launch has pitch +0.54 on Miller and +0.50 on the fitted field, close to the
passing side at +0.55 and +0.51 respectively. The near-loss launch starts
just inside the LCFS with an outward orbit. The report stores the exact launch
coordinates and direction used at every refinement level.

The default 0.10 μs horizon measures a short orbit segment. The fixture name
describes the launch, and the reported orbit class describes the transit or
pitch reversal actually observed within the requested time. For an orbit-scale
reference, choose one launch and extend the same physical time in every
refinement run:

```sh
.venv/bin/python -E -s -m benchmarks.ponte_direct_gc --provider fitted --marker co-passing --horizon-us 4 --study
```

Model and field setup, integration and tallying are timed separately. The JSON
includes RHS calls, accepted steps, termination time and reason, independent
terminal kinetic energy, the energy ledger, and per-shell residence, pressure,
heating and signed current for a launch rate of one ion per second.

With `--study`, **tighter** tests solver tolerance and the timestep cap on
the nominal field grid. **finer_field** refines the field grid at the tighter
settings and keeps the same absolute cap. For a fitted equilibrium this
resamples the same resolved field. Review the two comparisons separately.
The provisional checks require matching termination and observed orbit type,
terminal positions within 1 mm, termination times within 1%, terminal
kinetic energy within 0.1% of the birth energy, and at most 2% normalized
shellwise L1 change in each radial tally. A **check** flag identifies outputs
that require further refinement or a review of the error budget. Use
`--refinement 4` to test a larger refinement on selected launches.

### Recorded 0.10 μs reference

The [Stage 1 report](results/ponte-direct-gc-stage1.json) records the first
run on both fields. The eight interior launches passed both short-window
refinement comparisons. Both near-loss launches terminated at the LCFS.
Tighter solver settings agreed with the nominal crossing times. Refining
the field grid moved the Miller crossing from 53.61 to 48.51 ns and the fitted
crossing from 9.59 to 17.07 ns. Further fitted-field refinements at factors 4
and 8 gave 12.26 and 11.29 ns. The loss timing still needs a converged
near-boundary field reference for accuracy claims.

The 4 μs fitted-field co-passing run observed a full transit at all three
settings and passed both refinement comparisons. The largest shellwise L1
change was 0.21% under solver refinement and 0.17% under field refinement.
The nominal run took 4,277 steps and about 60 seconds on the reference host.

## Stage 2 direct-GC radial lookup

Track uses a screened volume-radius table on Analytical Miller equilibria.
Each cached interior cell is checked against exact radius evaluations at
interior and edge-midpoint samples. The axis region, the LCFS halo,
unverified cells, and residence samples close to a radial shell edge use
exact lookup. The LCFS event keeps its existing field and boundary data.
The thermal event uses exact radius whenever the marker energy is low
enough for a thermal crossing. Fitted and other grid equilibria use exact
radial lookup in Track.

Use the matching Stage 2 BeamPlasma checkout to compare both lookups at the
same field, marker, timestep settings, and horizon:

```sh
.venv/bin/python -E -s -m benchmarks.ponte_direct_gc --provider miller --compare-lookup --output ponte-gc-lookup.json
```

The report separates table preparation from tracking time and includes
lookup hit counts and the same radial and termination comparisons as the
Stage 1 refinement study. In the 0.10 μs PONTE tests, the four interior
Miller launches ran 4.1–5.2× faster in the tracking phase, with the largest
normalized shellwise L1 change below 0.004%. Building the table took
about 1.2 seconds on that host and is shared across the beamline's markers.
The near-loss launch used zero cached radius values and retained its
reference crossing. This optimization leaves the Stage 1 near-boundary
field-refinement limitation in place.

For the 5.2 μs co-passing transit, add `--marker co-passing --horizon-us 5.2`
to the comparison command. The exact run took 235.5 seconds and the cached
run took 141.9 seconds (1.66× faster), with another 1.6 seconds for table
preparation. The cache served 33.5% of radius lookups. Both runs completed
6,449 steps with the same passing classification. The largest normalized
shellwise L1 change was 0.00063%, and the end positions differed by 2.5 nm.

## Stage 3 experimental hybrid GC

The worker's optional `hybrid_gc=True` mode traces a complete poloidal
transit or mirror bounce with the direct solver. It reuses the time spent
in each sampled radial shell for a block of whole cycles. The block
advances kinetic energy, magnetic moment and canonical toroidal momentum
using orbit-integrated drag. The next direct integration starts on the
same poloidal section with the updated invariants. Each block keeps a
direct period in reserve for the final partial cycle.

Orbit reuse requires a closed phase return and a clearly passing or deeply
trapped pitch history. The sampled orbit must stay below volume radius
0.90. A block can skip up to 32 cycles and is limited to 1.5% kinetic
energy change. A direct trace checks the period and radial residence after
each block. If it fails, the worker replays the block directly. The direct
solver handles early losses,
near-thermal motion, sensitive pitch histories and incomplete returns.

Compare the two methods on the same equilibrium, launch and horizon with
the local Stage 3 BeamPlasma checkout:

```sh
.venv/bin/python -E -s -m benchmarks.ponte_direct_gc --provider fitted --marker co-passing --horizon-us 16 --compare-hybrid --output ponte-hybrid.json
```

The report includes the number of skipped cycles and averaging blocks,
the direct-integration reason, the energy ledger, and errors in the same
radial tallies as the Stage 1 benchmark. Both methods use the Stage 2
radial-lookup policy. All ten 0.10 μs PONTE comparisons agreed, including
the Miller and fitted near-loss crossings at 53.61 ns and 9.59 ns. Those
short runs used direct integration throughout.

The fitted 16 μs co-passing comparison reused three transits. Tracking
took 271.7 seconds direct and 88.5 seconds with cycle reuse (3.07× faster).
The largest normalized shellwise L1 difference was 0.174%, the end
positions differed by 0.11 mm, and both energy ledgers closed. This case
passed the accuracy checks and fell short of the 10× PONTE speed target.

A synthetic 128.3-transit test reused 123 cycles and cut the number of
RHS evaluations from 19,550 to 877. The terminal points differed by
0.58 mm, and both heat channels agreed within 0.001%. This isolates the
benefit of cycle reuse on a regular orbit.

## Stage 4 Track and feedback integration

Hybrid GC is opt-in. The Stage 4 BeamPlasma worker provides method
and fallback diagnostics. Completed GC profile files record the horizon,
method, worker version, solver tolerances, step scale, radial lookup and
birth sampling settings. Hybrid files also record reuse limits and
fallback counts. Earlier profile files still load with their original
provenance.

Use a matched fitted PONTE batch to compare the prepared pressure and
toroidal-current targets, achieved plasma current and q95.

```sh
.venv/bin/python -E -s -m benchmarks.ponte_direct_gc --provider fitted --marker co-passing --marker near-loss --horizon-us 16 --compare-hybrid --output ponte-batch.json
.venv/bin/python -E -s -m benchmarks.ponte_gc_feedback ponte-batch.json --output ponte-feedback.json
```

The two 120 keV fixture launches share the full-energy post-prompt
birth rate equally. One exercises cycle reuse and one exercises the
direct LCFS crossing. The feedback check saves and reloads each
profile, then uses the same PONTE smoothing and relaxation for both
fixed-boundary fits. The orbit batch is a controlled comparison of
the two tracking methods on one fitted field.

The release comparison reused three transits on the co-passing marker and
handled the near-loss marker directly. The co-passing run took 220.8 s
with Direct GC and 74.5 s with Hybrid GC (2.96× faster). The prepared
pressure and current targets had normalized L1 differences of 6.30e-8
and 1.48e-8, respectively. Both feedback fits achieved 1.501746 MA for
the requested 1.50 MA, with q95 = 3.463822 to six decimals.

## Manual beam feedback

Solve a feasible Miller or Calculated 2D operating point and open
**Equilibrium → Beam feedback**. The source can be the operating point, a
completed Track run, or a saved beam profile JSON file. Fixed-surface and
guiding-centre runs retain distinct provenance. A guiding-centre run needs a
nonzero horizon and tracked residence. Use **Track → Save tracked profiles…**
to export the completed run directly. **Equilibrium → Save profiles…** exports
the selected source and includes the prepared profiles and settings when a
preview is available. **Load profiles…** restores the raw source and any saved
preparation settings for a fresh preview.

**Preview** remaps the beam terms onto the active normalized-flux shells and
preserves the pressure and current integrals using their respective volume and
poloidal-area weights. It smooths the selected source in normalized flux and
relaxes the beam terms toward it from the active operating point. The current
fit uses a uniform inductive remainder to meet the requested current on the
target shell areas. The candidate reports its achieved current on its own
grid. The preview shows the beam, bootstrap and inductive currents, and any
target shells carrying current opposite to the requested plasma current.
Source and target must share the directions of plasma current and toroidal
field.

**Solve once** creates a fixed-boundary candidate using the scalar fast-ion
pressure and the signed toroidal current target. The operating point is
recomputed on that field. **Accept** installs the candidate for the current
session. A normal **Run** uses the equilibrium selected in the input rail.
Tracking a fitted equilibrium requires a BeamPlasma worker that accepts
resolved equilibria.
