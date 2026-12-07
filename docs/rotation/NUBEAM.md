# Rotation R2 NUBEAM torque and power scans

R2 imports the per-beamline thermal torque in a TRANSP run CDF into an HI-FNS Rotation case. It also builds per-MW torque kernels from separate steady single-beam runs and compares their superposition with a simultaneous-beam run at the same background.

## Import a run

Install `netCDF4` alongside the R1 headless dependencies. The cache and native rotation solver only require the R1 dependencies.

```sh
python3 -m pip install netCDF4
python3 -m rotation_nubeam import template.json run.CDF map.json run-case.json > run-import-audit.json
python3 -m rotation_transport run-case.json rotation-result.json
```

The template supplies the R1 equilibrium geometry, thermal profiles, transport, edge rotation, output sample times and the beamline IDs, species and directions. Its beam power and torque placeholders are replaced. Use one sample at a steady reference time or a set of times for transient replay within both CDF time axes. For transient replay, include the times needed to resolve changes in the sources.

The mapping file identifies the source run, sign convention and radial grid. This example uses illustrative source edges and IDs:

```json
{
  "format": "hi-fns-nubeam-map",
  "schema_version": 1,
  "run_id": "example-run",
  "equilibrium_id": "example-equilibrium",
  "beam_configuration_id": "example-NBI-geometry-energy-and-settings",
  "sign_to_co_current": 1,
  "source_psi_n_edges": [0.0, 0.5, 1.0],
  "beam_numbers": {"nbi1": 1, "nbi2": 2}
}
```

- `equilibrium_id` must match the template. Supply one normalized poloidal-flux face per native shell boundary, including the axis. Get the faces from the same equilibrium, in CDF shell order. In the archived run checked here, `PLFLX` provides axis-relative poloidal flux at the outside face of each shell. Prepend zero and divide by the edge value for a fixed time slice. Verify the flux convention for each source and use a fixed mapping only over a window where those faces are representative.
- `sign_to_co_current` is +1 when the archive torque is positive along the plasma current and −1 for the opposite convention. The conversion acts on every signed shell. Beam launch direction comes from the template.
- `beam_configuration_id` identifies the beamlines, source geometry, steering, species, energies and energy fractions. Keep it identical across runs used to calibrate or test the same kernels.
- The importer reads `TQTOTnn`, `TQCOLnn`, `TQJBnn`, `TQTHnn` and `DVOL` on `TIME3`. It reads `PINJnn` on `TIME`. It honours the template's held or linear interpolation and rejects extrapolation. Torque densities are converted to SI and multiplied by native shell volume before radial remapping.
- The remap distributes each signed native shell total by its overlap in normalized poloidal flux. The audit compares source and target volumes, reports shell torque by channel, separates diagnostic closure from remap conservation, and retains the reported `TQTOTnn` as the applied source. Review the closure residual before using the profile. Keep the original CDF for the source channels and separate fast-ion storage and loss diagnostics.
- The case records one `beamline_total` source per line. This v1 schema extension retains the energy-component form used by earlier cases and carries the beamline total without an energy label. R1 can replay either source scope.

## Calibrate and test superposition

Produce one steady import per beamline from an independent run in which only that line was powered after settling. The same template must declare all lines in each run, including inactive lines. To test superposition, import a separate simultaneous run with both beams active.

```sh
python3 -m rotation_nubeam cache co-case.json counter-case.json kernels.json
python3 -m rotation_nubeam compare kernels.json simultaneous-case.json comparison.json
python3 -m rotation_nubeam scale kernels.json simultaneous-case.json split-case.json --power nbi1=2.2 --power nbi2=3.0
python3 -m rotation_transport split-case.json split-rotation.json
```

The cache checks for identical radial geometry, thermal backgrounds, edge rotation and beam configuration. It scales torque by injected MW for one steady case at a time. The comparison reports each beamline's integrated and shellwise errors, the signed net error, and observed and predicted cumulative torque. Its relative shell error is normalized by the sum of absolute reference beamline torques over the shells, so it remains meaningful near net cancellation. Use the simultaneous comparison at the powers of interest to determine where superposition is accurate enough.

## Verification

Run the synthetic co/counter cases, including exact cancellation and a deliberate simultaneous-run discrepancy:

```sh
python3 -m unittest benchmarks.rotation_r2_acceptance
```

An import smoke check used the local archived NSTX TRANSP run `120967E03` at 0.4238876104 s. On a different target shell grid, the two remapped beam torques equalled the native integrals of 0.87474783 N·m and 0.69221228 N·m. This check covers CDF conventions and conservative remapping. The matched high-power co-only, counter-only and simultaneous TRANSP runs are still needed to establish the physical accuracy of cached superposition.

[TRANSP CDF format](https://transp.jetdata.eu/docs/Webpages/output.html) · [TRANSP output dictionary](https://transp.pppl.gov/nml/transp_output.html) · [Per-beam momentum balance](https://transp.jetdata.eu/docs/Help/HelpFile/body_transp_hlp.html)
