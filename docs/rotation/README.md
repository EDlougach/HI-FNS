# Rotation case, solver and torque comparison

Rotation R1 solves steady and transient 1D toroidal angular momentum from an R0 case with prescribed equilibrium metrics, thermal profiles and signed beam torque. The existing profile-case, operating-point and desktop workflows continue to use their current rotation settings.

[JET surface comparison](JET_SURFACE.md) · [Mapped JET fields and full orbits](JET_MAPPING.md) · [Shaping scans at fixed q and fixed current](SHAPING.md) · [Kinetic midplane rotation and orbit check](KINETIC.md) · [Temperature and density gradients in two JET cases](TEMPERATURE_GRADIENT.md) · [Steady momentum balance and JET replay](MOMENTUM_BALANCE.md) · [Illustrated transport guide](HI-FNS_Stage_3_Rotation_Guide_and_JET.pdf) · [JET particle transport study](HI-FNS_Stage_3D_JET_particle_transport.pdf)

## Run or validate a case

The headless commands use NumPy and `jsonschema`. In an existing HI-FNS virtual environment, NumPy is already installed. Install `jsonschema` in the same environment as the headless commands.

```sh
python3 -m pip install 'jsonschema>=4.18,<5'
python3 -m benchmarks.rotation_r0 benchmarks/examples/rotation-synthetic-case-v1.json
python3 -m rotation_transport benchmarks/examples/rotation-synthetic-case-v1.json rotation-result.json --max-step-s 0.001
python3 -m unittest benchmarks.rotation_r0_acceptance benchmarks.rotation_r1_acceptance
```

[Case schema](rotation-case-v1.schema.json) · [Synthetic case](../../benchmarks/examples/rotation-synthetic-case-v1.json) · [Benchmark acquisition](BENCHMARKS.md) · [R2 NUBEAM import and power scans](NUBEAM.md) · [R3 full-orbit comparison](FULL_ORBIT.md) · [R4 validation and replay](REPLAY.md) · [R5 beam-split scan](SCAN.md) · [R6 TGYRO check](TGYRO.md)

## Exchange conventions

- **Radial coordinate.** Version 1 uses normalized poloidal flux `psi_n` increasing from the magnetic axis (0) to the last closed flux surface (1). Each time sample uses the same fixed equilibrium, radial shell edges and geometry. Indices run from the axis outward. The existing beam-feedback handoff supplies `psi_n_edges` and shell volume for eligible equilibria. Prepare the additional geometry moments on those equilibrium surfaces before an equilibrium-backed replay. Convert toroidal flux and volume radius through the same equilibrium. Record the equilibrium ID and input or run identifier in provenance.
- **Shell geometry.** Store shell volume and volume-averaged R². With piecewise constant thermal-ion mass density in a shell, its rotational inertia is density × shell volume × mean R². Compute both face geometry factors on the same equilibrium surfaces. The diffusion factor is the surface integral of R² |∇psi_n| dA (m³). The advection factor is the surface integral of R² dA (m⁴). With a flux-surface-constant normal pinch speed and local mass density, these factors give integrated momentum fluxes in N·m. The axis has zero face factors. The outer face has prescribed angular velocity in v1.
- **Signed quantities.** Positive toroidal angular velocity and torque are directed along the plasma current. Positive radial pinch points toward the edge. Beam direction labels the neutral launch and places no sign constraint on individual torque shells. Store total torque transferred to thermal plasma in N·m per shell and component, with shell volume already integrated. A component with zero injected power can still transfer torque from its existing fast-ion population. Each time sample contains every declared component.
- **External torque accounting.** The upstream producer must assemble the thermal torque from its documented collisional, return-current and thermalization channels. Keep the native channel ledger, fast-ion angular momentum storage, loss terms and numerical uncertainties with external run outputs. Check that the conversion counts each term once. Integrate a source density over native shells before conservative remapping. Record the coordinate, native units, sign, run ID and conversion in the source provenance. The [R2 importer](NUBEAM.md) converts documented TRANSP beamline torque outputs to this convention.
- **Time and background.** Case samples are in seconds, strictly increasing. One sample specifies a steady-state case. A transient starts at the first sample time with `initial_omega_rad_s`. Use linear interpolation for the prescribed thermal background and outer angular velocity. Use the specified `torque_interpolation` for beam power and torque. `previous` holds the current sample to the next sample, with each new value taking effect at its exact timestamp. Replay stays within the sample window. Transport coefficients are time-independent face arrays in v1. The exchange carries prescribed thermal-ion mass density separately from electron density, so the solver need not infer isotope composition.
- **Fixture coverage.** The synthetic case switches from co-only (+1 N·m) to counter-only (−1 N·m), then to zero integrated torque with a nonzero shellwise profile, and finally turns both sources off. All values are invented for software verification. The fixture establishes the input convention for R1 sign and cancellation checks and provides no discharge benchmark.

## Discretization and output

- The solver advances shell angular momentum, which is inertia times angular velocity. It interpolates the density to faces for diffusion and uses the upwind density and angular velocity for pinch. The axis has zero flux. At the outer face, diffusion and incoming pinch use the prescribed angular velocity. The outer-face density is the last shell value.
- One time sample requests a steady solve. Multiple samples request conservative backward Euler. Transport and the prescribed density and boundary are evaluated at the end of each substep. The solver integrates held or linear beam torque over each substep, so a held-source jump at a sample boundary affects the following interval. It uses 20 substeps per interval by default. Give `--max-step-s` to set the maximum time step and repeat with a smaller bound to check convergence.
- The result records angular velocity, shell and total angular momentum, per-component thermal torque and outward face flux at input sample times. Each transient interval records its applied torque impulse, face impulse and momentum change, with shell and global residuals. A steady result reports the shell difference between applied torque and net outward flux. A prescribed edge value applies at the last face. The last reported shell velocity is at the adjacent shell centre.
- External simulations provide the source and the geometry for experimental replay. The R1 numerical benchmarks use synthetic inputs. R2 imports these NUBEAM torque sources. Rotation validation against measured shots is a later stage.

A sample may supply `outward_face_convective_momentum_flux_Nm` on the shell faces, including zero at the magnetic axis. This signed, prescribed angular momentum flux is added to the diffusion and pinch fluxes. Its divergence removes momentum from each shell. An omitted field means zero. The transient solver integrates this flux linearly in time and reports its impulse separately from the total face impulse. For a TRANSP replay, integrate the signed `MCONV` density over shell volumes and conservatively remap the resulting shell divergence before constructing cumulative face flux. A replay using interpretive convection inherits the archived rotation information.

## Verification references

For the steady diffusion test, use a periodic straight cylinder of length 2πR₀ and minor radius a with a constant toroidal lever arm R₀. Let ψ = (r/a)², set thermal mass density ρ and momentum diffusivity χ constant, use zero pinch, and prescribe uniform thermal torque density S in N·m per m³. For any radial mesh, supply:

- Shell volume 2π²R₀a² Δψ and shell mean R² = R₀².
- Diffusion face factor 8π²R₀³ ψ and advection face factor 4π²R₀³a √ψ.
- Shell torque S times shell volume and prescribed edge rotation Ω_edge.

The steady reference is Ω(ψ) = Ω_edge + S a²(1 − ψ)/(4ρR₀²χ). It is linear in ψ, so the exact shell average uses the midpoint of the two ψ edges. The outward edge momentum flux equals the integrated applied torque. Check the negative-torque case by reversing S with zero edge rotation. This idealized test isolates discretization and sign errors without approximating a physical MAST equilibrium.
