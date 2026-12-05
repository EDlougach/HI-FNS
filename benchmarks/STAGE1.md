# Stage 1 profile case

Run one fixed-boundary operating point from the HI-FNS checkout using its
Python environment. The command writes a separate result and does not run a
density scan.

```sh
python -m profile_case benchmarks/examples/ponte-profile-case-v1.json /tmp/ponte-result.json
```

The example reproduces the PONTE preset. Install the pinned dependencies in
`requirements.txt` to use both thermal modes. The BeamPlasma pin includes
the Stage 1 `EquilibriumModel.prescribed_profile_point` API.

```sh
python -m profile_case case.json /tmp/case-result.json
python -m unittest benchmarks.profile_case_acceptance
```

## Input and result

The top-level object has `format: "hi-fns-profile-case"`,
`schema_version: 1`, a nonempty `case_id`, and the following fields.

| Field | Contract |
|---|---|
| `equilibrium` | `reduced_0.5D`, `analytical_miller`, or `calculated_2d`. See [Stage 2](STAGE2.md) for additional modes. |
| `thermal_mode` | `power_balance` or `prescribed`. |
| `plasma` | Native `PlasmaParams` keys. Supply `major_radius` and `minor_radius` in m, `elongation`, `triangularity`, `plasma_current` magnitude in A, `toroidal_field` magnitude in T, and separate `ip_sign` and `bt_sign`. Also supply the thermal `hydrogen_fraction`, `deuterium_fraction`, and `tritium_fraction`, summing to one, and `effective_charge`. Other accepted settings use the native names and defaults. The profile arrays own the density and peaking inputs. |
| `beams` | One or more `BeamParams` objects. Each requires `species` (H, D, or T), `power_MW`, and `beam_energy_keV`. Optional `energy_fractions` split power among full, half, and third energy. Use zero MW for a thermal-only calculation. |
| `profiles` | Shared `rho` nodes with `coordinate: "sqrt_enclosed_volume_fraction"` and strict increase from 0 to 1 and adjacent nodes more than 1e-10 apart. Include `ne`, `Te`, and `Ti` vectors and `units: {"rho":"1","ne":"m^-3","Te":"keV","Ti":"keV"}`. Each interior sample must be positive. The LCFS sample may be zero. |

In `power_balance`, each vector must follow the native shape
X(0) × (1 − ρ²)^(2p) with p ≥ 0. The sample values define density and
temperature shapes. The existing power balance computes the temperature
amplitudes from heating and confinement. Set `plasma.profile_averaging` to
true for nonflat profiles. A flat case may use the native flat model.

In `prescribed`, use either BeamPlasma provider. The solver interpolates the
arrays linearly in volume radius and retains the input nodes alongside its
base radial grid. The profiles feed attenuation, slowing-down residence,
thermal and beam-target fusion, and current diagnostics. The existing reduced
heating split uses volume-averaged electron temperature. The analytical
attenuation uses the radial density with the provider's legacy stopping
cross-section convention. Confinement and heating residuals are diagnostics
for this mode, and alpha feedback is disabled. Geometry and current remain
prescribed for the equilibrium solve.

On success the `hi-fns-profile-case-result` output includes the case ID,
schema version, dependency versions, effective inputs and expanded beam
components, and the existing scientific result with quantities and grids.
The supported Python entry point is `profile_case.run_profile_case(case)`,
which returns the same JSON-compatible envelope. Exit code 0 is success,
2 is a validation or calculation error, and 3 is a physically infeasible
point. Error results carry a machine-readable code and validation errors
include the relevant field path.
