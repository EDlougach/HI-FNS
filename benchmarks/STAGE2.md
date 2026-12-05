# Stage 2 equilibrium inputs

Stage 2 extends [profile-case schema version 1](STAGE1.md) with an
`equilibrium_input` object. The three original provider names and their
default behavior are unchanged. Install the BeamPlasma commit pinned in
`requirements.txt` to use the Stage 2 API.

```sh
python -m profile_case case.json /tmp/case-result.json
python -m unittest benchmarks.equilibrium_inputs_acceptance
python -m unittest discover -s ../BeamPlasma/tests
```

| `equilibrium` | Required `equilibrium_input` fields |
|---|---|
| `geqdsk` | `path`, `flux_scale` |
| `force_balance_1d` | `psi_n`, `pressure_Pa`, `f_T_m` |
| `current_fit_1d` | `psi_n`, `pressure_Pa`, `shell_edges`, `target_j_phi_A_m2`, `edge_f_T_m` |
| `prescribed_current_2d` | `r_m`, `z_m`, `j_phi_A_m2`, `normalization` |

Calculated modes use the fixed Miller LCFS specified in the case by default.
They also accept an explicit `lcfs` object with aligned `r_m` and `z_m`
vertices in contour order. Supply representative machine dimensions in
`plasma` when using this option. The optional `grid_size` runs from 33 to
257 and defaults to 129. The two 1D solves also accept
`max_iterations` and `tolerance` for their flux fixed point. Each mode supports
the Stage 1 thermal inputs independently of the equilibrium sources.

## Imported G-EQDSK

The CLI resolves relative paths against the case file's directory. The Python
callable accepts `base_dir` for relative paths. `flux_scale` converts source
flux to signed Wb/rad under the convention B_Z = (∂ψ/∂R)/R. Supply ±1 for
source Wb/rad or ±1/(2π) for source Wb, with the sign chosen for the file.
The import uses the file's closed boundary, axis, flux grid, signed F profile
and signed plasma current. Supply representative machine dimensions in
`plasma` for the reduced beam-loss and transport formulas. The imported
boundary and field determine tracing and surface volumes.

## 1D equilibrium sources

Use normalized poloidal flux `psi_n` increasing from 0 at the axis to 1 at the
LCFS, distinct from the thermal input's volume radius. `pressure_Pa` is scalar
isotropic pressure on that axis, and F = R B_phi is signed in T·m.

- `force_balance_1d` solves Δ*ψ = −μ₀R² dp/dψ − F dF/dψ. It interpolates p
  and F² with shape-preserving cubic interpolants and differentiates with
  respect to signed physical flux. The signed plasma current in the case
  supplies an iteration seed. The solved current is the poloidal-area integral
  of the resulting toroidal current density.
- `current_fit_1d` replaces the prescribed F array with shell targets for the
  poloidal-area mean J_phi. Supply one target per interval between adjacent
  `shell_edges`, which span 0 to 1 in normalized flux. In each shell,
  fit a constant coefficient multiplying 1/R in J_phi after accounting for
  its pressure contribution. Reconstruct F² from this coefficient, anchored
  at the signed `edge_f_T_m`. A fit that gives nonpositive F² or has an empty
  shell fails. The output reports achieved means and residuals using the
  converged grid. Start with broad shells because narrow bins amplify
  discrete changes in shell membership. The shell targets determine the
  integrated current. The case current sets the iteration seed.

## Prescribed 2D toroidal current

The input mesh axes `r_m` and `z_m` are increasing in metres and must cover
the LCFS bounding box. Store `j_phi_A_m2` as rows in Z, columns in R.
The solver interpolates the supplied total signed J_phi to the interior grid
and solves Δ*ψ = −μ₀ R J_phi with constant F. Positive J_phi and B_phi point
counterclockwise viewed from above.

- `preserve` uses the samples without rescaling and reports their integrated
  signed current.
- `match_total` rescales by the ratio of requested signed plasma current
  to the signed discrete map integral. The requested sign must match the map.
- Optional `pressure_Pa` carries a nonnegative pressure map on the same mesh
  as prescribed metadata. Only J_phi enters this magnetic solve. Stage 1
  thermal profiles supply the separate beam and kinetic calculations.

For example, add the following fields to the PONTE profile case.

```json
{
  "equilibrium": "prescribed_current_2d",
  "equilibrium_input": {
    "r_m": [0.29, 1.01],
    "z_m": [-0.78, 0.78],
    "j_phi_A_m2": [[1000000, 1000000], [1000000, 1000000]],
    "normalization": "match_total",
    "grid_size": 65
  }
}
```

## Outputs and checks

The result includes `equilibrium_diagnostics` with the field source, axis,
signed integrated current, flux and LCFS residuals, plus the mode-specific
normalization or fit details. The operating point uses the resolved current
and F at the axis divided by the input major radius as its scalar reference
field. The signed local vector field comes from the equilibrium provider.

The new solvers assume a single magnetic axis with nested closed surfaces.
Poor resolution or an incompatible current/pressure input can produce missing
surfaces or a failed fixed point. The current quadrature uses interior grid
nodes with weight ΔR ΔZ, so preserved currents and fit targets should be checked
under grid refinement. The LCFS residual measures spline interpolation on the
explicit boundary, where the cut-cell operator imposes the flux value. These
are magnetic-equilibrium checks. Stability and external coil balance require
additional calculations.
