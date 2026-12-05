# Stage 3 thermal backgrounds and feedback

The version 1 profile case can carry a prescribed 2D thermal background and
return the information for the next fixed-boundary iteration. Install the
BeamPlasma commit pinned in `requirements.txt` to use the Stage 3 API.

```sh
python -m profile_case \
  benchmarks/examples/ponte-background-case-v1.json /tmp/ponte-feedback.json

python -m benchmarks.stage3_roundtrip \
  benchmarks/examples/ponte-background-case-v1.json

python -m unittest benchmarks.feedback_acceptance
```

## Input

Choose a BeamPlasma equilibrium and `thermal_mode: "prescribed"`. Replace
`profiles` with `background` in the input. Each thermal map has shape
`[len(z_m), len(r_m)]`. The two axes must be strictly increasing and cover
the LCFS bounding box. A valid sample is finite and nonnegative. The optional
`valid` boolean mask uses the same shape. An invalid node may be null. All
bilinear stencils used for ray samples or the radial projection must have
valid contributing nodes. In particular, keep the bounding cells available
even when some of their corners are outside the LCFS.

```json
{
  "axis_order": ["Z", "R"],
  "sample_location": "nodes",
  "units": {"R":"m", "Z":"m", "ne":"m^-3", "Te":"keV", "Ti":"keV"},
  "r_m": [0.29, 1.01],
  "z_m": [-0.78, 0.78],
  "ne": [[5e19, 6e19], [7e19, 9e19]],
  "Te": [[2, 3], [3, 5]],
  "Ti": [[1, 2], [2, 3]]
}
```

The ray solver evaluates local density and temperature at segment midpoints.
Suzuki and Janev use those values in their existing stopping fits. Riviere
uses local density and its energy-dependent cross section. Manual capture
uses the traced radial shape and the specified total capture. Toroidal
variation is outside this axisymmetric model.

The reduced slowing-down, CX, fusion, and current calculations use radial
profiles reconstructed from toroidal-volume-weighted shell means. For the
bootstrap calculation, the 2D case uses gradients of the projected profiles.
Projection uses midpoint cells with volume proportional to (2\pi R\,dR\,dZ),
grouped by the resolved equilibrium's trace label. The exported weights sum to
one in each shell. The radial interpolation uses the actual axis value, shell
means at volume-radius midpoints, and the outermost shell mean at the edge.
Projection smooths poloidal variation in these reduced calculations. The
stopping calculation along the ray retains that variation.

## Result

A 2D background automatically requests feedback. A case using the existing
`profiles` object can opt in with `feedback: true` and a BeamPlasma
equilibrium. The usual scientific quantities are present in both cases.
The `feedback` object has its own schema version.

| Object | Contents |
|---|---|
| `field` | Signed ψ [Wb/rad] and (B_R, B_\phi, B_Z) [T] on the provider's R–Z grid. Analytical Miller is sampled on a declared rectangular grid. Includes the magnetic axis, LCFS polygon, mask, and radial labels. Samples outside the field mask are null. |
| `shells` | Native trace edges, their corresponding volume-radius edges, shell volumes and poloidal areas. |
| `projection` | Midpoint grid, active flattened indices in row-major [Z,R] order, shell index and mean weight per active point, sampled shell quadrature volumes, shell means and reduced profiles. Null for 1D inputs. |
| `beam_shells` | Per energy component raw traced births, raw and post-prompt births rescaled to the solver's capture ledger, and the CX loss fraction. The birth arrays are integrated particles per second per shell. Traced injected, transmitted, and intercepted powers support an independent closure check. |
| `radial_sources` | Post-prompt and post-CX confined births, thermalizing births after delayed loss, and separate electron and ion heating densities. The exported nodal volume weights reproduce the confined birth power and heating totals. Heating shapes are reconstructed from the confined births and channel shares, then normalized to the solved channel powers. |
| `pressure` | Reconstructed radial thermal and scalar fast-ion pressure, plus total scalar pressure on the field grid. The fast-ion term uses the reduced pressure closure and mean fast-ion energy. |
| `current` | Native NBCD and bootstrap integration grids with enclosed poloidal areas. The reconstructed R–Z map gives signed NBCD, bootstrap and their sum. Its exported area quadrature closes against the native totals. |

Pressure and current maps use the field grid and zero fill outside the LCFS.
These are flux-surface reconstructions. The current map includes a uniform
in-plasma correction to close each channel's area integral. The native
current profiles use the co-current frame. The R–Z maps use positive
counterclockwise current viewed from above, as required by the Stage 2 current
input.

The round-trip example reads the serialized result, reuses the reconstructed
noninductive current shape and pressure map, and runs a second case with the
same LCFS and prescribed total current. The example uses Stage 2
`match_total` as a constraint. It demonstrates data exchange only. The
external workflow owns current relaxation, pressure updates, and convergence.

For an infeasible point, equilibrium fields and upstream beam ledgers can
still be exported. Heating, pressure, and current feedback require a feasible
point.
