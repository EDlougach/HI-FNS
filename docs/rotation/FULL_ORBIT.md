# Rotation R3 full-orbit torque comparison

R3 compares a NUBEAM torque reference with one or more full-orbit torque exports. It sends both sources through the same steady R1 solver, with the equilibrium, thermal profiles, diffusivity, pinch and edge rotation held fixed. This measures the effect of changing the fast-ion torque source.

## Prepare and compare a reference

Use the [R2 importer](NUBEAM.md) with one sample time to produce a steady reference and, if available, its NUBEAM channel audit. Run the following separately for the co and counter cases.

```sh
python3 -m rotation_orbit_compare prepare mast-8322-nubeam-case.json mast-8322-request.json
python3 -m rotation_orbit_compare compare mast-8322-nubeam-case.json mast-8322-full-orbit.json mast-8322-comparison.json --nubeam-audit mast-8322-nubeam-audit.json
```

The request carries the exact reference-case digest, equilibrium and beam IDs, sample time, output grid, thermal profiles and beam powers. Provide the external modeller with the actual EFIT or other equilibrium file, wall and limiter geometry, beam source or marker births, signed field and current, thermal background and neutral model. The digest binds the result to the HI-FNS case. Check the external inputs alongside it.

LOCUST and ASCOT5 run externally. Export the thermal torque tallies from the full-orbit backend into the JSON contract below. LOCUST provides collisional and J×B torque profiles. For ASCOT5, use a workflow whose collisional and return-current torque tally has been checked against a published benchmark. Specify how the end-of-orbit momentum transferred at thermalization is included. Wall-hit momentum and prompt-loss power are separate diagnostics. [LOCUST verification and validation](https://scientific-publications.ukaea.uk/papers/verification-and-validation-of-the-high-performance-lorentz-orbit-code-for-use-in-stellarators-and-tokamaks-locust/) · [ASCOT torque methods](https://escholarship.org/content/qt2q70q8mh/qt2q70q8mh.pdf)

## Full-orbit export

The export has format `hi-fns-full-orbit-torque` and schema version 1. Copy `reference_sha256` from the generated request. Identify `backend` as `LOCUST` or `ASCOT5`, provide `backend_version`, and set `orbit_mode` to `full_orbit`. Use the export's native torque sign and give `sign_to_co_current` as +1 or −1. Record your code inputs in the `setup` object with fields `equilibrium_input`, `wall_model`, `birth_source`, `collision_model` and `prompt_loss_definition`. Include the charge-exchange and neutral background assumptions in the collision description.

For each entry in `levels`, provide `id`, `max_orbit_step_s`, normalized poloidal-flux `psi_n_edges` covering the axis to the LCFS, and `replicates`. List the nominal level first. Each replicate has an independent `seed`, a `marker_count`, and `beam_sources` keyed by the exact source IDs in the request. Each source supplies:

- `injected_power_MW` matching the NUBEAM reference and `prompt_loss_power_MW` using the declared prompt-loss criterion.
- `collisional` and `return_current`, as signed thermal-plasma torque in **N·m per native shell**, already integrated over shell volume.
- `thermalization` when `thermalization_accounting` is `separate`. Set accounting to `included_in_collisional` and supply only the first two channels when the collision tally includes thermalization.

Optional `reference_prompt_loss_power_MW` maps reference beam source IDs to a comparable prompt-loss power. Document its origin in `reference_prompt_loss_source`. TRANSP's prompt-loss **particle fraction** and its **total orbit-loss power** are distinct quantities. Supply a matched prompt power for direct comparison. If it is unavailable, the report gives the full-orbit prompt power and leaves the reference difference unset. [TRANSP output dictionary](https://transp.pppl.gov/nml/transp_output.html)

The audit is optional. When supplied, it provides the matched NUBEAM channel profiles and the report gives shellwise differences per channel. If full-orbit thermalization is included in collisions, the comparator combines the corresponding two NUBEAM channels. Without an audit, the report still compares the total torque, cumulative torque and rotation.

## Interpret the results

The report preserves the shellwise sign during radial remapping and reports the integral residual for each channel. It gives seed means and standard errors on the cumulative torque and the predicted rotation. It sums beam and shell contributions per seed before estimating uncertainty, so correlations near torque cancellation are included. With one seed, the statistical standard error is unset. NUBEAM torque is held fixed in this uncertainty calculation.

Use smaller orbit time steps, finer radial bins and larger marker ensembles to check convergence. Compare each new level to the nominal result in the report. Choose changes one at a time when identifying the cause of an offset. Judge whether the observed changes and the full-orbit seed error are small enough for the beam-split decision. Each level includes a `substituted_mean_case` that can be saved as a standalone R1 case.

## MAST benchmark and current status

| MAST case | Published reference |
|---|---|
| #8505, co-injection | 1.8 MW injected, 1.66 MW absorbed, 0.01 MW J×B heating |
| #8322, counter-injection | 2.6 MW injected, 0.91 MW absorbed, 0.16 MW J×B heating |

These values are the power summary from Table I. Fig. 2 gives the J×B **torque density** versus normalized poloidal flux. Use the actual geometry and raw torque tallies to compare cumulative torque and prompt losses. The published runs used somewhat different equilibrium reconstructions, so use common reconstruction and source inputs for the code-to-code comparison where possible. [Helander, Akers and Eriksson, Table I and Fig. 2](https://doi.org/10.1063/1.2121287)

The historical wall, equilibrium, beam births and backend torque outputs for these two shots are still needed for a numerical replay. The delivered tests exercise exchange and comparison with synthetic co/counter torque, known seed covariance, and a timestep and radial-bin refinement. To generate the exact example export and report locally:

```sh
python3 -m unittest benchmarks.rotation_r3_acceptance
python3 - <<'PY'
import json
from pathlib import Path

from benchmarks.rotation_r3_acceptance import synthetic_pair

reference, export = synthetic_pair()
Path("synthetic-orbit-reference.json").write_text(json.dumps(reference, indent=2) + "\n")
Path("synthetic-full-orbit.json").write_text(json.dumps(export, indent=2) + "\n")
PY
python3 -m rotation_orbit_compare compare synthetic-orbit-reference.json synthetic-full-orbit.json synthetic-orbit-comparison.json
```
