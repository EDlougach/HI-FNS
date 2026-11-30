# Machine configuration JSON

Use **Save config** and **Load config** in **Presets**. Version 1 stores editable inputs only. The loader checks the entire document before applying it, then waits for **Run**. An invalid document leaves the current configuration in place.

- [Version 1 JSON Schema](examples/machine-config-v1.schema.json)
- [Unsolved NEW MACHINE draft](examples/new-machine-draft.json)
- [Complete synthetic D/T study configuration](examples/dt-study.json)

## Structure and units

The root requires `type` equal to `"HI-FNS machine configuration"`, integer `schema_version` equal to `1`, a non-empty single-line `machine_name`, and the `units`, `inputs`, and `controls` objects. Optional `original_preset` identifies the source preset and can be null. The inputs have five groups: `plasma`, `models`, `beam0` (NBI-1), `beam1` (NBI-2), and `aux`.

Keep the `units` object exactly as exported. Use m for geometry and beam dimensions, m⁻³ for densities, signed T and MA for field and current, MW for power, keV for beam energy, percentages for beam energy shares, degrees for tilt, s for confinement times, and m/s for rotation velocity. Fuel and heating fractions are dimensionless on a 0–1 scale.

Every input key is present. Use JSON `null` for explicitly blank entries. The draft demonstrates this for required geometry, density, and confinement inputs. Inactive model parameters persist, including blanks. The schema describes structural validity. HI-FNS also checks supplied active values and relationships such as radius ordering and power partition. A structurally valid draft can still require inputs before it can solve.

## Model identifiers

| Control | Version 1 identifiers |
|---|---|
| `confinement` | Matched electron/ion pair drawn from `fixed`, `kaye_nstx_lmode`, `kaye_nstx_hmode`, or `iter98y2` |
| `orbit_model` | `large_aspect`, `st_meanshift`, `st_pitch`, `st_pphi` |
| `cx_model` | `manual_fraction`, `manual_n0`, `penetration` |
| `rotation_model` | `off`, `manual`, `momentum_balance` |
| `beam0_shine_through`, `beam1_shine_through` | `riviere`, `janev_suzuki`, `suzuki`, `manual` |
| Beam direction and switches | `beam0_co_current`, `beam1_co_current`, and the model toggles are JSON booleans. True direction means co-current relative to Iₚ. |

## Compatibility

The common **NBI stopping model** selector writes its chosen code to both
`beam0_shine_through` and `beam1_shine_through`. Version 1 retains both
fields. If a configuration, saved session, or run record has different
values, HI-FNS displays **Mixed (legacy)** and preserves both models,
including for an off beamline. Selecting a common model requires confirmation.
Each beamline keeps its own manual fraction.


PONTE is the current built-in preset identifier. Version 1 accepts legacy `"original_preset": "DANTE"` and saves it as `"PONTE"`. A matching built-in display name is updated along with it. Other machine names, including a custom machine called DANTE with no preset provenance, are preserved.

New run records carry `original_preset` from the solved snapshot, using `null` for a custom machine. Older run records and saved sessions without that field use their exact built-in device name to infer the preset. In those older files an exact DANTE name is treated as the legacy built-in identifier.


**Run record (JSON)** writes the solved model and calculated quantities. It records model magnitudes and direction flags separately and includes effective beam-component powers. Machine configuration retains the editable signed entries and raw shares. **Load run record (JSON)...** accepts supported older HI-FNS run records, supplies defaults for later fields such as direction flags and beam aperture, and recalculates the point. Keep the original file if you need its historical outputs.

Version 1 rejects unknown schema versions and missing or extra keys. Direct HOT-JASS JSON import remains deferred. Local session settings are managed separately by the application.
