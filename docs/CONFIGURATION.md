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

Native version 1 rejects unsupported schema versions and missing or extra keys. Local session settings are managed separately.

## Importing a HOT-JASS file

In HOT-JASS, use **Save JSON**. In HI-FNS, choose the file with **Load config**. The loader recognizes native version 1 and the flat HOT-JASS rail format automatically. It also recognizes partial HOT-JASS files with a plasma key (`R0`, `a`, `B0`, `Ip`, or `ne0`) and a machine, stopping model, heating power, or NBI beamline key. Review the conversion notes and choose **Load config** in the confirmation to apply the inputs. Cancelling leaves the rail and solved results intact. An accepted import waits for **Run** and marks previous results as stale. Use **Save config** to keep an editable HI-FNS copy.

| HOT-JASS setting | HI-FNS mapping |
|---|---|
| `device_name` | Exact `DANTE` and `SANTE` aliases become PONTE. Exact preset names identify the source preset and keep the values in the file. Other names remain custom, including `DANTE-1`. A missing name gives NEW MACHINE. |
| Plasma and profile inputs | `R0`, `a`, `kappa`, `delta`, `centrepost_r`, `Zeff`, `ne0`, and the profile exponents map to the corresponding rail inputs. Signed `B0` and `Ip` retain their T and MA units. `h_fraction`, `d_fraction`, and `t_fraction` are fractions of one. |
| `nbi1_…`, `nbi2_…` | The two physical beamlines keep their species, MW, keV, percentage energy shares, tangency coordinates and full aperture dimensions in m, vertical tilt in degrees, and co/counter direction relative to Iₚ. The common stopping model is written to both native stopping fields. Each beamline keeps its own manual fraction, including when inactive. |
| Legacy beam size and shares | A legacy `nbiN_diameter` is the 1/e diameter. Multiply it by √2 for each missing aperture dimension. An explicit width or height takes precedence, including a blank that uses zero. Missing energy-share keys take their corresponding 100/0/0% defaults. |
| ECRH and ICRH | Powers stay in MW. Electron and ion shares remain fractions of one. |
| Models | HOT-JASS model labels map to the native identifiers above. Fixed confinement times, `h = H − 1`, q₀, delayed orbit factor, CX parameters, rotation parameters, profile averaging, exchange, COM correction and beam–beam fusion map directly. Prompt orbit losses and alpha heating are enabled as in the HOT-JASS model builder. `f_alpha` controls confined alpha heating. |

For blank cells the importer uses HOT-JASS field defaults. A blank member of a fuel, energy-share, or ICRH group takes the remainder when it is the only blank and another member is positive. Multiple blanks in a group with positive values count as zero. A group with no positive values uses its defaults for the blank members. The legacy missing-key defaults are applied first. Blank fixed times and beam tangency stay unset on the rail. While inactive, the model uses 0.15 s for blank confinement times and the plasma major radius for blank tangency. A blank beam energy remains unset on a powered beam. For a zero-power beam the importer writes the web fallback of 80 keV, which stays editable if the beam is reactivated. Mandatory inputs left blank remain editable draft inputs. JSON `null` is accepted as a blank cell in HI-FNS.

Omitted settings use deterministic HOT-JASS NEW MACHINE defaults. A partial HOT-JASS file can inherit omitted settings from the session receiving it on the web. HI-FNS uses a density scan from 1.0 × 10¹⁹ to 1.5 × 10²⁰ m⁻³ because the web file contains a single central density. The confirmation lists supplied defaults, unset input fields, unsupported settings, and conversions that can change results.

- `taup_over_tauE` and `fast_ion_pressure` are web-only diagnostics and are omitted. Additional unrecognized keys are listed in the confirmation.
- HI-FNS normalizes the H/D/T fractions for **Run** under its existing validation rules. HOT-JASS passes the entered values to the model. A rounded sum can change results.
- HI-FNS applies its own active-field validation. An out-of-range inactive value may stay on the rail while the model uses its default. Reactivating that field requires a valid value. HOT-JASS also requires positive heating and blocks **Start** when a powered beam has tangent R greater than R₀ + a. HI-FNS preserves that aim for its missed-beam calculations, subject to the selected stopping model.

**Save config** writes the native format. HOT-JASS export is outside the scope of this feature.

### Import regression tests

From the HI-FNS checkout, with its virtual environment initialized and Xvfb installed:

```bash
xvfb-run -a -s '-screen 0 1920x1080x24' .venv/bin/python -B -m benchmarks.hot_jass_import \
  --hot-jass ../HOT-Jass_web
```

The test uses the reference checkout’s rail writer, loader, and model builder. It compares all effective model parameters and complete operating points against a real Tk import. If present, it also tests the locally saved `DANTE_config.json`, `ITER_config.json`, `T15_config.json`, and `hot_jass_config.json` files. Use `--samples /path/to/examples` if these files are stored elsewhere.
