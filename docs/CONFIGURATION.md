# Machine configuration JSON

HI-FNS v0.2.0 uses machine configuration schema 1 with hotjass v0.9.0.

Use **Save input config** and **Load input config** in **Presets**. Version 1 stores editable inputs only. The loader checks the entire document before applying it, then waits for **Run**. An invalid document leaves the current configuration in place.

- [Version 1 JSON Schema](examples/machine-config-v1.schema.json)
- [Unsolved NEW MACHINE draft](examples/new-machine-draft.json)
- [Complete synthetic D/T study configuration](examples/dt-study.json)

## Structure and units

The root requires `type` equal to `"HI-FNS machine configuration"`, integer `schema_version` equal to `1`, a non-empty single-line `machine_name`, and the `units`, `inputs`, and `controls` objects. Optional `original_preset` identifies the source preset and can be null. The required input groups are `plasma`, `models`, `beam0` (NBI-1), `beam1` (NBI-2), and `aux`. The optional `rotation` group stores `diffusivity_m2_s`, `pinch_m_s`, and `edge_omega_rad_s`. An omitted group uses 1 m²/s diffusivity, zero pinch, and zero edge angular rotation.

Use `controls.rotation_model = balance_1d_tau` with a positive `inputs.models.tau_phi_over_tauEi` (default 1), or `balance_1d_chi` with positive `inputs.rotation.diffusivity_m2_s`. Both use `inputs.rotation.edge_omega_rad_s` unless slip is active. The Native 1D pinch speed and electric field are inactive in these two modes. HOT-JASS export uses Off with a warning for these desktop models.

The optional boolean `controls.particle_convection` defaults to false. The optional `inputs.momentum` block accepts any subset of the following numeric fields. Missing fields take the listed defaults. With these defaults, both closure modes use pure diffusion. See the [transport equations and limitations](USER_GUIDE.md#1d-momentum-balance).

| Field | Default | Meaning |
|---|---:|---|
| `chi_edge_over_core` | 1 | Positive edge/core ratio at fixed volume mean |
| `pinch_multiplier` | 0 | Nonnegative inward pinch multiplier |
| `pinch_peak_rho` | 0.85 | Volume radius of peak pinch number, strictly between 0.25 and 0.95 |
| `slip_length_m` | 0 | Positive m replaces the prescribed edge speed with a slip law |
| `cx_braking_Nm`, `cx_edge_rate_s` | 0 | Signed thermal braking in N·m or nonnegative edge drag in s⁻¹. At most one can be nonzero |
| `cx_depth_m` | 0.03 | Thermal CX depth in m |
| `recycling` | 0 | Fraction returning inside the boundary, 0 ≤ ℛ < 1 |
| `gas_depth_m`, `return_depth_m` | 0.014 | Gas and return penetration in m |
| `pellet_fraction`, `layer_fraction` | 0 | Fractions in [0, 1] of external non-beam fuel and gross departures respectively |
| `layer_depth_m` | 0.03 | Distributed exit depth in m |

Active depths must be positive. Particle convection uses `diagnostics.particle_balance.confinement_multiplier` times the electron energy time. Native run records store the active model settings under `balance_1d.extensions`. Omission selects pure diffusion. Inactive rail edits are preserved by native input configurations.

For `rotation_model = kinetic`, set `inputs.rotation.edge_er_V_m` in V/m. Negative is inward. Enter 0 for the field-free control. A blank draft needs a field before Run. Circular and fixed-q modes use the entered q0 as the axis pitch parameter. The fixed-current-only option derives the kinetic q0 from the machine current. See [kinetic geometry](rotation/SHAPING.md). Mapped current uses both axis q and edge current. Its solved thermal source uses the enclosed volume mapping. The optional interior Eᵣ array omits the zero axis and the separately entered edge. See [field profiles](rotation/JET_MAPPING.md). It ignores the other transport and edge rotation entries. The optional `inputs.rotation.peaked_fraction` is the weight s of the Section 5 density profile in n₀/nA = 1 − s + s(1 − ρ²)². It accepts 0 through 1. An omitted value defaults to 0 for existing configurations. The optional `controls.kinetic_source` defaults to `analytic`. For the four other choices, turn on `controls.profile_averaging`. They use axis values for quantities held constant. The analytic share can remain on the rail but is inactive. A run record stores the effective `edge_er_V_m`, `peaked_fraction`, `source_mode` and `geometry_mode` inside `kinetic_rotation`. Older records default to the analytic source and circular geometry when the respective keys are missing. See [variable ion temperature](rotation/TEMPERATURE_GRADIENT.md). HOT-JASS export uses Off with a warning. See [Kinetic rotation](rotation/KINETIC.md).

For `rotation_model = manual`, `inputs.models.manual_v_phi_m_s` is the signed thermal fuel mass-weighted mean in m/s. Existing files keep their numerical input. The local velocity follows the ion temperature profile and is reconstructed at run time.

Keep the `units` object exactly as exported. Use m for geometry and beam dimensions, m⁻³ for densities, signed T and MA for field and current, MW for power, keV for beam energy, percentages for beam energy shares, degrees for tilt, s for confinement times, and m/s for rotation velocity. Fuel and heating fractions are dimensionless on a 0–1 scale.

The exporter writes complete groups when present. Use JSON `null` for explicitly blank entries. The draft demonstrates this for required geometry, density, and confinement inputs. Inactive model parameters persist, including blanks. The schema describes structural validity. HI-FNS also checks supplied active values and relationships such as radius ordering and power partition. A structurally valid draft can still require inputs before it can solve.

## Model identifiers

| Control | Version 1 identifiers |
|---|---|
| `confinement` | Matched electron/ion pair drawn from `fixed`, `kaye_nstx_lmode`, `kaye_nstx_hmode`, or `iter98y2` |
| `orbit_model` | `large_aspect`, `st_meanshift`, `st_pitch`, `st_pphi` |
| `cx_model` | `manual_fraction`, `manual_n0`, `penetration` |
| `kinetic_geometry` | `circular` (default), `fixed_q`, `fixed_current`, `mapped_current` |
| `kinetic_er_interior_V_m` | Optional list of up to 4095 signed V/m values, equally spaced in r/a. Empty gives linear Eᵣ. |
| `kinetic_source` | `analytic` (default), `uniform`, `density`, `temperature`, `profiles` |
| `rotation_model` | `off`, `manual`, `momentum_balance`, `balance_1d_tau`, `balance_1d_chi`, `kinetic`, `native_1d`, `parra_intrinsic`, `native_1d_parra` |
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


**Save run record (JSON)** writes the solved model and calculated quantities. It records model magnitudes and direction flags separately and includes effective beam-component powers. Machine configuration retains the editable signed entries and raw shares. **Load and rerun record (JSON)…** accepts supported older HI-FNS run records, supplies defaults for later fields such as direction flags and beam aperture, and recalculates the point. Keep the original file if you need its historical outputs.

Native version 1 rejects unsupported schema versions and missing or extra keys. Local session settings are managed separately.

## Importing a HOT-JASS file

In HOT-JASS, use **Save JSON**. In HI-FNS, choose the file with **Load input config**. The loader recognizes native version 1 and the flat HOT-JASS rail format automatically. It also recognizes partial HOT-JASS files with a plasma key (`R0`, `a`, `B0`, `Ip`, or `ne0`) and a machine, stopping model, heating power, or NBI beamline key. Review the conversion notes and choose **Load config** in the confirmation to apply the inputs. Cancelling leaves the rail and solved results intact. An accepted import waits for **Run** and marks previous results as stale. Use **Save input config** to keep an editable HI-FNS copy.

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

- The HOT-JASS adapter maps `fast_ion_pressure` to the HI-FNS angular setting and uses the HI-FNS particle diagnostic defaults on import. Additional unrecognized keys are listed in the confirmation.
- HI-FNS normalizes the H/D/T fractions for **Run** under its existing validation rules. HOT-JASS passes the entered values to the model. A rounded sum can change results.
- HI-FNS applies its own active-field validation. An out-of-range inactive value may stay on the rail while the model uses its default. Reactivating that field requires a valid value. HOT-JASS also requires positive heating and blocks **Start** when a powered beam has tangent R greater than R₀ + a. HI-FNS preserves that aim for its missed-beam calculations, subject to the selected stopping model.

## Exporting to HOT-JASS

In **Save input config**, select **HOT-JASS JSON** in the file type list. **HI-FNS JSON** is the default each time. Choose a destination and review the conversion notes before pressing **Save config** in the confirmation. Open the exported file with **Read JSON** in HOT-JASS. The export captures the editable rail, including unsolved drafts and supported inactive values. Saving leaves the rail and any solved snapshot available as before and does not start a calculation.

The file uses the flat HOT-JASS rail format and the units and model labels in the table above. It records the machine name and both beamlines. Blank table cells use the empty string. Web sliders require numeric values, so a blank slider uses the HI-FNS model default and the review lists that substitution. HOT-JASS interprets blank cells using its own defaults and **Start** checks. For example, an inactive beam with blank energy uses 80 keV on the web. If a resulting web default differs from the HI-FNS staged model, the review reports it.

| Setting | Conversion or limitation |
|---|---|
| Density scan and preset provenance | HOT-JASS stores central density and machine name. Custom scan bounds and the separate `original_preset` identifier are omitted. A return import uses the generic HI-FNS scan bounds and can infer provenance from an exact preset name. HOT-JASS resolves exact `DANTE` and `SANTE` names to PONTE, even if they were custom in HI-FNS. |
| Mixed stopping or disabled prompt orbit loss | HOT-JASS export is unavailable. The web has one shared stopping model and always enables prompt orbit losses. Use **HI-FNS JSON** to preserve either configuration. |
| Alpha heating off | After explicit confirmation, HOT-JASS receives `f_alpha=0` with its alpha model enabled. This gave identical operating-point outputs in regression tests with nonzero D–T fusion. The switch and the stored inactive fraction are lost on the return trip. |
| H/D/T composition | Complete fuel shares use the effective HI-FNS normalized values. The review shows any change from the editable shares. HOT-JASS uses the file values directly. HI-FNS can normalize again on return, with possible floating-point roundoff. Incomplete shares remain blank where unset and may receive web defaults. |
| Diagnostics | The export maps the selected fast-ion angular setting to HOT-JASS pressure and sets `taup_over_tauE=2`. Custom HI-FNS particle balance settings are omitted with a notice. Use native JSON to preserve them. |
| Other inactive values and draft limits | Editable numbers are carried across where the web format supports them. The review identifies inactive values for which HI-FNS used a model fallback and any beam tangency beyond R₀ + a that blocks web **Start**. Other HOT-JASS input limits still apply. The web confinement enhancement slider cannot store an inactive value outside −0.5 to 1.5. |

An export can preserve the operating-point solution while losing some information needed to reconstruct the HI-FNS rail. Use native JSON for lossless HI-FNS configuration backups.

### JSON interoperability regression tests

From the HI-FNS checkout, with its virtual environment initialized and Xvfb installed:

```bash
xvfb-run -a -s '-screen 0 1920x1080x24' .venv/bin/python -B -m benchmarks.hot_jass_import \
  --hot-jass ../HOT-Jass_web
```

The tests use the reference checkout’s rail writer, loader, and model builder. They compare effective model parameters and complete operating points through the real Tk import and export paths, including HI-FNS → HOT-JASS → HI-FNS round trips. Use `--case import` or `--case export` to run a single direction. If present, it also tests the locally saved `DANTE_config.json`, `ITER_config.json`, `T15_config.json`, and `hot_jass_config.json` files. Use `--samples /path/to/examples` if these files are stored elsewhere.

## Particle balance settings

Native schema 1 accepts the optional block below. Omission selects the defaults of 2.0 and 273.15 K. The application writes the block for non-default settings in both machine configurations and solved run records. Older HI-FNS schema-1 readers may reject the optional block; files saved with the defaults keep the original layout.

```json
{
  "diagnostics": {
    "particle_balance": {
      "confinement_multiplier": 4.5,
      "gas_temperature_K": 310.0
    }
  }
}
```

## Fast-ion diagnostic setting

Native schema 1 accepts an optional `diagnostics.fast_ion_moments` object alongside `diagnostics.particle_balance`. Its `angular_model` is one of `birth_pitch_scattering` (default), `isotropic` or `parallel_only`. Omission selects the default. Non-default values are saved in native machine configurations and solved run records. Older readers may reject the additional block. The HOT-JASS converter retains its existing pressure defaults and reports omitted custom HI-FNS settings.

```json
{
  "diagnostics": {
    "fast_ion_moments": {"angular_model": "isotropic"}
  }
}
```
