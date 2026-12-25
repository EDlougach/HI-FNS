"""Exchange HOT-JASS web rail JSON with native HI-FNS inputs."""

import math


SCAN_BOUNDS = (1.0e19, 1.5e20)

# HOT-JASS field names, native rail field names, and blank-cell defaults.
# None preserves a required but unset input in the resulting draft.
PLASMA = {
    "R0": ("major_radius", None), "a": ("minor_radius", None),
    "kappa": ("elongation", 1.0), "delta": ("triangularity", 0.0),
    "Zeff": ("effective_charge", 1.0), "B0": ("toroidal_field", None),
    "Ip": ("plasma_current_MA", None), "ne0": ("central_density", None),
    "centrepost_r": ("centrepost_radius", -1.0),
    "density_peaking": ("density_peaking", 1.0), "temp_peaking": ("temp_peaking", 1.0),
    "temp_peaking_i": ("temp_peaking_i", -1.0), "q0": ("q0", 1.0),
    "tauE_enhancement": ("tauE_enhancement", 0.0), "delayed_loss_factor": ("delayed_loss_factor", 0.0),
}
AUX = {
    "ecrh_power": ("p_ecrh_MW", 0.0), "ecrh_fe": ("ecrh_f_e", 1.0),
    "icrh_power": ("p_icrh_MW", 0.0),
}
MODELS = {
    "f_alpha": 0.0, "cx_loss_fraction": 0.0, "cx_n0_over_ne": 0.0, "cx_n0_lcfs_over_ne": 0.0,
    "manual_v_phi_m_s": 0.0, "tau_phi_over_tauEi": 1.0,
}
BEAM = {
    "power": ("power_MW", 0.0), "tangent_z": ("tangent_Z_m", 0.0),
    "manual_shine_frac": ("manual_shine_through_fraction", 0.0),
    "vertical_angle": ("vertical_angle_deg", 0.0),
}
APERTURE_FIELDS = {"width": "beam_width_m", "height": "beam_height_m"}
FUEL_FIELDS = {"h_fraction": "hydrogen_fraction", "d_fraction": "deuterium_fraction",
               "t_fraction": "tritium_fraction"}
ENERGY_SHARES = ("frac_full", "frac_half", "frac_third")
ICRH_SHARES = {"icrh_fe": "icrh_f_e", "icrh_fi": "icrh_f_i"}
WEB_SLIDERS = {"tauE_enhancement", "delayed_loss_factor", "f_alpha"}
BOOLEANS = {
    "equipartition": ("enable_equipartition", False), "profile_averaging": ("profile_averaging", True),
    "cm_energy_correction": ("cm_energy_correction", False), "enable_beam_beam": ("enable_beam_beam", False),
    "nbi1_co_current": ("beam0_co_current", True), "nbi2_co_current": ("beam1_co_current", True),
}
SELECTORS = {
    "confinement": ("confinement", "Fixed tauE (input)"),
    "orbit_model": ("orbit_model", "Large-aspect (q* rho_Li)"),
    "cx_model": ("cx_model", "Manual fraction"), "rotation_model": ("rotation_model", "Off"),
    "shine_through_model": ("beam0_shine_through", "Manual"),
}


def is_hot_jass_config(document):
    """Recognize a flat HOT-JASS input file, including identifiable partial rails."""
    return (isinstance(document, dict)
            and not document.keys() & {"type", "schema_version", "inputs", "controls", "units"}
            and bool(document.keys() & {"R0", "a", "B0", "Ip", "ne0"})
            and (bool(document.keys() & {"device_name", "shine_through_model", "ecrh_power", "icrh_power"})
                 or any(key.startswith(("nbi1_", "nbi2_")) for key in document)))


def _blank_share_defaults(values, fallbacks, total):
    """Resolve empty HOT-JASS share cells from the original group."""
    if not any(value is not None and value > 0.0 for value in values):
        return fallbacks
    if values.count(None) == 1:
        remainder = max(total - sum(value for value in values if value is not None), 0.0)
        return (remainder,) * len(values)
    return (0.0,) * len(values)


WEB_PRESSURE_MODELS = {
    "Birth pitch + scattering": "birth_pitch_scattering",
    "Isotropic": "isotropic",
    "Anisotropic (parallel)": "parallel_only",
}


def convert_hot_jass_config(source, *, config_type, schema_version, units, control_codes, presets):
    """Return a native document and import notes. The native loader validates it."""
    defaults, inactive_blanks = {}, {}
    blanks, nulls, notes, recognized = [], [], [], set()

    def read(key, fallback=None):
        recognized.add(key)
        value = source.get(key)
        if value is None or isinstance(value, str) and not value.strip():
            if key in source and value is None:
                nulls.append(key)
            if fallback is not None:
                defaults[key] = fallback
            return fallback
        return value

    def numeric(key, value):
        if type(value) not in (int, float, str):
            raise ValueError(f"HOT-JASS {key} must be a finite number or blank")
        try:
            value = float(value)
        except (ValueError, OverflowError) as exc:
            raise ValueError(f"HOT-JASS {key} must be a finite number or blank") from exc
        if not math.isfinite(value):
            raise ValueError(f"HOT-JASS {key} must be a finite number or blank")
        return value

    def number(key, fallback, *, inactive_default=None):
        value = read(key, fallback)
        if value is None:
            if inactive_default is None:
                blanks.append(key)
            else:
                inactive_blanks[key] = inactive_default
            return None
        return numeric(key, value)

    def field_values(mapping, prefix=""):
        return {target: number(prefix + key, fallback) for key, (target, fallback) in mapping.items()}

    def shares(keys, fallbacks, total, *, missing=None):
        # The web loader fills *missing* legacy keys before resolving the
        # whole group's blanks against the same original values.
        values = [read(key, (missing or {}).get(key) if key not in source else None) for key in keys]
        numbers = [None if value is None else numeric(key, value) for key, value in zip(keys, values)]
        for key, value, fallback in zip(keys, numbers, _blank_share_defaults(numbers, fallbacks, total)):
            if value is None:
                defaults[key] = fallback
        return [defaults[key] if value is None else value for key, value in zip(keys, numbers)]

    original_name = read("device_name", "NEW MACHINE")
    if not isinstance(original_name, str) or any(c in original_name for c in "\r\n"):
        raise ValueError("HOT-JASS device_name must be a single line of text")
    name = original_name.strip()
    if original_name in ("DANTE", "SANTE"):
        notes.append(f"Legacy machine name {name} maps to PONTE.")
        name = "PONTE"
    controls = {"alpha_heating": True, "enable_orbit_loss": True}
    for key, (target, fallback) in SELECTORS.items():
        value = read(key, fallback)
        codes = control_codes[target]
        if isinstance(value, str) and value in codes:
            value = codes[value]
        elif not any(value == (list(code) if isinstance(code, tuple) else code) for code in codes.values()):
            raise ValueError(f"Unsupported HOT-JASS {key}: {value!r}")
        controls[target] = list(value) if isinstance(value, tuple) else value
    controls["beam1_shine_through"] = controls["beam0_shine_through"]
    for key, (target, fallback) in BOOLEANS.items():
        value = read(key, fallback)
        if type(value) is not bool:
            raise ValueError(f"HOT-JASS {key} must be true or false")
        controls[target] = value

    plasma = field_values(PLASMA)
    fuel = shares(FUEL_FIELDS, (0.0, 1.0, 0.0), 1.0,
                  missing={"h_fraction": 0.0})
    plasma.update(zip(FUEL_FIELDS.values(), fuel))
    fuel_total = sum(fuel)
    if fuel_total > 0.0 and fuel_total != 1.0:
        notes.append(f"H/D/T sum is {fuel_total:.17g}. HI-FNS normalizes these fractions for Run. "
                     "HOT-JASS passes the entered fractions to the model, so results can differ.")
    plasma["n_e_min"], plasma["n_e_max"] = SCAN_BOUNDS
    for key, mode in zip(("tauE_e", "tauE_i"), controls["confinement"]):
        plasma[key] = number(key, None, inactive_default=None if mode == "fixed" else "0.15 s")
    aux = field_values(AUX)
    aux.update(zip(ICRH_SHARES.values(), shares(ICRH_SHARES, (0.5, 0.5), 1.0)))
    inputs = {"plasma": plasma, "aux": aux, "models": {key: number(key, fallback) for key, fallback in MODELS.items()}}

    for index in (0, 1):
        prefix = f"nbi{index + 1}_"
        beam = field_values(BEAM, prefix)
        species = read(prefix + "species", "D")
        if not isinstance(species, str) or species.strip().upper() not in ("H", "D", "T"):
            raise ValueError(f"HOT-JASS {prefix}species must be H, D or T")
        beam["species"] = species.strip().upper()
        off = beam["power_MW"] == 0.0
        beam["beam_energy_keV"] = number(prefix + "energy", 80.0 if off else None)
        beam["tangent_R_m"] = number(prefix + "tangent_r", None, inactive_default="R0" if off else None)
        keys = tuple(prefix + field for field in ENERGY_SHARES)
        mono = (100.0, 0.0, 0.0)
        beam.update(zip(ENERGY_SHARES,
                        shares(keys, mono, 100.0, missing=dict(zip(keys, mono)))))
        diameter_key = prefix + "diameter"
        recognized.add(diameter_key)
        converted = []
        for dim, field in APERTURE_FIELDS.items():
            key = prefix + dim
            if diameter_key in source and key not in source:
                beam[field] = math.sqrt(2.0) * numeric(diameter_key, source[diameter_key])
                recognized.add(key)
                converted.append(dim)
            else:
                beam[field] = number(key, 0.0)
        if converted:
            notes.append(f"{diameter_key} converted to aperture {' and '.join(converted)} using √2 × diameter.")
        elif diameter_key in source:
            notes.append(f"{diameter_key} is superseded by explicit width and height.")
        inputs[f"beam{index}"] = beam

    notes.append("HI-FNS scan bounds supplied: 1e19–1.5e20 m⁻³. "
                 "Prompt orbit losses and alpha heating use the HOT-JASS enabled defaults (α confinement uses f_alpha).")
    pressure = read("fast_ion_pressure", "Birth pitch + scattering")
    if not isinstance(pressure, str) or pressure not in WEB_PRESSURE_MODELS:
        raise ValueError(f"Unknown HOT-JASS fast_ion_pressure: {pressure!r}.")
    particle_time = read("taup_over_tauE", 2.0)
    for key in ("fast_ion_pressure", "taup_over_tauE"):
        defaults.pop(key, None)
    notes.append(f"HOT-JASS fast_ion_pressure={pressure!r} maps to the HI-FNS fast-ion angular setting.")
    notes.append(f"HOT-JASS particle diagnostic setting omitted: taup_over_tauE={particle_time!r}.")
    unknown = source.keys() - recognized
    if unknown:
        notes.append("Unrecognized settings omitted: " + ", ".join(sorted(unknown)) + ".")
    if nulls:
        notes.append("JSON null treated as a blank cell: " + ", ".join(nulls) + ".")
    if blanks:
        notes.append("Draft inputs left unset: " + ", ".join(blanks) + ".")
    if inactive_blanks:
        fallbacks = ", ".join(f"{key} → {fallback}" for key, fallback in inactive_blanks.items())
        notes.append("Inactive entries left blank on the rail, with model fallbacks: " + fallbacks + ".")
    if not any(group[key] > 0 for group, key in ((inputs["beam0"], "power_MW"), (inputs["beam1"], "power_MW"),
                                                 (aux, "p_ecrh_MW"), (aux, "p_icrh_MW"))):
        notes.append("All heating sources are off. HOT-JASS requires positive heating to start.")
    if defaults:
        applied = ", ".join(f"{key}={value if isinstance(value, str) else repr(value)}"
                            for key, value in defaults.items())
        notes.append("Missing or blank values supplied: " + applied + ".")
    document = {"type": config_type, "schema_version": schema_version, "units": units,
                "machine_name": name, "inputs": inputs, "controls": controls}
    angular_model = WEB_PRESSURE_MODELS[pressure]
    if angular_model != "birth_pitch_scattering":
        document["diagnostics"] = {"fast_ion_moments": {"angular_model": angular_model}}
    if name in presets and (original_name == name or original_name in ("DANTE", "SANTE")):
        document["original_preset"] = name
    return document, notes


def export_hot_jass_config(source, *, labels, model, inactive_fallbacks=()):
    """Translate validated schema-1 rail values with the staged HI-FNS defaults."""
    inputs, controls = source["inputs"], source["controls"]
    if controls["beam0_shine_through"] != controls["beam1_shine_through"]:
        raise ValueError("HOT-JASS supports one stopping model for both beams. Save Mixed (legacy) in HI-FNS JSON.")
    if not controls["enable_orbit_loss"]:
        raise ValueError("HOT-JASS always enables prompt orbit losses. Save this configuration in HI-FNS JSON.")

    plasma = inputs["plasma"]
    notes = [
        f"Density scan bounds omitted (min {plasma['n_e_min']!r}, max {plasma['n_e_max']!r} m⁻³). "
        "HOT-JASS stores the central density only.",
        f"Preset provenance omitted ({source.get('original_preset') or 'none'}). HOT-JASS recognizes presets by name.",
        "HOT-JASS particle diagnostics use taup_over_tauE=2.",
    ]
    if controls.get("equilibrium", "reduced_0.5D") != "reduced_0.5D":
        notes.append("HOT-JASS uses Reduced 0.5D. Save HI-FNS JSON to preserve the equilibrium selection.")
    diagnostics = source.get("diagnostics", {})
    if "particle_balance" in diagnostics:
        notes.append("HI-FNS particle balance settings omitted: use HI-FNS JSON to preserve them.")
    angular_model = diagnostics.get("fast_ion_moments", {}).get("angular_model", "birth_pitch_scattering")
    pressure = next(label for label, code in WEB_PRESSURE_MODELS.items() if code == angular_model)
    notes.append(f"Fast-ion pressure exported as {pressure}.")
    name = source["machine_name"]
    if name in ("DANTE", "SANTE"):
        notes.append(f"HOT-JASS treats the name {name} as a PONTE alias.")
    elif source.get("original_preset") != name and name in ("PONTE", "ITER", "JET", "ST40", "T-15MD", "TCV", "MAST-U", "NSTX-U"):
        notes.append(f"HOT-JASS recognizes {name} as a preset, including for custom inputs using that name.")

    web = {"device_name": name, "taup_over_tauE": 2.0, "fast_ion_pressure": pressure}
    for key, (field, _) in SELECTORS.items():
        web[key] = labels[field]
    if controls["rotation_model"] in ("balance_1d_tau", "balance_1d_chi", "native_1d", "parra_intrinsic", "native_1d_parra", "kinetic"):
        web["rotation_model"] = "Off"
        notes.append(f"{labels['rotation_model']} rotation is supported in HI-FNS JSON. This HOT-JASS export uses Off.")
    for key, (field, _) in BOOLEANS.items():
        web[key] = controls[field]

    def write(key, raw, *, fallback=None, effective=None):
        if raw is not None:
            web[key] = raw
        elif key in WEB_SLIDERS:
            web[key] = effective
            notes.append(f"{key} was blank. HOT-JASS needs a numeric slider value, so the file uses {effective:g}.")
        else:
            web[key] = ""
            if fallback is not None and fallback != effective:
                blank_differences.append(f"{key} (HI-FNS {effective!r}, HOT-JASS {fallback!r})")

    def fields(mapping, values, params, prefix=""):
        for key, (field, fallback) in mapping.items():
            write(prefix + key, values[field], fallback=fallback, effective=getattr(params, field, None))

    def shares(keys, values, effective, defaults, total):
        fallbacks = _blank_share_defaults(values, defaults, total)
        web_values = [fallback if raw is None else raw for raw, fallback in zip(values, fallbacks)]
        if None in values and web_values != effective:
            blank_differences.append(f"{'/'.join(keys)} (HI-FNS {effective!r}, HOT-JASS {web_values!r})")
        for key, raw in zip(keys, values):
            write(key, raw)

    blank_differences = []
    fields(PLASMA, plasma, model.plasma)
    fields(AUX, inputs["aux"], model.plasma)
    fields({key: (key, fallback) for key, fallback in MODELS.items()
            if key != "f_alpha" or controls["alpha_heating"]}, inputs["models"], model.plasma)
    for key in ("tauE_e", "tauE_i"):
        write(key, plasma[key])
    shares(ICRH_SHARES, [inputs["aux"][field] for field in ICRH_SHARES.values()],
           [getattr(model.plasma, field) for field in ICRH_SHARES.values()], (0.5, 0.5), 1.0)

    raw_fuel = [plasma[field] for field in FUEL_FIELDS.values()]
    effective_fuel = [getattr(model.plasma, field) for field in FUEL_FIELDS.values()]
    if None not in raw_fuel:
        web.update(zip(FUEL_FIELDS, effective_fuel))
        if raw_fuel != effective_fuel:
            notes.append(f"H/D/T exported using the HI-FNS effective normalized fractions {effective_fuel!r} "
                         f"from rail values {raw_fuel!r}. HOT-JASS uses the file fractions as entered.")
    else:
        shares(FUEL_FIELDS, raw_fuel, effective_fuel, (0.0, 1.0, 0.0), 1.0)
        notes.append("H/D/T is incomplete in HI-FNS. HOT-JASS can fill its blank share fields from group defaults.")

    if not controls["alpha_heating"]:
        web["f_alpha"] = 0.0
        notes.append("Alpha heating is off in HI-FNS. HOT-JASS keeps its alpha model enabled with f_alpha=0, "
                     f"which gives zero self-heating. The HI-FNS switch and stored fraction "
                     f"{inputs['models']['f_alpha']!r} cannot be restored from this file.")

    for index, params in enumerate(model.beams):
        group = inputs[f"beam{index}"]
        prefix = f"nbi{index + 1}_"
        fields(BEAM, group, params, prefix)
        fields({key: (field, 0.0) for key, field in APERTURE_FIELDS.items()}, group, params, prefix)
        write(prefix + "species", group["species"], fallback="D", effective=params.species)
        write(prefix + "energy", group["beam_energy_keV"],
              fallback=80.0 if params.power_MW == 0 else None, effective=params.beam_energy_keV)
        write(prefix + "tangent_r", group["tangent_R_m"])
        shares(tuple(prefix + key for key in ENERGY_SHARES), [group[key] for key in ENERGY_SHARES],
               [fraction * 100.0 for fraction in params.energy_fractions], (100.0, 0.0, 0.0), 100.0)

    if web["tauE_enhancement"] < -0.5 or web["tauE_enhancement"] > 1.5:
        raise ValueError("HOT-JASS confinement enhancement slider requires a value from −0.5 to 1.5. "
                         "Save the stored value in HI-FNS JSON.")

    if inactive_fallbacks:
        notes.append("HOT-JASS reads these inactive values as entered. HI-FNS uses a model fallback for them: "
                     + ", ".join(inactive_fallbacks) + ".")
    if blank_differences:
        notes.append("Different effective defaults for blank entries: " + ", ".join(blank_differences) + ".")
    if "" in web.values():
        notes.append("Unset rail cells are saved as empty strings. HOT-JASS fills defaults where available, "
                     "and requires other blank fields before Start.")
    if not any(power > 0 for power in (model.plasma.p_ecrh_MW, model.plasma.p_icrh_MW,
                                        *(beam.power_MW for beam in model.beams))):
        notes.append("All heating sources are off. HOT-JASS requires positive heating before Start.")
    if plasma["major_radius"] is not None and plasma["minor_radius"] is not None:
        edge = plasma["major_radius"] + plasma["minor_radius"]
        for index, beam in enumerate(model.beams, 1):
            if beam.power_MW > 0 and beam.tangent_R_m > edge:
                notes.append(f"HOT-JASS blocks Start for NBI-{index} with a tangency radius beyond R0 + a.")
    return web, notes
