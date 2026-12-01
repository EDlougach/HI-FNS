"""Convert HOT-JASS web rail JSON to the native HI-FNS input document."""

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
        for key, value, fallback in zip(keys, numbers, fallbacks):
            if value is None:
                if not any(n is not None and n > 0.0 for n in numbers):
                    defaults[key] = fallback
                elif numbers.count(None) == 1:
                    defaults[key] = max(total - sum(n for n in numbers if n is not None), 0.0)
                else:
                    defaults[key] = 0.0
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
    fuel = shares(("h_fraction", "d_fraction", "t_fraction"), (0.0, 1.0, 0.0), 1.0,
                  missing={"h_fraction": 0.0})
    plasma.update(zip(("hydrogen_fraction", "deuterium_fraction", "tritium_fraction"), fuel))
    fuel_total = sum(fuel)
    if fuel_total > 0.0 and fuel_total != 1.0:
        notes.append(f"H/D/T sum is {fuel_total:.17g}. HI-FNS normalizes these fractions for Run. "
                     "HOT-JASS passes the entered fractions to the model, so results can differ.")
    plasma["n_e_min"], plasma["n_e_max"] = SCAN_BOUNDS
    for key, mode in zip(("tauE_e", "tauE_i"), controls["confinement"]):
        plasma[key] = number(key, None, inactive_default=None if mode == "fixed" else "0.15 s")
    aux = field_values(AUX)
    aux["icrh_f_e"], aux["icrh_f_i"] = shares(("icrh_fe", "icrh_fi"), (0.5, 0.5), 1.0)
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
        keys = tuple(prefix + field for field in ("frac_full", "frac_half", "frac_third"))
        mono = (100.0, 0.0, 0.0)
        beam.update(zip(("frac_full", "frac_half", "frac_third"),
                        shares(keys, mono, 100.0, missing=dict(zip(keys, mono)))))
        diameter_key = prefix + "diameter"
        recognized.add(diameter_key)
        converted = []
        for dim in ("width", "height"):
            key = prefix + dim
            if diameter_key in source and key not in source:
                beam[f"beam_{dim}_m"] = math.sqrt(2.0) * numeric(diameter_key, source[diameter_key])
                recognized.add(key)
                converted.append(dim)
            else:
                beam[f"beam_{dim}_m"] = number(key, 0.0)
        if converted:
            notes.append(f"{diameter_key} converted to aperture {' and '.join(converted)} using √2 × diameter.")
        elif diameter_key in source:
            notes.append(f"{diameter_key} is superseded by explicit width and height.")
        inputs[f"beam{index}"] = beam

    notes.append("HI-FNS scan bounds supplied: 1e19–1.5e20 m⁻³. "
                 "Prompt orbit losses and alpha heating use the HOT-JASS enabled defaults (α confinement uses f_alpha).")
    pressure = read("fast_ion_pressure", "Isotropic")
    particle_time = read("taup_over_tauE", 2.0)
    for key in ("fast_ion_pressure", "taup_over_tauE"):
        defaults.pop(key, None)
    notes.append(f"Web-only diagnostics omitted: taup_over_tauE={particle_time!r}, fast_ion_pressure={pressure!r}.")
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
    if name in presets and (original_name == name or original_name in ("DANTE", "SANTE")):
        document["original_preset"] = name
    return document, notes
