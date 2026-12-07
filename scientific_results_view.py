"""Read-only Tk views of the standard scientific result."""

from collections.abc import Mapping
from itertools import product
from tkinter import ttk

import customtkinter as ctk

from nbi_out_export import NBIOutOptions, PRESSURE_MODELS
from fast_ion_moments import bin_fast_ion_spectrum
from scientific_results import Quantity


VIEWS = ("Scalars", "Profiles", "Beams", "Provenance", "Particle Balance", "Fast Ions")
FAST_ION_SCOPES = {"Total": "total", "Beamlines": "beamline", "Components": "component",
                   "Total profiles": "total", "Beamline profiles": "beamline", "Component profiles": "component"}
SPECTRUM_SCOPES = {"Total": "total", "Species": "species", "Beamline": "beamline", "Component": "component"}
SPECTRUM_COLUMNS = {
    "Particle spectrum": ("population_bin", "population_per_keV"),
    "Energy spectrum": ("stored_energy_bin", "stored_energy_per_keV"),
    "Cumulative particles": ("cumulative_population", "cumulative_population_fraction"),
    "Cumulative energy": ("cumulative_stored_energy", "cumulative_stored_energy_fraction"),
    "Pitch second moment": ("pitch_second_moment",),
}
ENTITY_AXES = ("beamline", "component", "species")
CATEGORIES = {
    "geometry": "Geometry", "plasma": "Plasma", "fast_ion": "Fast ions",
    "power": "Heating and losses", "energy": "Energy", "pressure": "Pressure",
    "fusion": "Fusion", "neutron": "Neutrons", "current": "Current",
    "rotation": "Rotation", "confinement": "Confinement", "balance": "Residuals",
    "beam": "Beam totals", "scan": "Scan limits",
}


def _text(value):
    if value is None:
        return "N/A"
    return repr(value) if isinstance(value, float) else str(value)


def _display(value):
    return format(value, ".7g") if isinstance(value, float) else _text(value)


def _label(id_):
    return id_.split(".", 1)[-1].replace(".", " / ").replace("_", " ")


def _at(values, dimensions, indices):
    for axis in dimensions:
        if values is None:
            break
        values = values[indices[axis]]
    return values


def _properties(value, prefix):
    if isinstance(value, Mapping) and value:
        for key, child in value.items():
            yield from _properties(child, f"{prefix}.{key}")
    elif isinstance(value, tuple) and any(isinstance(item, Mapping) for item in value):
        for index, child in enumerate(value):
            yield from _properties(child, f"{prefix}.{index + 1}")
    else:
        yield prefix, _text(value)


class ScientificResultsView(ctk.CTkFrame):
    def __init__(self, parent, *, export, particle_balance, fast_ions):
        super().__init__(parent, fg_color="transparent")
        self.result = None
        self.particle_balance = particle_balance
        self.fast_ions = fast_ions
        self.rows = []
        self.details = []
        self.columns = ()
        self.grid_columnconfigure(0, weight=1)
        self.grid_rowconfigure(3, weight=1)

        toolbar = ctk.CTkFrame(self, fg_color="transparent")
        toolbar.grid(row=0, column=0, sticky="ew", pady=(0, 4))
        self.view = ctk.CTkSegmentedButton(toolbar, values=list(VIEWS), command=self._switch)
        self.view.pack(side="left")
        self.view.set("Scalars")
        self.copy_button = ctk.CTkButton(toolbar, text="Copy table", width=98, command=self.copy_table)
        self.copy_button.pack(side="right")
        self.export_buttons = {}
        for format_, label, width in (("csv", "Scientific CSV (ZIP)", 130), ("json", "Scientific JSON", 110),
                                      ("nbi_out", "NBI_OUT v1", 94)):
            button = ctk.CTkButton(toolbar, text=label, width=width, state="disabled",
                                   command=lambda kind=format_: export(kind))
            button.pack(side="right", padx=(0, 5))
            self.export_buttons[format_] = button
        self.feedback = ctk.CTkLabel(toolbar, text="")
        self.feedback.pack(side="right", padx=8)

        header_row = ctk.CTkFrame(self, fg_color="transparent")
        header_row.grid(row=1, column=0, sticky="ew")
        self.include_residence = ctk.BooleanVar(master=self, value=False)
        self.residence_export_option = ctk.CTkCheckBox(
            header_row, text="Include native residence samples in export",
            variable=self.include_residence, state="disabled")
        self.residence_export_option.pack(side="right", padx=4)
        self.header = ctk.CTkLabel(header_row, text="Run a calculation to view scientific results.",
                                   anchor="w", wraplength=680, justify="left")
        self.header.pack(side="left", fill="x", expand=True)
        ctk.CTkButton(header_row, text="Rotation scans…", width=122,
                      command=self._open_rotation_scan).pack(side="right", padx=(4, 8))
        self.filters = ctk.CTkFrame(self, fg_color="transparent")
        self.filters.grid(row=2, column=0, sticky="ew", pady=4)
        self.primary = ttk.Combobox(self.filters, state="readonly", width=19)
        self.secondary = ttk.Combobox(self.filters, state="readonly", width=36)
        self.entity = ttk.Combobox(self.filters, state="readonly", width=23)
        self.radius = ttk.Combobox(self.filters, state="readonly", width=15)
        self.spectrum_kind = ttk.Combobox(self.filters, state="readonly", width=19)
        self.spectrum_kind.bind("<<ComboboxSelected>>", lambda _: self._show_table())
        for menu in (self.primary, self.secondary):
            menu.bind("<<ComboboxSelected>>", self._filter)
        self.entity.bind("<<ComboboxSelected>>", lambda _: self._show_table())
        self.radius.bind("<<ComboboxSelected>>", lambda _: self._show_table())

        self.particle_note = ctk.CTkLabel(self.filters, text="Effective net exhaust · gas equivalent only")

        pane = ctk.CTkFrame(self, fg_color="transparent")
        pane.grid(row=3, column=0, sticky="nsew")
        pane.grid_columnconfigure(0, weight=1)
        pane.grid_rowconfigure(0, weight=1)
        self.table = ttk.Treeview(pane, show="headings", selectmode="browse")
        self.table.grid(row=0, column=0, sticky="nsew")
        ybar = ttk.Scrollbar(pane, command=self.table.yview)
        xbar = ttk.Scrollbar(pane, orient="horizontal", command=self.table.xview)
        ybar.grid(row=0, column=1, sticky="ns")
        xbar.grid(row=1, column=0, sticky="ew")
        self.table.configure(yscrollcommand=ybar.set, xscrollcommand=xbar.set)
        self.table.bind("<<TreeviewSelect>>", self._select_row)
        self.detail = ctk.CTkTextbox(self, height=96, wrap="word")
        self.detail.grid(row=4, column=0, sticky="ew", pady=(4, 0))
        self._show_table()

    def _open_rotation_scan(self):
        from rotation_scan_view import RotationScanWindow

        window = getattr(self, "_rotation_scan_window", None)
        if window is None or not window.winfo_exists():
            self._rotation_scan_window = RotationScanWindow(self.winfo_toplevel())
        else:
            window.deiconify()
            window.lift()

    def ask_nbi_out_options(self, device):
        parent = self.winfo_toplevel()
        dialog = ctk.CTkToplevel(parent)
        dialog.withdraw()
        dialog.title("Export NBI_OUT v1")
        dialog.transient(parent)
        dialog.resizable(False, False)
        defaults = NBIOutOptions()
        grid_points = ctk.CTkEntry(dialog, width=90)
        grid_points.insert(0, str(defaults.na1))
        pressure = ctk.CTkOptionMenu(dialog, values=list(PRESSURE_MODELS), width=208)
        pressure.set(defaults.pressure)
        ctk.CTkLabel(dialog, text=f"Solved case · {device or 'Operating point'}", anchor="w").grid(
            row=0, column=0, columnspan=2, sticky="ew", padx=12, pady=(10, 4))
        for row, (label, control) in enumerate((
            ("Grid points NA1 (5–1000)", grid_points), ("Fast-ion pressure", pressure),
        ), start=1):
            ctk.CTkLabel(dialog, text=label).grid(row=row, column=0, sticky="w", padx=12, pady=4)
            control.grid(row=row, column=1, sticky="w", padx=(0, 12), pady=4)
        error = ctk.CTkLabel(dialog, text="", anchor="w")
        error.grid(row=3, column=0, columnspan=2, sticky="ew", padx=12)
        buttons = ctk.CTkFrame(dialog, fg_color="transparent")
        buttons.grid(row=4, column=0, columnspan=2, sticky="e", padx=12, pady=(4, 10))
        options = None

        def accept():
            nonlocal options
            try:
                na1 = int(grid_points.get())
            except ValueError:
                error.configure(text="Grid points NA1 must be an integer from 5 to 1000.")
                return
            try:
                options = NBIOutOptions(na1, pressure.get())
            except ValueError as exc:
                error.configure(text=str(exc))
                return
            dialog.destroy()

        ctk.CTkButton(buttons, text="Cancel", width=90, command=dialog.destroy).pack(side="left", padx=(0, 8))
        ctk.CTkButton(buttons, text="Continue", width=90, command=accept).pack(side="left")
        dialog.bind("<Escape>", lambda _: dialog.destroy())
        dialog.bind("<Return>", lambda _: accept())
        dialog.update_idletasks()
        x = parent.winfo_rootx() + (parent.winfo_width() - dialog.winfo_reqwidth()) // 2
        y = parent.winfo_rooty() + (parent.winfo_height() - dialog.winfo_reqheight()) // 2
        dialog.geometry(f"+{max(x, 0)}+{max(y, 0)}")
        dialog.deiconify()
        dialog.wait_visibility()
        dialog.grab_set()
        grid_points.focus_set()
        parent.wait_window(dialog)
        return options

    def set_result(self, result):
        self.result = result
        for format_, button in self.export_buttons.items():
            available = format_ != "nbi_out" or result.fidelity == "reduced_0.5D"
            button.configure(state="normal" if available else "disabled")
        self.residence_export_option.configure(state="normal")
        state = "Feasible" if result.feasible else "Infeasible"
        if result.applicability == "outside_range":
            state += " · Outside thermal fit range"
        self.header.configure(text=f"{result.device or 'Solved case'}   ·   {state}   ·   "
                                   f"{result.backend} {result.backend_version}   ·   {result.fidelity}")
        self._switch(self.view.get())

    @staticmethod
    def _menu(menu, options, *, expand=False):
        selected = menu.get()
        menu.configure(values=options)
        menu.set(selected if selected in options else options[0])
        menu.pack(side="left", padx=(0, 5), fill="x" if expand else "none", expand=expand)

    def _switch(self, view):
        for menu in (self.primary, self.secondary, self.entity, self.radius, self.spectrum_kind):
            menu.pack_forget()
        if self.result is None:
            return
        if view == "Scalars":
            self._menu(self.primary, ("All categories", *CATEGORIES.values()))
        elif view == "Beams":
            self._menu(self.primary, ("Beamlines", "Energy components", "Species"))
        elif view == "Fast Ions":
            self._menu(self.primary, (*FAST_ION_SCOPES, "Spectra", "Assumptions"))
        elif view == "Particle Balance":
            self._menu(self.primary, ("Species", "Beamlines", "Energy components", "Reactions", "Assumptions"))
        elif view == "Profiles":
            quantities = list(self.result.quantities.values())
            if self.result.scan:
                quantities.extend(self.result.scan.quantities.values())
            self.profile_groups = {}
            for q in quantities:
                if set(q.dimensions) - set(ENTITY_AXES):
                    group = q.grid_ids[-1] if q.values is not None else "Unavailable profiles"
                    self.profile_groups.setdefault(group, {})[_label(q.id) + "  [" + q.id.split(".")[0] + "]"] = q
            for grid in self.result.grids.values():
                for measure in grid.measures:
                    for label, values in (("Jacobian", measure.jacobian), ("weights", measure.weights)):
                        if values is None:
                            continue
                        q = Quantity(f"grid.{measure.id}_{label.lower()}", measure.unit, values,
                                     grid.coordinates[0].source, "derived", measure.dimensions, (grid.id,),
                                     normalization=f"{measure.definition} · {measure.method}")
                        name = f"{_label(measure.id)} {label}"
                        self.profile_groups.setdefault(grid.id, {})[name] = q
            self._menu(self.primary, tuple(self.profile_groups))
        self._filter()

    def _entities(self, axis):
        r = self.result
        if axis == "component":
            return tuple(f"NBI-{p.beamline_id.rsplit('.', 1)[-1]} · {p.species} · "
                         f"{'E' if p.energy_harmonic == 1 else 'E/' + str(p.energy_harmonic)}"
                         for p in r.beam_components)
        if axis == "beamline":
            return tuple(f"NBI-{i + 1} · {line.species}" for i, line in enumerate(r.beamlines))
        return r.grids["species"].coordinates[0].values

    def _filter(self, _event=None):
        for menu in (self.secondary, self.entity, self.radius, self.spectrum_kind):
            menu.pack_forget()
        self.particle_note.pack_forget()
        self.secondary.configure(width=36)
        view = self.view.get()
        if view == "Fast Ions":
            group = self.primary.get()
            if group == "Spectra":
                self.secondary.configure(width=13)
                self._menu(self.secondary, tuple(SPECTRUM_SCOPES))
                selected_scope = SPECTRUM_SCOPES[self.secondary.get()]
                if selected_scope != "total" and self._entities(selected_scope):
                    self._menu(self.entity, self._entities(selected_scope))
                grid = self.result.grids.get("deposition_rho")
                radii = () if grid is None else tuple(
                    f"ρ {value:.6g}" for value in grid.coordinates[0].values)
                self._menu(self.radius, ("Volume integrated", *radii))
                self._menu(self.spectrum_kind, tuple(SPECTRUM_COLUMNS))
                self._show_table()
                return
            scope = FAST_ION_SCOPES.get(group)
            if scope in ("beamline", "component") and self._entities(scope):
                self._menu(self.entity, self._entities(scope))
            if group.endswith("profiles"):
                prefix = f"reconstructed.{scope}.profile."
                self.fast_ion_profiles = {_label(key[len(prefix):]): q for key, q in self.fast_ions().quantities.items()
                                          if key.startswith(prefix)}
                if scope == "total":
                    self.fast_ion_profiles["native density"] = self.fast_ions().quantities["native.density_profile"]
                self._menu(self.secondary, tuple(self.fast_ion_profiles), expand=True)
        elif view == "Particle Balance":
            group = self.primary.get()
            options = {"Species": ("H", "D", "T"), "Beamlines": self._entities("beamline"),
                       "Energy components": self._entities("component"),
                       "Reactions": ("Thermal", "Beam-target", "Beam–beam")}.get(group, ())
            if options:
                self._menu(self.entity, options)
            self.particle_note.pack(side="left", padx=5)
        elif view == "Profiles":
            options = self.profile_groups[self.primary.get()]
            self._menu(self.secondary, tuple(options), expand=True)
            q = options[self.secondary.get()]
            if q.values is not None:
                for axis in ENTITY_AXES:
                    if axis in q.dimensions:
                        self._menu(self.entity, self._entities(axis))
                if "slowing_down_sample" in q.dimensions:
                    rho = self.result.grids["deposition_rho"].coordinates[0].values
                    self._menu(self.radius, tuple(f"ρ {value:.6g}" for value in rho))
        elif view == "Beams":
            axis = {"Beamlines": "beamline", "Energy components": "component", "Species": "species"}[
                self.primary.get()]
            self._menu(self.entity, self._entities(axis))
        self._show_table()

    @staticmethod
    def _metadata(q):
        fields = (
            ("Quantity", q.id), ("Availability", q.availability), ("Reason", q.reason),
            ("Units", q.unit), ("Source", q.source), ("Provenance", q.provenance), ("Reference frame", q.reference_frame),
            ("Normalization", q.normalization), ("Applicability", q.applicability),
            ("Applicability reason", q.applicability_reason), ("Model active", q.model_active),
            ("Entities", ", ".join(q.entities)), ("Dimensions", ", ".join(q.dimensions)), ("Grids", ", ".join(q.grid_ids)),
            ("Numerical method", q.numerical.method if q.numerical else None),
            ("Numerical settings", q.numerical.settings if q.numerical else None),
        )
        return tuple((key, _text(value)) for key, value in fields if value is not None and value != "")

    def _profile(self, q=None):
        if q is None:
            q = self.profile_groups[self.primary.get()][self.secondary.get()]
        metadata = self._metadata(q)
        if q.values is None:
            return ("Quantity", "Value", "Unit", "Reason"), [(_label(q.id), "N/A", q.unit, q.reason)], [metadata]
        r = self.result
        grids = {**r.grids, **({r.scan.grid.id: r.scan.grid} if r.scan else {})}
        relevant = [grids[id_] for id_ in q.grid_ids]
        sizes = {axis: size for grid in relevant for axis, size in zip(grid.dimensions, grid.shape)}
        fixed = {axis: self.entity.current() for axis in ENTITY_AXES if axis in q.dimensions}
        if "slowing_down_sample" in q.dimensions:
            fixed["deposition_rho"] = self.radius.current()
        coords = [c for grid in relevant for c in grid.coordinates
                  if not set(c.dimensions) & set(ENTITY_AXES) or len(c.dimensions) > 1]
        if "slowing_down_sample" in q.dimensions:
            coords.insert(0, r.grids["deposition_rho"].coordinates[0])
        varying = [axis for axis in q.dimensions if axis not in fixed]
        scan_mask = r.scan.feasible if r.scan and "scan_density" in q.dimensions else None
        columns = ("Sample", *(f"{c.id} [{c.unit}]" for c in coords), f"Value [{q.unit}]", "Status")
        if scan_mask is not None:
            columns += ("Feasible",)
        rows = []
        for sample, indices in enumerate(product(*(range(sizes[axis]) for axis in varying))):
            index = {**fixed, **dict(zip(varying, indices))}
            values = [_at(c.values, c.dimensions, index) for c in coords]
            status = _at(q.sample_status, q.dimensions, index) if q.sample_status is not None else "available"
            row = (str(sample + 1), *values, _at(q.values, q.dimensions, index), status)
            if scan_mask is not None:
                row += (str(scan_mask[index["scan_density"]]),)
            rows.append(row)
        meta = (*metadata, *((axis, self._entities(axis)[index]) for axis, index in fixed.items()
                             if axis in ENTITY_AXES))
        if "deposition_rho" in fixed:
            meta += (("Selected radius", self.radius.get()),)
        for c in coords:
            meta += ((f"{c.id} coordinate", c.definition),)
        for grid in relevant:
            meta += tuple((measure.id, f"{measure.definition} · {measure.method}") for measure in grid.measures)
        return columns, rows, [meta] * len(rows)

    def _particle_table(self):
        balance = self.particle_balance()
        group = self.primary.get()
        index = self.entity.current()
        if group == "Assumptions":
            rows = (
                ("Particle confinement multiplier", balance.settings.confinement_multiplier),
                ("Gas-equivalent temperature [K]", balance.settings.gas_temperature_K),
                ("Effective confinement time [s]", balance.confinement_time.values),
                ("Exhaust", "Effective net plasma loss, including recycling"),
                ("Removal", "Additional isotope removal needed to hold the solved mix"),
                ("Gas conversion", "Ideal diatomic equivalent; actual pump throughput is unavailable"),
                ("Fusion products", "D–D triton production reported separately; retention unspecified"),
            )
            details = [tuple(zip(("Property", "Value"), map(_text, row))) for row in rows]
            details[2] = self._metadata(balance.confinement_time)
            return ("Property", "Value"), rows, details

        catalog = {"Species": balance.species, "Beamlines": balance.beamlines,
                   "Energy components": balance.components, "Reactions": balance.reactions}[group]
        quantities = tuple(catalog.values())[index] if index >= 0 else {}
        labels = {"inventory": "Thermal inventory", "surviving_supply": "Surviving beam supply",
                  "effective_exhaust": "Effective net exhaust", "external_demand": "Signed external demand",
                  "fuelling": "Required fuelling", "additional_removal": "Additional removal",
                  "dt": "D–T", "dd_n": "D–D neutron branch", "dd_p": "D–D proton branch"}
        order = ("inventory", "surviving_supply", "fusion_consumption", "effective_exhaust", "external_demand",
                 "fuelling", "additional_removal")
        keys = dict.fromkeys((*[key for key in order if key in quantities], *quantities))
        rows = [(labels.get(key, _label(key)), quantities[key].values, quantities[key].unit,
                 quantities[key].availability.replace("_", " ")) for key in keys]
        return ("Quantity", "Value", "Unit", "Status"), rows, [self._metadata(quantities[key]) for key in keys]

    def spectrum_radius(self):
        if self.view.get() == "Fast Ions" and self.primary.get() == "Spectra" and self.radius.current() > 0:
            return self.radius.current() - 1
        return None

    def _spectrum_table(self, diagnostic):
        scope = SPECTRUM_SCOPES[self.secondary.get()]
        entity = None
        if scope != "total":
            index = self.entity.current() if self.entity.winfo_manager() else -1
            if index < 0:
                return ("Status",), [("No entities available",)], [()]
            if scope == "species":
                entity = self.entity.get()
            else:
                entities = self.result.beamlines if scope == "beamline" else self.result.beam_components
                entity = entities[index].id
        spectrum = bin_fast_ion_spectrum(diagnostic, scope=scope, entity=entity, radial_index=self.spectrum_radius())
        quantities = [spectrum.quantities[key] for key in SPECTRUM_COLUMNS[self.spectrum_kind.get()]]
        edges = spectrum.grids["energy_edge"].coordinates[0].values
        cumulative = quantities[0].dimensions == ("energy_edge",)
        columns = ("Energy ≤ [keV]",) if cumulative else ("Lower [keV]", "Upper [keV]")
        labels = (("Cumulative", "Fraction") if cumulative else ("Assumed pitch²",) if len(quantities) == 1
                  else ("Bin content", "Bin average"))
        columns += tuple(f"{label} [{q.unit}]" for label, q in zip(labels, quantities)) + ("Status",)
        details = (("Selection", f"{self.secondary.get()} · {self.radius.get()}"),
                   ("Quadrature", diagnostic.numerical.method),
                   ("Angular assumption", diagnostic.assumptions["angular_model"]))
        for label, q in zip(labels, quantities):
            details += ((label, q.source),)
            if q.reason:
                details += ((f"{label} reason", q.reason),)
        rows = []
        for i in range(len(edges) if cumulative else len(edges) - 1):
            values = [q.values[i] if q.values is not None else None for q in quantities]
            statuses = [q.sample_status[i] if q.sample_status is not None else q.availability for q in quantities]
            bounds = (edges[i],) if cumulative else (edges[i], edges[i+1])
            rows.append((*(float(bound) for bound in bounds), *values,
                         " / ".join(dict.fromkeys(statuses))))
        if not rows:
            return ("Status",), [("No usable energy bins",)], [details]
        return columns, rows, [details] * len(rows)

    def _fast_ion_table(self):
        diagnostic = self.fast_ions()
        group = self.primary.get()
        if group == "Spectra":
            return self._spectrum_table(diagnostic)
        if group == "Assumptions":
            rows = [("Angular model", diagnostic.settings.angular_model), ("Quadrature", diagnostic.numerical.method)]
            rows.extend(diagnostic.assumptions.items())
            return ("Property", "Value"), rows, [(("Property", name), ("Value", value)) for name, value in rows]
        scope = FAST_ION_SCOPES[group]
        if scope != "total" and not self._entities(scope):
            return ("Quantity", "Value", "Unit", "Status"), [], []
        if group.endswith("profiles"):
            return self._profile(self.fast_ion_profiles[self.secondary.get()])

        prefixes = (("native.", "Native"), ("reconstructed.total.", "Reconstructed"),
                    ("difference.", "Difference")) if scope == "total" else ((f"reconstructed.{scope}.", "Reconstructed"),)
        rows, details = [], []
        for prefix, label in prefixes:
            for key, q in diagnostic.quantities.items():
                if not key.startswith(prefix) or ".profile." in key or key.endswith("density_profile"):
                    continue
                value, status = q.values, q.availability
                if scope != "total" and value is not None:
                    index = self.entity.current()
                    value = value[index]
                    if q.sample_status is not None:
                        status = q.sample_status[index]
                field = key[len(prefix):].replace("_", " ").replace(".", " · ")
                rows.append((f"{label} · {field}", value, q.unit, status.replace("_", " ")))
                details.append(self._metadata(q))
        return ("Quantity", "Value", "Unit", "Status"), rows, details

    def _show_table(self):
        self.feedback.configure(text="")
        r = self.result
        view = self.view.get()
        columns, rows, details = ("Quantity", "Value", "Unit", "Status"), [], []
        if r is not None and view == "Profiles":
            columns, rows, details = self._profile()
        elif r is not None and view == "Fast Ions":
            columns, rows, details = self._fast_ion_table()
        elif r is not None and view == "Particle Balance":
            columns, rows, details = self._particle_table()
        elif r is not None and view == "Provenance":
            columns = ("Property", "Value")
            status = {"backend": r.backend, "backend_version": r.backend_version, "schema": r.schema_version,
                      "fidelity": r.fidelity, "run_kind": r.run_kind, "coupling": r.coupling,
                      "applicability": r.applicability, "applicability_reason": r.applicability_reason,
                      "infeasible_reason": r.infeasible_reason, "method": r.numerical.method,
                      "convergence": r.numerical.convergence, "numerical_settings": r.numerical.settings,
                      "tolerances": r.numerical.tolerances,
                      "residuals": {key: f"{_text(r.quantities[key].values)} {r.quantities[key].unit}"
                                    for key in r.numerical.residual_quantity_ids}}
            for name, value in (("Result", status), ("Models", r.models), ("Inputs", r.effective_inputs),
                                ("Provenance", r.provenance)):
                rows.extend(_properties(value, name))
            for grid in (*r.grids.values(), *((r.scan.grid,) if r.scan else ())):
                rows.append((f"Grid.{grid.id}", f"{grid.shape} · {grid.location} · {', '.join(grid.dimensions)}"))
                for c in grid.coordinates:
                    rows.append((f"Grid.{grid.id}.{c.id}", f"{c.definition} [{c.unit}] · {c.source}"))
                for m in grid.measures:
                    rows.append((f"Grid.{grid.id}.{m.id}", f"{m.definition} [{m.unit}] · {m.method}"))
            details = [(("Property", name), ("Value", value)) for name, value in rows]
        elif r is not None:
            axis = {"Beamlines": "beamline", "Energy components": "component", "Species": "species"}.get(
                self.primary.get()) if view == "Beams" else None
            if view == "Scalars":
                columns = ("Category", *columns)
            selected = self.entity.current()
            quantities = list(r.quantities.values())
            if r.scan and axis is None:
                quantities.extend(r.scan.quantities.values())
            if axis is None:
                quantities.sort(key=lambda q: q.id.split(".")[0])
            for q in quantities:
                if q.dimensions != ((axis,) if axis else ()):
                    continue
                category = CATEGORIES.get(q.id.split(".")[0], "Other")
                if view == "Scalars" and self.primary.get() not in ("All categories", category):
                    continue
                value = q.values if axis is None or q.values is None else q.values[selected]
                status = q.availability if axis is None or q.sample_status is None else q.sample_status[selected]
                row = (_label(q.id), value, q.unit, status.replace("_", " "))
                rows.append((category, *row) if view == "Scalars" else row)
                details.append(self._metadata(q))
        self.columns, self.rows, self.details = columns, rows, details
        self.table.delete(*self.table.get_children())
        keys = tuple(f"c{i}" for i in range(len(columns)))
        self.table.configure(columns=keys)
        for key, name in zip(keys, columns):
            self.table.heading(key, text=name)
            width = {"Category": 125, "Quantity": 260, "Property": 337, "Value": 215,
                     "Unit": 160, "Status": 129, "Sample": 65, "Reason": 380, "Feasible": 91}.get(name, 205)
            stretch = name in ("Quantity", "Value", "Reason") or name.startswith("Value [")
            self.table.column(key, width=width, minwidth=width if name == "Unit" else 55, stretch=stretch)
        for index, row in enumerate(rows):
            # Keep the raw row for clipboard export.
            self.table.insert("", "end", iid=str(index), values=tuple(map(_display, row)))
        self.table.xview_moveto(0)
        self.table.yview_moveto(0)
        self.copy_button.configure(state="normal" if rows else "disabled")
        if rows:
            self.table.selection_set("0")
        self._select_row()

    def _select_row(self, _event=None):
        selected = self.table.selection()
        meta = self.details[int(selected[0])] if selected else ()
        self.detail.configure(state="normal")
        self.detail.delete("1.0", "end")
        self.detail.insert("end", "\n".join(f"{key}  {value}" for key, value in meta))
        self.detail.configure(state="disabled")

    def copy_table(self):
        if not self.rows:
            return
        r = self.result
        title = [("Solved case", r.device or "Solved case"), ("View", self.view.get())]
        if self.view.get() in ("Scalars", "Beams"):
            title.append(("Selection", self.entity.get() if self.view.get() == "Beams" else self.primary.get()))
        if self.view.get() == "Particle Balance":
            title.append(("Selection", self.primary.get() + (
                f" · {self.entity.get()}" if self.primary.get() != "Assumptions" and self.entity.winfo_manager() else "")))
        fast_ions = self.view.get() == "Fast Ions"
        if fast_ions:
            title.append(("Selection", self.primary.get()))
            if self.entity.winfo_manager():
                title.append(("Beam", self.entity.get()))
        if self.view.get() == "Profiles" or (fast_ions and (self.primary.get().endswith("profiles") or self.primary.get() == "Spectra")):
            title.extend(self.details[0])
        columns, rows = self.columns, self.rows
        if self.view.get() in ("Scalars", "Beams") or (
            self.view.get() == "Particle Balance" and self.primary.get() != "Assumptions"
        ) or (
            fast_ions and self.primary.get() in ("Total", "Beamlines", "Components")
        ):
            extra = ("Source", "Provenance", "Reason", "Reference frame", "Normalization", "Applicability",
                     "Applicability reason", "Model active")
            columns += extra
            rows = [(*row, *(dict(meta).get(key, "") for key in extra)) for row, meta in zip(rows, self.details)]
        lines = [*title, (), columns, *rows]
        text = "\n".join("\t".join(_text(cell).replace("\t", " ").replace("\n", " ") for cell in row)
                         for row in lines)
        self.clipboard_clear()
        self.clipboard_append(text)
        self.feedback.configure(text="Copied")
