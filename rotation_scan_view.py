"""Read-only desktop viewer for an R5 rotation scan result."""

import json
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import customtkinter as ctk
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure


class RotationScanWindow(ctk.CTkToplevel):
    def __init__(self, parent):
        super().__init__(parent)
        self.title("Rotation beam-split scan")
        self.geometry("1060x690")
        self.minsize(780, 560)
        self.report = None

        controls = ctk.CTkFrame(self, fg_color="transparent")
        controls.pack(fill="x", padx=12, pady=(10, 4))
        ctk.CTkButton(controls, text="Open scan JSON…", width=132, command=self.open).pack(side="left")
        self.scenario = ttk.Combobox(controls, state="disabled", width=22)
        self.fraction = ttk.Combobox(controls, state="disabled", width=16)
        for label, combobox, update in (
            ("Scenario", self.scenario, self._select_scenario), ("Counter power", self.fraction, self._render),
        ):
            ctk.CTkLabel(controls, text=label).pack(side="left", padx=(14, 5))
            combobox.pack(side="left")
            combobox.bind("<<ComboboxSelected>>", update)
        self.status = ctk.CTkLabel(self, text="Open a result created with rotation_scan run.",
                                   anchor="w", justify="left", wraplength=730)
        self.status.pack(fill="x", padx=13, pady=4)
        self.figure = Figure(figsize=(10.2, 4.8), dpi=100, layout="constrained")
        self.canvas = FigureCanvasTkAgg(self.figure, master=self)
        self.canvas.get_tk_widget().pack(fill="both", expand=True, padx=10, pady=(0, 10))

    def open(self):
        path = filedialog.askopenfilename(parent=self, title="Open rotation scan result",
                                          filetypes=[("JSON file", "*.json")])
        if path:
            try:
                self.load(Path(path))
            except (OSError, ValueError, TypeError, KeyError) as error:
                messagebox.showerror("Open rotation scan", str(error), parent=self)

    def load(self, path):
        report = json.loads(path.read_text(encoding="utf-8"))
        if (not isinstance(report, dict) or report.get("format") != "hi-fns-rotation-scan-result"
                or report.get("schema_version") != 1 or not report.get("scenarios")):
            raise ValueError("Select a v1 HI-FNS rotation scan result.")
        scenarios = report["scenarios"]
        for scenario in scenarios:
            if not scenario.get("points"):
                raise ValueError("Each scan scenario needs at least one power split.")
            for point in scenario["points"]:
                for grid, field in (("psi_n", "omega_rad_s"), ("shear_psi_n", "domega_dpsi_n_rad_s"),
                                    ("psi_n_edges", "cumulative_torque_Nm")):
                    if len(scenario[grid]) != len(point[field]):
                        raise ValueError("A scan profile does not match its radial grid.")
        previous = self.report
        self.report = report
        try:
            self.scenario.configure(state="readonly", values=[scenario["id"] for scenario in scenarios])
            self.scenario.current(0)
            self._select_scenario()
        except (ValueError, KeyError, TypeError):
            self.report = previous
            if previous is not None:
                self.scenario.configure(values=[row["id"] for row in previous["scenarios"]])
                self.scenario.current(0)
                self._select_scenario()
            else:
                self.scenario.configure(state="disabled", values=())
                self.fraction.configure(state="disabled", values=())
            raise

    def _select_scenario(self, _event=None):
        scenario = self.report["scenarios"][self.scenario.current()]
        values = [f"{point['counter_fraction'] * 100:.9g}%" for point in scenario["points"]]
        self.fraction.configure(state="readonly", values=values)
        self.fraction.current(min(range(len(values)), key=lambda i: abs(scenario["points"][i]["counter_fraction"] - .5)))
        self._render()

    def _render(self, _event=None):
        scenario = self.report["scenarios"][self.scenario.current()]
        point = scenario["points"][self.fraction.current()]
        selected = point["counter_fraction"]
        references = [row for row in scenario["references"] if row["counter_fraction"] == selected]
        self.figure.clear()
        rotation, shear, torque = self.figure.subplots(3, 1, sharex=True)
        for ax, grid, key, label in (
            (rotation, "psi_n", "omega_rad_s", "Ωφ (rad/s)"),
            (shear, "shear_psi_n", "domega_dpsi_n_rad_s", "dΩφ/dψₙ (rad/s)"),
            (torque, "psi_n_edges", "cumulative_torque_Nm", "Cumulative torque (N·m)"),
        ):
            ax.plot(scenario[grid], point[key], color="#154f77", lw=1.8, label="HI-FNS")
            ax.axhline(0, color="#89969c", lw=.65)
            ax.set_ylabel(label)
            ax.grid(True, alpha=.22)
            ax.set_xlim(0, 1)
        for reference in references:
            rotation.plot(reference["psi_n"], reference["omega_rad_s"], "--", lw=1.4, label=reference["id"])
        if references:
            rotation.legend(loc="best", fontsize="small")
        torque.set_xlabel("Normalized poloidal flux ψₙ")
        self.canvas.draw_idle()

        names = (self.report["co_beamline_id"], self.report["counter_beamline_id"])
        powers = "   ".join(f"{line} {point['beam_power_MW'][line]:.3g} MW" for line in names)
        beam_torque = "   ".join(f"{line} {point['beamline_torque_Nm'][line]:+.3g} N·m" for line in names)
        target_values = "   ".join(f"{key} {value:.4g}" for key, value in point["target_values"].items())
        status = "Targets met" if point["targets_met"] else "Target limits exceeded"
        bounds = self.report["robust_counter_power_range_MW"]
        band = f"{bounds[0]:.4g}–{bounds[1]:.4g} MW counter" if bounds else "No common passing split"
        comparison = []
        for reference in references:
            verdict = reference["targets_met"]
            word = "insufficient radial coverage" if verdict is None else "targets met" if verdict else "targets missed"
            comparison.append(f"{reference['id']} ({reference['kind'].replace('_', ' ')}) {word}")
        notes = [
            f"{self.report['scan_id']}   |   {powers}   |   {beam_torque}",
            f"{status}   |   {target_values}   |   Across native scenarios: {band}",
        ]
        if comparison:
            notes.append("   ".join(comparison))
        self.status.configure(text="\n".join(notes))
