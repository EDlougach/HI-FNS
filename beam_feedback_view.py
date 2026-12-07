"""Desktop controls for manually reusing beam profiles in an equilibrium solve."""

from dataclasses import replace
from pathlib import Path
from queue import Empty, Queue
from threading import Thread
from tkinter import filedialog

import customtkinter as ctk
import numpy as np

from beam_feedback import (GC_METHOD_LABELS, load_profiles, operating_point_profiles, preparation_settings,
                           prepare_profiles, save_profiles, solve_feedback_model)


class BeamFeedbackView(ctk.CTkFrame):
    def __init__(self, parent, app):
        super().__init__(parent, fg_color="transparent")
        self.app = app
        ctk.CTkLabel(self, text="Beam feedback", font=ctk.CTkFont(size=15, weight="bold"),
                     anchor="w").pack(fill="x", padx=5)
        self.loaded = None
        self.loaded_path = None
        self.preview = None
        self.candidate = None
        self.solve_messages = None
        self.source = ctk.StringVar(value="Operating point")
        self.smoothing = ctk.StringVar(value="0")
        self.relaxation = ctk.StringVar(value="0.25")

        source_bar = ctk.CTkFrame(self, fg_color="transparent")
        source_bar.pack(fill="x", pady=(4, 0))
        ctk.CTkLabel(source_bar, text="Source").pack(side="left", padx=5)
        ctk.CTkOptionMenu(source_bar, variable=self.source, width=155,
                          values=["Operating point", "Completed Track run", "Saved profiles"]).pack(side="left")
        for text, command in (("Save profiles…", self.save), ("Load profiles…", self.load)):
            ctk.CTkButton(source_bar, text=text, width=108, command=command).pack(side="left", padx=(6, 0))
        self.provenance = ctk.CTkLabel(self, text="", anchor="w", justify="left", wraplength=670)
        self.provenance.pack(fill="x", padx=5)

        controls = ctk.CTkFrame(self, fg_color="transparent")
        controls.pack(fill="x")
        for label, variable in (("Smoothing σ (ψₙ)", self.smoothing), ("Relaxation", self.relaxation)):
            ctk.CTkLabel(controls, text=label).pack(side="left", padx=(5, 3))
            ctk.CTkEntry(controls, textvariable=variable, width=54).pack(side="left")
        self.preview_button = ctk.CTkButton(controls, text="Preview", width=76, command=self.make_preview)
        self.solve_button = ctk.CTkButton(controls, text="Solve once", width=90, command=self.solve)
        self.accept_button = ctk.CTkButton(controls, text="Accept", width=65, command=self.accept)
        for button in (self.preview_button, self.solve_button, self.accept_button):
            button.pack(side="left", padx=(6, 0))
        self.status = ctk.CTkLabel(self, text="Run a Miller or Calculated 2D operating point to preview feedback.",
                                   anchor="w", justify="left", wraplength=670)
        self.status.pack(fill="x", padx=5)
        self.current_budget = ctk.CTkLabel(self, text="", anchor="w", justify="left", wraplength=670)
        self.figure, self.canvas, holder = app._plot_area(self, figsize=(9, 4))
        holder.pack(fill="both", expand=True)
        for variable in (self.source, self.smoothing, self.relaxation):
            variable.trace_add("write", self.invalidate)
        self.invalidate()

    def _active(self):
        result = self.app.last_result
        if result is None or not result.op.feasible or not hasattr(result.model, "equilibrium"):
            raise ValueError("Run a feasible Miller or Calculated 2D operating point first.")
        return result

    def _op_profiles(self, result, current):
        return operating_point_profiles(result, self.app._fast_ions(result), current)

    def _source_key(self):
        kind = self.source.get()
        if kind == "Saved profiles":
            return kind, id(self.loaded)
        if kind == "Completed Track run":
            track = getattr(self.app, "ion_track_view", None)
            if track is None or not track.has_completed_profiles():
                raise ValueError("Complete a Track run to use this source.")
            return kind, track.run_generation
        return kind, id(self._active())

    def _raw(self):
        key = self._source_key()
        if key[0] == "Saved profiles":
            if self.loaded is None:
                raise ValueError("Load a beam profile file first.")
            return self.loaded
        if key[0] == "Completed Track run":
            return self.app.ion_track_view.beam_profiles()
        result = self._active()
        return self._op_profiles(result, self.app._current_drive(result))

    def _show_source(self, raw=None):
        if raw is None and self.source.get() == "Saved profiles":
            raw = self.loaded
        if raw is None:
            self.provenance.configure(text="")
            return
        meta = raw["source"]
        source = {"gc": "Guiding-centre Track", "fixed_surface": "Fixed-surface Track",
                  "operating_point": "Operating point"}[meta["kind"]]
        horizon = ""
        if "horizon_fraction" in meta:
            horizon = f" · GC horizon {meta['horizon_fraction']:.3g}"
        elif "horizon_s" in meta:
            horizon = f" · GC horizon {meta['horizon_s'] * 1e6:.3g} μs"
        tracking = meta.get("tracking", {})
        source = GC_METHOD_LABELS.get(tracking.get("method"), source)
        fallback = (f" · {sum(tracking['fallback_reasons'].values())} direct fallbacks"
                    if tracking.get("method") == "hybrid_gc" else "")
        filename = f"{self.loaded_path.name} · " if self.source.get() == "Saved profiles" else ""
        self.provenance.configure(text=f"{filename}{meta['device']} · {meta['equilibrium']} · {source}{horizon}{fallback}")

    def _buttons(self):
        busy = self.solve_messages is not None
        self.preview_button.configure(state="disabled" if busy else "normal")
        self.solve_button.configure(state="normal" if not busy and self.preview is not None else "disabled")
        self.accept_button.configure(state="normal" if not busy and self.candidate is not None else "disabled")

    def invalidate(self, *_):
        had_preview = self.preview is not None
        self.preview = self.candidate = None
        self._show_source()
        self.current_budget.pack_forget()
        if had_preview:
            self.figure.clear()
            self.canvas.draw_idle()
            self.status.configure(text="Preview the current source, settings and target before solving.")
        self._buttons()

    def load(self):
        path = filedialog.askopenfilename(parent=self, title="Load beam profiles",
                                          filetypes=[("HI-FNS beam profiles", "*.json")])
        if not path:
            return
        try:
            raw, settings = load_profiles(path)
        except (OSError, ValueError, TypeError, OverflowError) as error:
            self.status.configure(text=f"Could not load profiles: {error}")
            return
        self.loaded, self.loaded_path = raw, Path(path)
        if settings is not None:
            self.smoothing.set(f"{settings[0]:g}")
            self.relaxation.set(f"{settings[1]:g}")
        self.source.set("Saved profiles")
        self.status.configure(text="Profiles loaded. Preview them on the active equilibrium.")

    def save(self):
        try:
            key = self._source_key()
            preview = self.preview
            if (preview is not None and (preview[0] is not self.app.last_result or preview[1] != key
                                         or self.app._refresh_result_input_notice())):
                preview = None
            raw = preview[2] if preview else self._raw()
        except (ValueError, KeyError) as error:
            self.status.configure(text=str(error))
            return
        path = filedialog.asksaveasfilename(parent=self, title=f"Save beam profiles · {self.source.get()}",
                                            defaultextension=".json",
                                            filetypes=[("HI-FNS beam profiles", "*.json")])
        if not path:
            return
        try:
            save_profiles(path, raw, preview[3] if preview else None)
        except (OSError, ValueError, TypeError) as error:
            self.status.configure(text=f"Could not save profiles: {error}")
            return
        self._show_source(raw)
        self.status.configure(text=f"Saved {self.source.get().lower()} profiles to {Path(path).name}")

    def make_preview(self):
        self.invalidate()
        try:
            result = self._active()
            if self.app._running or self.app._refresh_result_input_notice():
                raise ValueError("Run the current inputs before preparing feedback.")
            settings = preparation_settings(self.smoothing.get(), self.relaxation.get())
            key = self._source_key()
            current = self.app._current_drive(result)
            baseline = self._op_profiles(result, current)
            raw = baseline if key[0] == "Operating point" else self._raw()
            prepared = prepare_profiles(raw, baseline, result, current, *settings)
        except (ValueError, KeyError, ArithmeticError) as error:
            self.status.configure(text=str(error))
            return
        self.preview = result, key, raw, prepared
        self._show_source(raw)
        self._draw_preview()
        source, target = raw["source"], prepared["target"]
        mismatch = "" if source["device"] == target["device"] else f" · Remapping {source['device']} → {target['device']}"
        raw_nb = raw["j_nb_A_m2"] @ raw["area_m2"]
        prepared_nb = prepared["profiles"]["j_nb_A_m2"] @ prepared["area_m2"]
        ip = prepared["fit"]["seed_current_A"]
        bootstrap = prepared["bootstrap_A_m2"] @ prepared["area_m2"]
        inductive = prepared["inductive_A_m2"] * prepared["area_m2"].sum()
        opposing = int(np.count_nonzero(np.sign(ip) * np.asarray(prepared["fit"]["target_j_phi_A_m2"]) < 0))
        reversal = f" · {opposing} shells oppose Iₚ" if opposing else ""
        self.status.configure(text=(
            f"Target {target['device']} · pressure integral "
            f"{prepared['total_Pa'] @ prepared['volume_m3'] / 1e3:.4g} kJ · "
            f"target Iₚ {ip / 1e6:+.4g} MA{mismatch}"
        ))
        self.current_budget.configure(text=(
            f"Beam current {raw_nb / 1e3:+.4g} → {prepared_nb / 1e3:+.4g} kA · "
            f"bootstrap {bootstrap / 1e3:+.4g} kA · inductive {inductive / 1e3:+.4g} kA{reversal}"
        ))
        self.current_budget.pack(after=self.status, fill="x", padx=5)
        self._buttons()

    def _preview_current(self, preview):
        if (preview is None or preview is not self.preview or preview[0] is not self.app.last_result
                or self.app._running or self.app._refresh_result_input_notice()):
            return False
        try:
            return self._source_key() == preview[1]
        except ValueError:
            return False

    def solve(self):
        preview = self.preview
        if not self._preview_current(preview):
            self.invalidate()
            self.status.configure(text="The source or target changed. Preview again before solving.")
            return
        self.candidate = None
        messages = self.solve_messages = Queue()
        active, _, _, prepared = preview
        self.status.configure(text="Solving one candidate equilibrium…")
        self._buttons()

        def run():
            try:
                model = solve_feedback_model(active.model, prepared["fit"])
                op = model.operating_point()
                if not op.feasible:
                    raise ValueError(op.infeasible_reason or "The candidate operating point is infeasible.")
                result = replace(active, model=model, op=op, summary=model.point_summary(op),
                                 volume_m3=model.plasma_volume(), beam_feedback_fit=prepared["fit"])
                messages.put((result, None))
            except Exception as error:
                messages.put((None, str(error)))

        Thread(target=run, daemon=True).start()
        self.after(80, self._poll, preview)

    def _poll(self, preview):
        try:
            self.candidate, error = self.solve_messages.get_nowait()
        except Empty:
            self.after(80, self._poll, preview)
            return
        self.solve_messages = None
        if not self._preview_current(preview):
            self.invalidate()
            self.status.configure(text="The source or target changed during the solve. Preview again.")
            return
        if error is not None:
            hint = ""
            if "signed flux span" in error:
                hint = "\nCheck the shells opposing Iₚ and the pressure gradient. Try a lower-pressure operating point."
            elif "edge |F|" in error:
                hint = "\nReview the pressure and current targets. The edge field limit applies to these profiles."
            self.status.configure(text=f"Candidate solve failed: {error}{hint}")
        else:
            active = preview[0].model
            model = self.candidate.model
            diagnostics = model.equilibrium.diagnostics
            dr, dz = (np.array(model.equilibrium.axis) - active.equilibrium.axis) * 1e3
            residual = np.max(np.abs(diagnostics["fit_residual_A_m2"]))
            flux_residual = diagnostics["relative_flux_fixed_point_residual"]
            requested = preview[3]["fit"]["seed_current_A"]
            achieved = model.equilibrium.plasma_current_A
            self.status.configure(text=(
                f"Candidate · axis ΔR {dr:+.3g} mm, ΔZ {dz:+.3g} mm · "
                f"q₉₅ {active.current_surfaces.q95:.3g} → {model.current_surfaces.q95:.3g}\n"
                f"Iₚ {achieved / 1e6:+.4g} MA of {requested / 1e6:+.4g} MA requested · "
                f"max shell-current residual {residual:.3g} A/m² · flux residual {flux_residual:.2g}"
            ))
            self._draw_preview()
        self._buttons()

    def accept(self):
        if self.candidate is None or not self._preview_current(self.preview):
            self.invalidate()
            self.status.configure(text="The source or target changed. Preview and solve again.")
            return
        candidate = self.candidate
        self.app._render(candidate)
        self.status.configure(text="Candidate accepted. Preview again for another manual feedback step.")

    def _draw_preview(self):
        active, _, raw, prepared = self.preview
        self.figure.clear()
        pressure, current, safety = self.figure.subplots(1, 3, sharex=True)
        source_edges = raw["psi_n_edges"]
        edges = prepared["psi_n_edges"]
        raw_p = (raw["p_parallel_Pa"] + 2 * raw["p_perpendicular_Pa"]) / 3
        ready_p = (prepared["profiles"]["p_parallel_Pa"] + 2 * prepared["profiles"]["p_perpendicular_Pa"]) / 3
        pressure.stairs(raw_p / 1e3, source_edges, baseline=None, label="Raw fast-ion")
        pressure.stairs(ready_p / 1e3, edges, baseline=None, label="Prepared fast-ion")
        pressure.stairs(prepared["total_Pa"] / 1e3, edges, baseline=None, label="Total")
        current.axhline(0, color="0.5", linewidth=0.7)
        current.stairs(raw["j_nb_A_m2"] / 1e3, source_edges, baseline=None, label="Raw NBCD")
        current.stairs(prepared["profiles"]["j_nb_A_m2"] / 1e3, edges, baseline=None, label="Prepared NBCD")
        current.stairs(np.array(prepared["fit"]["target_j_phi_A_m2"]) / 1e3, edges, baseline=None, label="Target total")
        psi = np.linspace(0, 1, 101)
        for model, label in ((active.model, "Active"), (self.candidate.model if self.candidate else None, "Candidate")):
            if model is not None:
                safety.plot(psi, model.current_surfaces.q(model.volume_radius(np.sqrt(psi))), label=label)
        for ax, title, unit in ((pressure, "Pressure", "kPa"), (current, "Toroidal current density", "kA/m²"),
                                (safety, "Safety factor", "q")):
            ax.set(title=title, ylabel=unit, xlabel="ψₙ", xlim=(0, 1))
            ax.grid(alpha=0.25)
            ax.legend(fontsize=7)
        self.canvas.draw_idle()
