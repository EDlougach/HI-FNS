"""Desktop controls and plots for independent NBI tracking workers."""

from copy import deepcopy
from importlib.util import find_spec
from inspect import signature
import multiprocessing as mp
from pathlib import Path
from time import monotonic
from tkinter import filedialog

from beam_feedback import GC_METHOD_LABELS, save_profiles, tracked_profiles

import customtkinter as ctk
import numpy as np
from hotjass import physics
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize


FIXED_SURFACE = "Fixed surface"
GC_PROGRESS = {"integrating": "Integrating", "tracing": "Tracing orbit", "averaging": "Averaging cycles",
               "direct": "Direct integration", "sampling": "Sampling"}
GC_FALLBACK_LABELS = {
    "near-lcfs": "near LCFS", "lcfs": "LCFS crossing", "near-thermal": "near thermal cutoff",
    "thermal": "thermal cutoff", "partial-cycle": "short horizon", "no-phase-return": "no orbit return",
    "incomplete-cycle": "incomplete orbit", "phase-closure": "orbit closure",
    "trapped-passing-guard": "trapped–passing guard", "orbit-class-change": "orbit class changed",
    "period-change": "period changed", "shell-residence-change": "shell residence changed",
    "drag-or-phase-guard": "drag or phase limit", "horizon": "zero horizon",
}


def gc_fallback_label(reason):
    original = reason.removeprefix("rejected-")
    label = GC_FALLBACK_LABELS.get(original, original)
    return f"retraced after {label}" if reason != original else label


def track_method_label(data):
    tracking = data.get("gc_tracking") or {}
    if data.get("drift_horizon_fraction") is None and data.get("drift_horizon_s") is None:
        return FIXED_SURFACE
    return GC_METHOD_LABELS.get(tracking.get("method"), "Direct GC")


def radial_mean_energy(moments):
    """Residence-weighted energy per particle in each volume-radius shell."""
    density, parallel, perpendicular = moments
    energy_density = parallel / 2 + perpendicular
    return _population_mean(energy_density, density * (1e3 * physics.E_CHARGE))


def _population_mean(numerator, density):
    return np.divide(numerator, density, out=np.full_like(density, np.nan, dtype=float), where=density > 0)


def run_tracker(pipe, running, stopped, args, settings):
    """Spawn entry point. Exchange progress and results without touching Tk."""
    try:
        from beamplasma.tracking import track_beam

        def checkpoint():
            while not stopped.is_set():
                if running.wait(0.1):
                    return not stopped.is_set()
            return False

        last_update = float("-inf")
        has_tracked_data = False
        last_special_stage = None

        def publish(result):
            nonlocal last_update, has_tracked_data, last_special_stage
            now = monotonic()
            populated = np.any(np.isin(result["outcomes"], ("passing", "trapped", "axis", "thermal", "lcfs", "horizon")))
            active = result.get("active_orbit") or {}
            stage = active.get("stage", "")
            marker_stage = (active.get("marker"), stage)
            special = (stage == "averaging" or stage.startswith("direct:")) and marker_stage != last_special_stage
            if special:
                last_special_stage = marker_stage
            if special or now - last_update >= 0.4 or (populated and not has_tracked_data):
                pipe.send(("progress", result))
                last_update = now
                has_tracked_data = populated

        pipe.send(("result", track_beam(*args, checkpoint=checkpoint, publish=publish, **settings)))
    except Exception as error:
        pipe.send(("error", str(error)))
    finally:
        pipe.close()


class IonTrackView(ctk.CTkFrame):
    def __init__(self, parent, app):
        super().__init__(parent, fg_color="transparent")
        self.app = app
        self.context = mp.get_context("spawn")
        self.workers = {}
        self.data = [{}, {}]
        self.errors = {}
        self.final_lines = set()
        self.run_generation = 0
        self.snapshot = None
        self.reference_moments = None
        self.running = self.stopped = None
        self.state = "idle"
        self.tracker_available = False
        self.fitted_tracker_available = False
        self.hybrid_tracker_available = False
        if find_spec("beamplasma.track_drifts") is not None:
            from beamplasma import tracking

            parameters = signature(tracking.track_beam).parameters
            self.tracker_available = "drift_horizon_fraction" in parameters
            self.fitted_tracker_available = "equilibrium" in parameters
            self.hybrid_tracker_available = ("hybrid_gc" in parameters
                                             and "hybrid_gc" in getattr(tracking, "GC_TRACKING_METHODS", ()))
        bar = ctk.CTkFrame(self, fg_color="transparent")
        bar.pack(fill="x", pady=4)
        self.start_button, self.pause_button, self.stop_button = (
            ctk.CTkButton(bar, text=label, width=82, command=action)
            for label, action in (("Start", self.start), ("Pause", self.pause), ("Stop", self.stop)))
        for button in (self.start_button, self.pause_button, self.stop_button):
            button.pack(side="left", padx=4)
        self.ray_entry = ctk.CTkEntry(bar, width=82, placeholder_text="Auto")
        self.step_entry = ctk.CTkEntry(bar, width=82, placeholder_text="Auto")
        for label, entry in (("Rays / beam", self.ray_entry), ("Step [mm]", self.step_entry)):
            ctk.CTkLabel(bar, text=label).pack(side="left", padx=(8, 3))
            entry.pack(side="left")
        method_bar = ctk.CTkFrame(self, fg_color="transparent")
        method_bar.pack(fill="x", padx=6)
        ctk.CTkLabel(method_bar, text="Tracking method").pack(side="left", padx=(0, 5))
        methods = [FIXED_SURFACE, GC_METHOD_LABELS["direct_gc"]]
        if self.hybrid_tracker_available:
            methods.append(GC_METHOD_LABELS["hybrid_gc"])
        self.method = ctk.StringVar(value=FIXED_SURFACE)
        self.method_menu = ctk.CTkOptionMenu(method_bar, values=methods, variable=self.method, width=135,
                                             command=lambda _: self._update_sampling_controls())
        self.method_menu.pack(side="left")
        self.horizon_entry = ctk.CTkEntry(method_bar, width=84, placeholder_text="0–1")
        self.horizon_label = ctk.CTkLabel(method_bar, text="Horizon fraction")
        self.status = ctk.CTkLabel(self, text="Run a Miller or Calculated 2D operating point to track beam ions.",
                                   anchor="w", justify="left", wraplength=680)
        self.status.pack(fill="x", padx=6)
        self.horizon_hint = ctk.CTkLabel(
            self, text="The limit is this fraction of the time to slow from birth energy to local ion temperature, "
                       "estimated at each birth position. 0 gives zero orbit residence.",
            anchor="w", justify="left", wraplength=680)
        self._update_sampling_controls()
        self.view = ctk.StringVar(value="Progress")
        results_bar = ctk.CTkFrame(self, fg_color="transparent")
        results_bar.pack(pady=5)
        ctk.CTkSegmentedButton(results_bar, variable=self.view,
                               values=["Progress", "Births", "Orbits", "Pressure", "Residence", "Energy–pitch", "Comparison"],
                               command=lambda _: self.draw()).pack(side="left")
        self.save_profiles_button = ctk.CTkButton(results_bar, text="Save tracked profiles…", width=140,
                                                  command=self.save_beam_profiles, state="disabled")
        self.save_profiles_button.pack(side="left", padx=(6, 0))
        self.comparison_view = ctk.StringVar(value="Heating")
        self.comparison_selector = ctk.CTkSegmentedButton(
            self, variable=self.comparison_view, values=["Heating", "Density and pressure", "Energy and velocity", "Current and NBCD"],
            command=lambda _: self.draw())
        self.comparison_selector.pack(pady=(0, 4))
        self.comparison_selector.pack_forget()
        self.figure, self.canvas, holder = app._plot_area(self, figsize=(9, 5))
        self.plot_holder = holder
        holder.pack(fill="both", expand=True)
        self.update_snapshot()

    def has_completed_profiles(self):
        return self.state == "complete" and self.snapshot is not None and bool(self.final_lines)

    def beam_profiles(self):
        if not self.has_completed_profiles():
            raise ValueError("Complete a Track run before saving tracked profiles.")
        data = [self.data[index] for index in sorted(self.final_lines)]
        return tracked_profiles(self.snapshot, data, self.app._current_drive(self.snapshot))

    def save_beam_profiles(self):
        try:
            raw = self.beam_profiles()
            path = filedialog.asksaveasfilename(parent=self, title="Save tracked beam profiles",
                                                initialfile="tracked-beam-profiles.json",
                                                defaultextension=".json",
                                                filetypes=[("HI-FNS beam profiles", "*.json")])
            if not path:
                return
            save_profiles(path, raw)
        except (OSError, ValueError, TypeError, KeyError) as error:
            self.status.configure(text=f"Could not save Track profiles: {error}")
            return
        source = raw["source"]
        mode = (GC_METHOD_LABELS.get(source.get("tracking", {}).get("method"), "GC")
                if source["kind"] == "gc" else FIXED_SURFACE)
        self.status.configure(text=f"Saved {mode} Track profiles to {Path(path).name}")

    def _can_track(self, result):
        return (result is not None and result.ok and result.op.feasible
                and result.equilibrium in ("Analytical Miller", "Calculated 2D")
                and (result.beam_feedback_fit is None or self.fitted_tracker_available))

    def update_snapshot(self):
        result = self.app.last_result
        ready = self._can_track(result)
        self.start_button.configure(state="normal" if self.tracker_available and
                                    (self.state == "paused" or (ready and not self.workers)) else "disabled")
        self.pause_button.configure(state="normal" if self.state == "running" else "disabled")
        self.stop_button.configure(state="normal" if self.state in ("running", "paused") else "disabled")
        if self.snapshot is None:
            if not self.tracker_available:
                self.status.configure(text="Track needs the pinned BeamPlasma version. "
                                      "Launch with ./run_hi_fns.sh to install it.")
            elif ready:
                self.status.configure(text=f"{result.device} · {result.equilibrium_name} · Ready")
            elif result is not None and result.beam_feedback_fit is not None:
                self.status.configure(text="Tracking a fitted equilibrium requires the updated BeamPlasma worker.")
            else:
                self.status.configure(text="Select Analytical Miller or Calculated 2D and press RUN before starting Track.")
        elif result is not self.snapshot and not self.workers:
            self._show_status()

    def _update_sampling_controls(self):
        for widget in (self.ray_entry, self.step_entry, self.method_menu, self.horizon_entry):
            widget.configure(state="disabled" if self.workers else "normal")
        if self.method.get() != FIXED_SURFACE:
            self.horizon_label.pack(side="left", padx=(4, 3))
            self.horizon_entry.pack(side="left")
            self.horizon_hint.pack(after=self.status, fill="x", padx=6)
        else:
            self.horizon_entry.pack_forget()
            self.horizon_label.pack_forget()
            self.horizon_hint.pack_forget()

    def _sampling_settings(self):
        rays, step = self.ray_entry.get().strip(), self.step_entry.get().strip()
        ray_count = int(rays) if rays else None
        step_mm = float(step) if step else None
        horizon_fraction = None
        if self.method.get() != FIXED_SURFACE:
            try:
                horizon_fraction = float(self.horizon_entry.get())
            except ValueError:
                raise ValueError("Enter a GC horizon fraction from 0 to 1.") from None
            if not 0 <= horizon_fraction <= 1:
                raise ValueError("The GC horizon fraction must be between 0 and 1.")
        if ray_count is not None and not 1 <= ray_count <= 1000:
            raise ValueError("Rays per beam must be an integer from 1 to 1000.")
        if step_mm is not None and (not np.isfinite(step_mm) or step_mm < .1):
            raise ValueError("Birth step must be at least 0.1 mm.")
        settings = dict(ray_count=ray_count, step_m=None if step_mm is None else step_mm * 1e-3,
                        drift_horizon_fraction=horizon_fraction)
        if self.method.get() == GC_METHOD_LABELS["hybrid_gc"]:
            settings["hybrid_gc"] = True
        return settings

    def start(self):
        if self.state == "paused":
            self.running.set()
            self.state = "running"
            self._show_status()
            return
        if self.workers:
            return
        if not self.tracker_available:
            self.status.configure(text="Install BeamPlasma with deterministic tracking enabled.")
            return
        result = self.app.last_result
        if not self._can_track(result):
            self.update_snapshot()
            return
        if self.app._refresh_result_input_notice():
            self.status.configure(text="Inputs changed. Press RUN before starting a new track.")
            return
        active = [(i, beam) for i, beam in enumerate(result.model.beams) if beam.power_MW > 0]
        if not active:
            self.status.configure(text="The solved operating point has no active NBI beam.")
            return
        try:
            settings = self._sampling_settings()
        except ValueError as error:
            self.status.configure(text=f"Invalid Track settings · {error}")
            return
        if result.beam_feedback_fit is not None:
            settings["equilibrium"] = result.model.equilibrium
        self.snapshot = result
        self.reference_moments = None
        self.data = [{}, {}]
        self.errors = {}
        self.final_lines.clear()
        self.run_generation += 1
        self.running, self.stopped = self.context.Event(), self.context.Event()
        self.running.set()
        self.state = "running"
        op = result.op
        if op.rho_profile:
            background = (op.rho_profile, op.ne_profile_m3, op.Te_profile_keV,
                          op.Ti_profile_keV, op.n_fuel_profile_m3)
        else:
            background = ([0., 1.], [op.ne0_m3] * 2, [op.Te_keV] * 2,
                          [op.Ti_keV] * 2, [op.n_thermal_m3] * 2)
        for i, beam in active:
            receiver, sender = self.context.Pipe(duplex=False)
            captures = [fraction for (group, _), fraction in zip(result.model.beam_components(), op.f_capture)
                        if group == i]
            args = deepcopy((result.model.plasma, beam, result.model.provider, background, captures))
            process = self.context.Process(target=run_tracker,
                                           args=(sender, self.running, self.stopped, args, settings), daemon=True)
            try:
                process.start()
            except (OSError, RuntimeError) as error:
                receiver.close()
                self.errors[i] = str(error)
            else:
                self.workers[i] = (process, receiver)
            finally:
                sender.close()
        if not self.workers:
            self.state = "failed"
        self._update_sampling_controls()
        self._show_status()
        self.draw()
        if self.workers:
            self.after(120, self.poll)

    def pause(self):
        if self.state == "running":
            self.running.clear()
            self.state = "paused"
            self._show_status()

    def stop(self):
        if self.state in ("running", "paused"):
            self.stopped.set()
            self.running.set()
            self.state = "stopping"
            self._show_status()

    def shutdown(self):
        for process, receiver in self.workers.values():
            if process.is_alive():
                process.terminate()
            process.join()
            process.close()
            receiver.close()
        self.workers.clear()
        self.running = self.stopped = None

    def poll(self):
        changed = False
        for line, (process, receiver) in tuple(self.workers.items()):
            exited = not process.is_alive()
            while receiver.poll():
                try:
                    kind, data = receiver.recv()
                except EOFError:
                    break
                if kind == "error":
                    self.errors[line] = data
                    changed = True
                else:
                    old = self.data[line]
                    changed |= (kind == "result" or not old
                                or not np.array_equal(old["outcomes"], data["outcomes"]))
                    self.data[line] = data
                    if kind == "result":
                        self.final_lines.add(line)
            if exited:
                process.join()
                if line not in self.final_lines and line not in self.errors:
                    self.errors[line] = f"Worker exited before returning a result ({process.exitcode})."
                receiver.close()
                process.close()
                del self.workers[line]
                changed = True
        if not self.workers:
            self.state = "stopped" if self.state == "stopping" else "failed" if self.errors else "complete"
            self.running = self.stopped = None
            self._update_sampling_controls()
        self._show_status()
        if changed and self.app._current_visible_tab() == "Track":
            self.draw(immediate=True)
        if self.workers:
            self.after(160, self.poll)

    def _show_status(self):
        self.save_profiles_button.configure(state="normal" if self.has_completed_profiles() else "disabled")
        parts = [self.state.capitalize()]
        if self.snapshot is not None:
            parts.append(f"{self.snapshot.device} · {self.snapshot.equilibrium_name}")
        first = next((data for data in self.data if data), {})
        horizon = first.get("drift_horizon_fraction")
        if horizon is not None:
            parts.append(f"{track_method_label(first)} · {horizon * 100:g}% of estimated slowing-down time")
        elif first.get("drift_horizon_s") is not None:
            parts.append(f"{track_method_label(first)} · {first['drift_horizon_s'] * 1e6:g} μs")
        for i, data in enumerate(self.data):
            if data:
                pending = np.isin(data["outcomes"], ("pending", "tracking"))
                unresolved = np.count_nonzero(data["outcomes"] == "unresolved")
                crossings = np.count_nonzero(data["outcomes"] == "lcfs")
                timed_out = np.count_nonzero(data["outcomes"] == "horizon")
                excursion = (f" · max Δρ {data['peak_excursion']:.3g}"
                             if data.get("drift_horizon_fraction") is not None else "")
                weight = data["retained_rate_s"]
                done = np.isin(data["outcomes"], ("passing", "trapped", "axis", "thermal", "lcfs", "horizon"))
                progress = f" · {weight[done].sum()/weight.sum():.0%} of retained rate tracked" if weight.sum() else ""
                parts.append(f"NBI {i + 1} · {data.get('ray_count', 0)} rays · {np.count_nonzero(~pending)}/{len(pending)} markers processed{progress}"
                             + (f" · {unresolved} unresolved" if unresolved else "")
                             + (f" · {crossings} LCFS" if crossings else "")
                             + (f" · {timed_out} at horizon" if timed_out else "") + excursion)
                tracking = data.get("gc_tracking") or {}
                if tracking.get("method") == "hybrid_gc":
                    reasons = tracking["fallback_reasons"]
                    summary = ", ".join(f"{gc_fallback_label(reason)} {count}" for reason, count in sorted(reasons.items()))
                    parts.append(f"NBI {i + 1} · {tracking['averaged_markers']} markers averaged · "
                                 f"{sum(reasons.values())} direct fallbacks" + (f" ({summary})" if summary else ""))
                orbit = data.get("active_orbit")
                if orbit:
                    phase, _, reason = orbit["stage"].partition(":")
                    stage = f"Direct fallback ({gc_fallback_label(reason)})" if reason else GC_PROGRESS.get(phase, "Integrating")
                    parts.append(f"NBI {i + 1} · {stage} marker {orbit['marker']} ({orbit['energy_keV']:g} keV) · "
                                 f"{orbit['elapsed_s'] * 1e3:.3g}/{orbit['horizon_s'] * 1e3:.3g} ms")
            elif i in self.workers and i not in self.errors:
                parts.append(f"NBI {i + 1} · Preparing markers and equilibrium")
        if self.state in ("stopping", "stopped", "failed"):
            parts.append("Partial result")
        if self.app.last_result is not self.snapshot:
            parts.append("Earlier operating point")
        parts.extend(f"NBI {i + 1} {error}" for i, error in self.errors.items())
        self.status.configure(text=" | ".join(parts))
        if self.app.last_result is not None and self.app.last_result.beam_feedback_fit is not None \
                and not self.fitted_tracker_available:
            parts.append("Tracking the active fitted equilibrium requires the updated BeamPlasma worker")
            self.status.configure(text=" | ".join(parts))
        self.start_button.configure(state="normal" if self.state == "paused" or
                                    (not self.workers and self._can_track(self.app.last_result)) else "disabled")
        self.pause_button.configure(state="normal" if self.state == "running" else "disabled")
        self.stop_button.configure(state="normal" if self.state in ("running", "paused") else "disabled")

    def draw(self, *, immediate=False):
        fig = self.figure
        fig.clear()
        fig.set_layout_engine("constrained")
        if self.workers or self.state in ("stopped", "failed"):
            fig.suptitle("Partial tracking results", fontsize=10)
        view = self.view.get()
        if view == "Comparison":
            self.comparison_selector.pack(before=self.plot_holder, pady=(0, 4))
            comparison = self.comparison_view.get()
            if comparison == "Density and pressure":
                self._draw_moment_comparison(fig)
            elif comparison == "Energy and velocity":
                self._draw_energy_velocity_comparison(fig)
            elif comparison == "Current and NBCD":
                self._draw_current_comparison(fig.add_subplot(111))
            else:
                self._draw_comparison(fig.add_subplot(211))
                self._draw_radial_comparison(fig.add_subplot(212))
        elif view == "Orbits":
            self.comparison_selector.pack_forget()
            self._draw_orbits(fig)
        elif view == "Energy–pitch":
            self.comparison_selector.pack_forget()
            for index in range(2):
                data = self.data[index]
                self._draw_single(fig.add_subplot(2, 2, index + 1), fig, view, data, index)
                self._draw_radial_energy(fig.add_subplot(2, 2, index + 3), data, index)
        else:
            self.comparison_selector.pack_forget()
            columns = 2 if view in ("Births", "Pressure", "Residence") else 1
            for index in range(2):
                data = self.data[index]
                if columns == 1:
                    ax = fig.add_subplot(1, 2, index + 1)
                    self._draw_single(ax, fig, view, data, index)
                    continue
                for column in range(2):
                    ax = fig.add_subplot(2, 2, column * 2 + index + 1)
                    if "fields" not in data:
                        self._empty(ax, index)
                    elif view == "Births" and column == 1:
                        for values, label in zip(data["radial"], ("Raw", "Retained")):
                            ax.stairs(values, data["radial_edges"], label=label)
                        ax.set(title=f"NBI {index + 1} radial births", xlabel="Volume radius",
                               ylabel="Birth rate [m⁻³ s⁻¹]")
                        ax.legend()
                    elif view == "Births" and "raw_rate_s" in data:
                        self._draw_birth_markers(ax, fig, data, index)
                    else:
                        key, label = (("raw_birth", "Raw birth rate [m⁻³ s⁻¹]") if view == "Births"
                                      else ("density", "Fast-ion density [m⁻³]") if view == "Residence" and column == 0
                                      else ("j_phi", "Fast-ion toroidal current [A m⁻²]") if view == "Residence"
                                      else ("p_parallel", "Parallel pressure [Pa]") if column == 0
                                      else ("p_perp", "Perpendicular pressure [Pa]"))
                        self._draw_map(ax, fig, data, key, label, index)
        if immediate:
            self.canvas.draw()
        else:
            self.canvas.draw_idle()

    def _empty(self, ax, index):
        ax.set_axis_off()
        reason = self.errors.get(index)
        if reason is None:
            reason = ("BeamPlasma tracking module unavailable" if not self.tracker_available else
                      "Waiting for worker" if index in self.workers else "No tracking data")
        ax.text(.5, .5, f"NBI {index + 1}\n{reason}", transform=ax.transAxes,
                ha="center", va="center", wrap=True)

    @staticmethod
    def _cross_section(ax, data):
        ax.plot(*data["lcfs"], color="0.35", lw=1)
        ax.plot(*data["axis"], marker="+", color="0.25")
        ax.set(xlabel="R [m]", ylabel="Z [m]", aspect="equal")

    def _draw_map(self, ax, fig, data, key, label, index):
        values = data["fields"][key]
        mesh = ax.pcolormesh(data["r_edges"], data["z_edges"], np.ma.masked_where(values == 0, values),
                             cmap="viridis")
        fig.colorbar(mesh, ax=ax, label=label)
        self._cross_section(ax, data)
        ax.set_title(f"NBI {index + 1}")

    def _draw_single(self, ax, fig, view, data, index):
        if not data or (view != "Progress" and "fields" not in data):
            self._empty(ax, index)
            return
        ax.set_title(f"NBI {index + 1}")
        if view == "Energy–pitch":
            mesh = ax.pcolormesh(data["pitch_edges"], data["energy_edges"], data["phase_space"], cmap="viridis")
            fig.colorbar(mesh, ax=ax, label="Particles per bin")
            ax.set(xlabel="Signed pitch along B", ylabel="Energy [keV]")
            return
        if "raw_rate_s" in data:
            self._draw_birth_markers(ax, fig, data, index, progress=True)
            return
        self._cross_section(ax, data)
        for component in np.unique(data["component"]):
            selected = data["component"] == component
            markers = data["markers"]
            face = f"C{component % 10}"
            outcomes = data["outcomes"]
            pending = selected & (outcomes == "pending")
            complete = selected & np.isin(outcomes, ("axis", "passing", "trapped", "thermal", "horizon"))
            rejected = selected & np.isin(outcomes, ("rejected", "unresolved", "lcfs"))
            tracking = selected & (outcomes == "tracking")
            ax.scatter(*markers[pending].T, marker="o", s=18, edgecolors=face, facecolors="none")
            ax.scatter(*markers[complete].T, marker="o", s=18, c=face)
            ax.scatter(*markers[tracking].T, marker="o", s=40, edgecolors="black", facecolors=face)
            ax.scatter(*markers[rejected].T, marker="o", s=18, edgecolors=face, facecolors="none", alpha=.28)
            ax.scatter([], [], marker="o", s=18, c=face,
                       label=f"{data['component_energy_keV'][component]:g} keV")
        if len(data["component"]):
            ax.legend(loc="upper right", fontsize=8)
        ax.text(.02, .02, "Open pending · Outlined active · Filled tracked · Faded excluded",
                transform=ax.transAxes, fontsize=7)

    def _draw_birth_markers(self, ax, fig, data, index, *, progress=False):
        self._cross_section(ax, data)
        ax.set_title(f"NBI {index + 1}")
        maximum = max((item["raw_rate_s"].max(initial=0) for item in self.data if "raw_rate_s" in item),
                      default=0)
        if maximum <= 0:
            ax.text(.5, .5, "No weighted births", ha="center", transform=ax.transAxes)
            return
        weights = data["raw_rate_s"] / maximum
        cmap = colormaps["viridis"]
        if progress:
            outcomes = data["outcomes"]
            for selected, symbol, size, label in (
                (outcomes == "pending", "o", 18, "Pending"),
                (outcomes == "tracking", "D", 32, "Active"),
                (np.isin(outcomes, ("axis", "passing", "trapped", "thermal", "horizon")), ".", 22, "Tracked"),
                (np.isin(outcomes, ("rejected", "unresolved", "lcfs")), "x", 18, "Excluded or lost"),
            ):
                if symbol == "o":
                    ax.scatter(*data["markers"][selected].T, marker=symbol, s=size,
                               facecolors="none", edgecolors=cmap(weights[selected]), label=label)
                else:
                    ax.scatter(*data["markers"][selected].T, marker=symbol, s=size,
                               c=cmap(weights[selected]), label=label)
            ax.legend(loc="upper right", fontsize=7)
        else:
            order = np.argsort(weights)
            ax.scatter(*data["markers"][order].T, s=12, c=cmap(weights[order]), linewidths=0)
        fig.colorbar(ScalarMappable(norm=Normalize(0, 1), cmap=cmap), ax=ax,
                     label="Birth rate / strongest marker")

    def _draw_orbits(self, fig):
        axes = fig.subplots(2, 2)
        for index, data in enumerate(self.data):
            for row, kind in enumerate(("passing", "trapped")):
                ax = axes[row, index]
                if not data:
                    self._empty(ax, index)
                    continue
                self._cross_section(ax, data)
                mode = track_method_label(data)
                ax.set_title(f"NBI {index + 1} · {mode} · {kind}")
                paths = data.get("orbits", {}).get(kind, ())
                for orbit in paths:
                    line, = ax.plot(*orbit["rz_m"].T, lw=1.1,
                                    label=f"#{orbit['marker']} · {orbit['energy_keV']:g} keV")
                    ax.plot(*orbit["rz_m"][0], marker=".", color=line.get_color())
                if paths:
                    ax.legend(fontsize=7)
                else:
                    message = ("No classifiable trajectory yet" if "orbits" in data
                               else "Orbit samples require the updated BeamPlasma tracker")
                    ax.text(.5, .06, message, ha="center", transform=ax.transAxes, fontsize=8,
                            bbox=dict(facecolor=ax.get_facecolor(), edgecolor="none", alpha=.85))

    def _draw_radial_energy(self, ax, data, index):
        if "radial_moments" not in data:
            self._empty(ax, index)
            return
        ax.stairs(radial_mean_energy(np.asarray(data["radial_moments"])), data["radial_edges"],
                  baseline=None, color=f"C{index}")
        ax.set(title=f"NBI {index + 1} radial mean energy", xlabel="Volume radius",
               ylabel="Mean energy [keV]", xlim=(0, 1))
        ax.grid(alpha=.25)

    def _draw_comparison(self, ax):
        finished = [data for data in self.data if "ledger" in data]
        if not finished or self.snapshot is None:
            ax.set_axis_off()
            ax.text(.5, .5, "Start tracking to compare heating with the solved operating point.",
                    transform=ax.transAxes, ha="center")
            return
        op = self.snapshot.op
        channels = ["electron_W", "ion_W", "thermalization_W"]
        labels = ["Electrons", "Ions", "At thermal cutoff"]
        if any(data.get("drift_horizon_fraction") is not None for data in finished):
            channels += ["lcfs_W", "horizon_W"]
            labels += ["LCFS crossing", "At time limit"]
        tracked = np.array([sum(data["ledger"][key] for data in finished) for key in channels]) / 1e6
        ax.bar(np.arange(len(labels)) + .17, tracked, .34, label="Track after prompt loss")
        ax.bar(np.arange(2) - .17, [op.P_e_w / 1e6, op.P_i_w / 1e6], .34,
               label="Operating point with CX and delayed loss settings")
        ax.set(xticks=np.arange(len(labels)), xticklabels=labels, ylabel="Power [MW]")
        ax.legend()
        summaries = [sum(data["ledger"][key] for data in finished) for key in ("dt_reactions_s", "dd_reactions_s")]
        torque = sum(np.sum(data["fields"]["torque"] * data["volume"]) for data in finished)
        closed = sum(sum(data["ledger"][key] for key in ("electron_W", "ion_W", "thermalization_W", "unresolved_W", "lcfs_W", "horizon_W"))
                     for data in finished)
        remaining = sum(data["ledger"]["retained_W"] for data in finished) - closed
        ax.set_title(f"Track beam-target D–T {summaries[0]:.3g}/s · D–D {summaries[1]:.3g}/s\n"
                     f"Drag torque {torque:.3g} N m · Unprocessed retained power {max(remaining, 0):.3g} W")


    def _draw_radial_comparison(self, ax):
        finished = [data for data in self.data if "radial_heat" in data]
        if not finished or self.snapshot is None:
            ax.set_axis_off()
            return
        edges = finished[0]["radial_edges"]
        volume = finished[0]["shell_volume"]
        track = sum(data["radial_heat"] for data in finished)
        components = self.snapshot.model.beam_components()
        for index, (channel, label) in enumerate((("e", "Electron"), ("i", "Ion"))):
            ax.stairs(track[index], edges, color=f"C{index}", label=f"{label} Track")
            bins = self.app._nbi_heating_bins(self.snapshot, components, edges, channel)
            if bins is not None:
                ax.stairs(bins * 1e6 / volume, edges, color=f"C{index}", linestyle="--",
                          label=f"{label} operating point")
        ax.set(xlabel="Volume radius", ylabel="Heating [W m⁻³]")
        ax.legend(ncol=2, fontsize=8)


    def _draw_energy_velocity_comparison(self, fig):
        axes = fig.subplots(2, 1, sharex=True)
        for ax, title, unit in zip(axes, ("Mean fast-ion energy", "Mean parallel velocity along B"),
                                   ("keV", "km/s")):
            ax.set(title=title, ylabel=unit, xlim=(0, 1))
            ax.grid(alpha=.25)
        axes[-1].set_xlabel("Volume radius")
        if self.snapshot is None:
            axes[0].text(.5, .5, "Start a Track run to compare with the operating point.",
                         ha="center", transform=axes[0].transAxes)
            return
        if self.reference_moments is None:
            self.reference_moments = self.app._fast_ions(self.snapshot)
        reference = self.reference_moments
        grid = reference.grids.get("deposition_rho")
        if grid is not None:
            rho = grid.coordinates[0].values
            energy = reference.quantities["reconstructed.total.profile.mean_energy"].values
            if energy is not None:
                axes[0].plot(rho, np.asarray(energy, dtype=float), "--", label="Operating point")
            density = reference.quantities["reconstructed.total.profile.density"].values
            current = self.app._current_drive(self.snapshot)
            if density is not None and current is not None and len(current.j_fast_per_beam):
                plasma = self.snapshot.model.plasma
                density = np.interp(current.rho, rho, np.asarray(density, dtype=float), left=np.nan, right=np.nan)
                flux = np.sum(current.j_fast_per_beam, axis=0) * plasma.ip_sign * plasma.bt_sign / physics.E_CHARGE
                axes[1].plot(current.rho, _population_mean(flux, density) / 1e3, "--",
                             label="Operating point · NBCD streaming proxy")
        tracked = [data for data in self.data if "radial_moments" in data]
        if tracked:
            moments = sum(data["radial_moments"] for data in tracked)
            edges = tracked[0]["radial_edges"]
            axes[0].stairs(radial_mean_energy(moments), edges, baseline=None, label="Track")
            if all("radial_parallel_flux" in data for data in tracked):
                flux = sum(data["radial_parallel_flux"] for data in tracked)
                axes[1].stairs(_population_mean(flux, moments[0]) / 1e3, edges, baseline=None, label="Track")
            else:
                axes[1].text(.5, .08, "Track velocity requires the updated BeamPlasma tracker",
                             ha="center", transform=axes[1].transAxes, fontsize=8)
        for ax in axes:
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=8)

    def _draw_current_comparison(self, ax):
        ax.set(title="Co-current-positive toroidal current density", xlabel="Volume radius",
               ylabel="Current density [kA m⁻²]", xlim=(0, 1))
        ax.axhline(0, color=".6", lw=.6)
        ax.grid(alpha=.25)
        if self.snapshot is None:
            ax.text(.5, .5, "Start a Track run to compare with the operating point.",
                    ha="center", transform=ax.transAxes)
            return
        current = self.app._current_drive(self.snapshot)
        if current is not None:
            if len(current.j_fast_per_beam):
                ax.plot(current.rho, np.sum(current.j_fast_per_beam, axis=0) / 1e3, "--",
                        label="Operating point · unshielded FI")
            ax.plot(current.rho, np.asarray(current.j_nb) / 1e3, "--",
                    label="Operating point · shielded NBCD")
        tracked = [data for data in self.data if "radial_moments" in data]
        if tracked and all("radial_j_phi" in data for data in tracked):
            edges = np.asarray(tracked[0]["radial_edges"])
            j_phi = sum(data["radial_j_phi"] for data in tracked) * self.snapshot.model.plasma.ip_sign
            ax.stairs(j_phi / 1e3, edges, baseline=None, label="Track · unshielded FI streaming")
            if current is not None and len(current.shielding) == len(current.rho):
                centres = (edges[:-1] + edges[1:]) / 2
                shielding = np.interp(centres, current.rho, current.shielding)
                ax.stairs(j_phi * shielding / 1e3, edges, baseline=None,
                          label="Track · operating-point shielding")
        elif tracked:
            ax.text(.5, .08, "Track current requires the updated BeamPlasma tracker",
                    ha="center", transform=ax.transAxes, fontsize=8)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=8)

    def _draw_moment_comparison(self, fig):
        tracked = [data for data in self.data if "radial_moments" in data]
        if self.snapshot is None:
            ax = fig.add_subplot(111)
            ax.set_axis_off()
            ax.text(.5, .5, "Start a Track run to compare density and pressure.", ha="center")
            return
        if self.reference_moments is None:
            self.reference_moments = self.app._fast_ions(self.snapshot)
        reference = self.reference_moments
        grid = reference.grids.get("deposition_rho")
        if any(data.get("drift_horizon_fraction") is not None for data in tracked):
            partial = "Partial · " if self.workers or self.state in ("stopped", "failed") else ""
            fig.suptitle(partial + "Finite-horizon GC residence and reconstructed operating point", fontsize=10)
        if tracked:
            density, parallel, perpendicular = sum(data["radial_moments"] for data in tracked)
            profiles = (density, parallel, perpendicular, (parallel + 2 * perpendicular) / 3)
        else:
            profiles = [None] * 4
        for ax, key, label, unit, scale, profile in zip(
            fig.subplots(2, 2).flat,
            ("density", "pressure_parallel", "pressure_perpendicular", "pressure_kinetic"),
            ("Fast-ion density", "Parallel pressure", "Perpendicular pressure", "Scalar kinetic pressure"),
            ("10¹⁹ m⁻³", "kPa", "kPa", "kPa"), (1e19, 1e3, 1e3, 1e3), profiles,
        ):
            quantity = reference.quantities[f"reconstructed.total.profile.{key}"]
            if grid is not None and quantity.values is not None:
                ax.plot(grid.coordinates[0].values, np.asarray(quantity.values) / scale,
                        linestyle="--", label="Profiles → Fast Ions")
            if profile is not None:
                ax.stairs(profile / scale, tracked[0]["radial_edges"], label="Track")
            ax.set(title=label, xlabel="Volume radius", ylabel=unit, xlim=(0, 1))
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=8)
