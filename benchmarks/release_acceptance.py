#!/usr/bin/env python3
"""Exercise the HI-FNS rail, solved diagnostics and persistence in real Tk.

From the checkout run, for example:
    xvfb-run -a -s '-screen 0 1920x1080x24' python -m benchmarks.release_acceptance
"""
import argparse
from copy import deepcopy
from dataclasses import asdict
import json
import logging
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np
from PIL import ImageGrab

import hi_fns_app as gui
from benchmarks import preset_scan
from hotjass import physics

DIMENSIONS = ((1360, 880), (1920, 1080))
OP_TABS = ("Dashboard", "Beam", "Profiles", "Current",
           "Fusion", "Power", "Assumptions", "References")
SCAN_TABS = ("Scan", "Summary")
DRAFT_GEOMETRY = {
    "plasma.major_radius": 1.2, "plasma.minor_radius": .35,
    "plasma.elongation": 1.5, "plasma.toroidal_field": -2, "plasma.plasma_current_MA": -.7,
    "plasma.central_density": 8e19, "plasma.n_e_min": 7.5e19, "plasma.n_e_max": 8.5e19,
    "plasma.tauE_e": .08, "plasma.tauE_i": .08, "aux.p_ecrh_MW": .4, "aux.ecrh_f_e": .6,
}


def model_state(model):
    return asdict(model.plasma), list(map(asdict, model.beams))


def read_json(path):
    def invalid_constant(constant):
        raise AssertionError(f"Non-standard JSON constant: {constant}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=invalid_constant)


class Acceptance:
    def __init__(self, work, screenshots, *, short_scan=False):
        self.work = work
        self.screenshots = screenshots
        self.settings = work / "settings.json"
        gui.SETTINGS_PATH = self.settings
        self.app = gui.HIJassApp()
        self.callbacks = []
        self.dialog_warnings = []
        self.aspect_warnings = []
        self.app.report_callback_exception = lambda *args: self.callbacks.append(args)
        gui.messagebox.showwarning = lambda *args, **kwargs: self.dialog_warnings.append(args)
        self.current_calls = []
        current = gui.HotJassModel.current_drive

        def track_current(model, op=None):
            self.current_calls.append(op)
            return current(model, op)

        gui.HotJassModel.current_drive = track_current
        if short_scan:
            scan = gui.HotJassModel.density_scan

            def short_density_scan(model, n_e=None):
                if n_e is None:
                    n_e = np.linspace(model.plasma.n_e_min, model.plasma.n_e_max, 5)
                return scan(model, n_e)

            gui.HotJassModel.density_scan = short_density_scan

        class AspectLog(logging.Handler):
            def emit(handler, record):
                if "Ignoring fixed" in record.getMessage():
                    self.aspect_warnings.append(record.getMessage())

        logging.getLogger("matplotlib").addHandler(AspectLog())
        self.pump()

    def pump(self):
        self.app.update()
        assert not self.callbacks, self.callbacks
        assert not self.aspect_warnings, self.aspect_warnings

    def solved(self, previous=None):
        deadline = time.monotonic() + 180
        while self.app._running or self.app.last_result is previous:
            self.pump()
            assert not self.app.status.cget("text").startswith("Error"), self.assumptions()
            assert time.monotonic() < deadline, self.app.status.cget("text")
            time.sleep(.015)
        return self.app.last_result

    def edit(self, values):
        for key, value in values.items():
            self.app._set_entry(key, value)

    def effective(self):
        model = gui.HotJassModel()
        errors = self.app._apply_inputs(model)
        assert not errors, errors
        return model

    def dialog(self, method, chooser, path):
        with patch.object(gui.filedialog, chooser, return_value=str(path)):
            method()

    def assumptions(self):
        return self.app.assump_box.get("1.0", "end")

    def tab(self, name):
        app = self.app
        mode, tabs = ("Scan", app.tv_scan) if name in SCAN_TABS else ("Operating point", app.tv_op)
        app.mode_toggle._buttons_dict[mode].invoke()
        tabs._segmented_button._buttons_dict[name].invoke()
        self.pump()
        assert tabs.get() == name
        return tabs.tab(name)

    def invalid(self, expected):
        before = self.app.last_result
        assert self.app._run() is False
        message = self.app.status.cget("text")
        assert message.startswith("Invalid:") and expected in message, message
        assert self.app.last_result is before and not self.app._running

    def capture(self, label):
        if self.screenshots is not None:
            app = self.app
            x, y = app.winfo_rootx(), app.winfo_rooty()
            w, h = app.winfo_width(), app.winfo_height()
            ImageGrab.grab((x, y, x + w, y + h)).save(self.screenshots / f"{label}-{w}x{h}.png")

    def close(self):
        self.pump()
        # Invoke the command registered for an actual window-manager close.
        self.app.tk.call(self.app.protocol("WM_DELETE_WINDOW"))


def presets(test):
    app = test.app
    assert app.active_device == "NEW MACHINE" and app.last_result is None and not app._running
    assert "PONTE" in app.preset_buttons and "DANTE" not in app.preset_buttons
    assert app.preset_buttons["PONTE"].cget("text") == "PONTE"
    previous = None
    for name, _ in preset_scan.MACHINES:
        test.edit(dict.fromkeys(app.entries, "999"))
        for var, value in (
            (app.confinement_var, "Fixed tauE (input)"),
            (app.orbit_model_var, "ST orbits - mean-shift (arbitrary A)"),
            (app.cx_model_var, "Penetration (n0_LCFS/ne)"),
            (app.rotation_model_var, "Momentum balance"),
            (app.orbit_var, False), (app.profile_var, False),
            (app.alpha_var, False), (app.equip_var, False),
            (app.beam_beam_var, True), (app.cm_energy_var, True),
            (app.shine_var_0, "Manual"), (app.shine_var_1, "Manual"),
            (app.beam_dir_var_0, "counter"), (app.beam_dir_var_1, "counter"),
        ):
            var.set(value)
        old_model = model_state(previous.model) if previous else None
        app.preset_buttons[name].invoke()
        result = test.solved(previous)
        baseline = preset_scan.desktop_model(preset_scan.ROOT / "hi_fns_app.py", name)
        assert result.device == name and result.op.feasible, (name, result.op.infeasible_reason)
        assert model_state(result.model) == model_state(baseline)
        assert model_state(test.effective()) == model_state(baseline)
        if previous:
            assert model_state(previous.model) == old_model
        assert app._current_cache is None and not test.current_calls
        print(f"{name}: stateful preset reset and real Run passed", flush=True)
        previous = result


def legacy_preset(test):
    app = test.app
    app._apply_preset("DANTE")
    first = test.solved()
    assert first.device == first.original_preset == "PONTE"
    assert "Device: PONTE" in test.assumptions()
    assert app._summary_parameters(first).startswith("Device: PONTE")
    original = app._config_document()
    assert original["schema_version"] == 1
    assert original["machine_name"] == original["original_preset"] == "PONTE"
    app._save_settings()
    old_settings = read_json(test.settings)
    old_settings.update(_active_device="DANTE", _original_preset="DANTE")
    old_settings["plasma.q0"] = "0.91"
    (test.work / "legacy-settings.json").write_text(json.dumps(old_settings), encoding="utf-8")

    path = test.work / "legacy-config.json"
    for name, preset, expected_name, expected_preset in (
        ("DANTE", "DANTE", "PONTE", "PONTE"),
        ("DANTE study", "DANTE", "DANTE study", "PONTE"),
        ("DANTE", None, "DANTE", None),
    ):
        legacy = deepcopy(original)
        legacy.update(machine_name=name, original_preset=preset)
        legacy["inputs"]["plasma"]["q0"] = .83
        path.write_text(json.dumps(legacy), encoding="utf-8")
        test.dialog(app._load_config, "askopenfilename", path)
        assert app.last_result is first and not app._running
        assert (app.active_device, app._original_preset) == (expected_name, expected_preset)
        test.dialog(app._save_config, "asksaveasfilename", path)
        saved = read_json(path)
        assert saved["schema_version"] == 1 and saved["machine_name"] == expected_name
        assert saved.get("original_preset") == expected_preset
        assert saved["inputs"] == legacy["inputs"]

    record_path = test.work / "legacy-ponte-record.json"
    test.dialog(app._export_json, "asksaveasfilename", record_path)
    record = read_json(record_path)
    assert record["device"] == record["original_preset"] == "PONTE"
    record["device"] = "DANTE"
    del record["original_preset"]
    record_path.write_text(json.dumps(record), encoding="utf-8")
    test.dialog(app._import_json, "askopenfilename", record_path)
    imported = test.solved(first)
    assert imported.device == imported.original_preset == "PONTE"
    assert model_state(imported.model) == model_state(first.model)

    record["original_preset"] = None
    record_path.write_text(json.dumps(record), encoding="utf-8")
    test.dialog(app._import_json, "askopenfilename", record_path)
    custom = test.solved(imported)
    assert custom.device == "DANTE" and custom.original_preset is None
    print("Legacy DANTE configuration and run record migrated; explicit custom names preserved", flush=True)


def legacy_preset_restart(test):
    result = test.solved()
    assert result.device == result.original_preset == "PONTE"
    assert result.model.plasma.q0 == .91
    test.app._save_settings()
    saved = read_json(test.settings)
    assert saved["_active_device"] == saved["_original_preset"] == "PONTE"
    assert saved["plasma.q0"] == "0.91"
    print("Legacy DANTE session resumed as PONTE with its edited input intact", flush=True)


def power_and_current(test, result):
    app = test.app
    op, model = result.op, result.model
    useful = op.P_delayed_loss_w + op.P_e_w + op.P_i_w
    injected_error = abs(op.P_NB_total_w - (op.P_shine_w + op.P_orbit_loss_w + op.P_cx_loss_w + useful))
    birth_error = abs(op.P_useful_w - useful)
    assert op.P_delayed_loss_w > 0.0 and max(injected_error, birth_error) < 1e-6
    edges = np.linspace(0, 1, 26)
    totals = np.zeros(len(model.beams))
    for j, (line, beam) in enumerate(model.beam_components()):
        totals[line] += app._deposition_power_bins(op, beam, j, result.volume_m3, edges).sum()
    np.testing.assert_allclose(totals, [row[-2] for row in app._beamline_power_stages(result)],
                               rtol=1e-12, atol=1e-11)
    radial_error = abs(totals.sum() * 1e6 - op.P_useful_w)
    assert radial_error < 1e-6
    for beam in model.beams:
        offsets = physics.beam_ray_bundle(beam.beam_width_m, beam.beam_height_m, model.plasma.minor_radius)
        assert abs(sum(offsets[-1]) - 1) < 1e-14 and len(offsets[-1]) > 1

    current = app._current_cache[1]
    direct = model.current_drive(op)
    assert asdict(current) == asdict(direct)
    closure = abs(current.I_p_A - current.I_nb_A - current.I_bs_A - current.I_ind_A)
    assert closure < 1e-8
    quantities = app._scientific_result(result).quantities
    line_i, line_j, efficiency = (np.asarray(quantities[f"beamline.{key}"].values)
                                  for key in ("nbi_current", "nbi_current_density", "nbi_efficiency"))
    np.testing.assert_allclose(line_j.sum(axis=0), current.j_nb)
    np.testing.assert_allclose(line_i.sum(), current.I_nb_A)
    area = result.volume_m3 / (2 * np.pi * model.plasma.major_radius)
    for i, beam in enumerate(model.beams):
        integrated = area * physics.profile_volume_average(line_j[i], np.asarray(current.rho))
        np.testing.assert_allclose(integrated, line_i[i], rtol=1e-12, atol=1e-8)
        expected = line_i[i] * model.plasma.major_radius * current.n_line_m3 / (1e26 * beam.power_MW)
        np.testing.assert_allclose(efficiency[i], expected, rtol=1e-12, atol=1e-12)
    print(f"Power closure {injected_error:.3g} W, birth closure {birth_error:.3g} W, "
          f"radial birth error {radial_error:.3g} W, current closure {closure:.3g} A", flush=True)


def selector(parent, options):
    for child in parent.winfo_children():
        if isinstance(child, gui.ctk.CTkSegmentedButton) and tuple(child.cget("values")) == options:
            return child
        found = selector(child, options)
        if found is not None:
            return found
    return None


def equal_scales(axes):
    for ax in axes:
        origin, corner = ax.transData.transform([[0, 0], [1, 1]])
        assert ax.get_adjustable() == "box"
        assert np.isclose(abs(corner[0] - origin[0]), abs(corner[1] - origin[1]), rtol=1e-12)


def check_layout(test):
    app = test.app
    sections = {s._title: s for s in app.rail.winfo_children() if isinstance(s, gui.CollapsibleSection)}
    for width, height in DIMENSIONS:
        app.geometry(f"{width}x{height}+0+0")
        for beam in ("NBI-1", "NBI-2"):
            for name, section in sections.items():
                if section._expanded != (name == beam):
                    section.toggle()
            test.pump()
            body = sections[beam].body
            assert not any(isinstance(w, gui.ctk.CTkOptionMenu) for w in body.winfo_children())
            for row in range(body.grid_size()[1]):
                widgets = sorted(body.grid_slaves(row=row), key=lambda w: w.winfo_x())
                if len(widgets) == 2:
                    left, right = widgets
                    assert left.winfo_x() + left.winfo_width() <= right.winfo_x(), (beam, row)
        app.rail._parent_canvas.yview_moveto(0)
        dep = test.tab("Beam")
        views = selector(dep, ("Geometry", "Deposition and spectra"))
        views._buttons_dict["Geometry"].invoke()
        test.pump()
        assert (app.winfo_width(), app.winfo_height()) == (width, height)
        equal_scales(app.dep_fig.axes)
        top, poloidal = app.dep_fig.axes
        assert len(poloidal.collections) >= 4 and len(top.patches) >= 3
        assert all("tilt" in entry.get_text() or entry.get_text() == "Magnetic axis"
                   for entry in poloidal.get_legend().get_texts())
        test.capture("beam-geometry")
        views._buttons_dict["Deposition and spectra"].invoke()
        test.pump()
        assert any("beam axis, full energy" in ax.get_title() for ax in app.dep_fig.axes)

        flow = test.tab("Power")
        options = ("all", "waterfall", "sankey", "pie")
        for view in options:
            selector(flow, options)._buttons_dict[view].invoke()
            test.pump()
            assert len(app.pf_fig.axes) == (3 if view == "all" else 1)
            assert all("unavailable" not in text.get_text().lower() for ax in app.pf_fig.axes for text in ax.texts)
            if view == "all":
                test.capture("power-flow")
        for name in (*OP_TABS, *SCAN_TABS):
            test.tab(name)
            assert app.result_input_notice.winfo_ismapped()
            if name in ("Current", "Profiles", "Summary"):
                test.capture(name.lower())
        print(f"{width} × {height}: ten tabs, beam controls, equal geometry scales and four Power Flow views passed",
              flush=True)


def workflow(test):
    app = test.app
    assert app.active_device == "NEW MACHINE" and not app._running and app.last_result is None
    assert app.tv_op.get() == "Beam" and app.dep_view_var.get() == "Geometry"
    test.invalid("R0 [m] is required")
    draft_path = test.work / "draft.json"
    test.dialog(app._save_config, "asksaveasfilename", draft_path)
    assert read_json(draft_path)["inputs"]["plasma"]["major_radius"] is None
    test.dialog(app._load_config, "askopenfilename", draft_path)
    assert not app._running and app.last_result is None

    test.edit(DRAFT_GEOMETRY | {
        "plasma.tauE_enhancement": .1, "plasma.q0": .83, "plasma.delayed_loss_factor": .5,
        "plasma.density_peaking": .1, "plasma.temp_peaking": .4, "plasma.temp_peaking_i": -2,
        "plasma.deuterium_fraction": .1, "plasma.tritium_fraction": .4,
        "plasma.tauE_e": "", "plasma.tauE_i": "",
        "models.cx_n0_over_ne": -.1, "models.tau_phi_over_tauEi": "",
        "beam0.species": "D", "beam0.power_MW": .45, "beam0.beam_energy_keV": 65,
        "beam0.frac_full": 60, "beam0.frac_half": 30, "beam0.frac_third": 10.005,
        "beam0.tangent_R_m": 1.15, "beam0.beam_width_m": .06,
        "beam0.beam_height_m": .08, "beam0.vertical_angle_deg": 6,
        "beam1.species": "T", "beam1.power_MW": .25, "beam1.beam_energy_keV": 80,
        "beam1.tangent_R_m": 1.1, "beam1.tangent_Z_m": .03,
        "beam1.beam_width_m": .08, "beam1.beam_height_m": .1, "beam1.vertical_angle_deg": -5,
    })
    app.machine_name_var.set("Release D/T check")
    app.confinement_var.set("IPB98(y,2) ELMy H-mode")
    app.orbit_model_var.set("ST orbits - pitch-resolved")
    app.cm_energy_var.set(True)
    app.stopping_selector._dropdown_callback("Suzuki")
    app.beam_dir_var_1.set("counter")
    assert app.entries["plasma.tauE_e"].cget("text_color") != app._entry_text_color

    test.tab("Scan")
    for key, invalid, expected in (
        ("plasma.q0", "NaN", "Assumed q0"),
        ("plasma.n_e_max", 7.5e19, "Scan n_e max"),
        ("beam0.power_MW", -1, "NBI-1 power"),
        ("beam0.frac_third", 10.02, "energy shares must sum"),
        ("aux.ecrh_f_e", 1.2, "ECRH electron fraction"),
        ("beam1.vertical_angle_deg", "inf", "NBI-2 vertical tilt"),
    ):
        old = app.entries[key].get()
        test.edit({key: invalid})
        test.invalid(expected)
        test.edit({key: old})
    app.cx_model_var.set("Manual n0/ne")
    test.invalid("CX n0/ne (manual)")
    app.cx_model_var.set("Manual fraction")
    test.edit({"aux.p_icrh_MW": .2, "aux.icrh_f_e": .8, "aux.icrh_f_i": .5})
    test.invalid("ICRH electron and ion fractions")
    test.edit({"aux.p_icrh_MW": "", "aux.icrh_f_e": "", "aux.icrh_f_i": ""})

    expected = test.effective()
    p, b = expected.plasma, expected.beams
    assert (p.bt_sign, p.ip_sign, p.toroidal_field, p.plasma_current) == (-1., -1., 2., 700_000.)
    assert (p.hydrogen_fraction, p.deuterium_fraction, p.tritium_fraction) == (0., .2, .8)
    assert (p.tauE_enhancement, p.q0, p.delayed_loss_factor, p.cm_energy_correction) == (.1, .83, .5, True)
    assert (b[0].species, b[1].species, b[0].co_current, b[1].co_current) == ("D", "T", True, False)
    assert (b[0].beam_width_m, b[1].beam_height_m, b[1].vertical_angle_deg) == (.06, .1, -5.)
    shares = [beam.power_MW / b[0].power_MW for line, beam in expected.beam_components() if line == 0]
    np.testing.assert_allclose(shares, np.array([60., 30., 10.005]) / 100.005, rtol=1e-14)
    config_path = test.work / "machine.json"
    test.dialog(app._save_config, "asksaveasfilename", config_path)
    config = read_json(config_path)
    assert config["inputs"]["models"]["cx_n0_over_ne"] == -.1
    assert config["inputs"]["plasma"]["deuterium_fraction"] == .1
    app.new_machine_btn.invoke()
    test.dialog(app._load_config, "askopenfilename", config_path)
    assert app._config_document() == config and model_state(test.effective()) == model_state(expected)
    assert not app._running
    test.tab("Dashboard")
    assert app._run()
    first = test.solved()
    assert first.op.feasible and model_state(first.model) == model_state(expected)
    assert first.op.Ti0_keV <= 100 and np.isfinite(first.op.pf_total_w)
    assert not test.current_calls and app._current_cache is None
    test.tab("Current")
    assert test.current_calls == [first.op] and app._current_cache[0] is first
    power_and_current(test, first)
    current_cache = app._current_cache
    assert "Effective normalized thermal H/D/T fractions: 0 / 0.2 / 0.8" in test.assumptions()
    assert "Effective shares: 59.997% at 65 keV" in app._summary_parameters(first)

    bad = deepcopy(config)
    bad["inputs"]["plasma"].update(major_radius=None, q0=21)
    invalid_path = test.work / "invalid.json"
    invalid_path.write_text(json.dumps(bad), encoding="utf-8")
    before = app._input_state()
    test.dialog(app._load_config, "askopenfilename", invalid_path)
    assert "Assumed q0" in app.status.cget("text")
    assert app._input_state() == before and app.last_result is first
    app.machine_name_var.set("Older result check")
    test.edit({"plasma.toroidal_field": 2.3})
    check_layout(test)
    assert app.last_result is first and app._current_cache is current_cache
    record_path = test.work / "record.json"
    test.dialog(app._export_json, "asksaveasfilename", record_path)
    record = read_json(record_path)
    assert record["device"] == first.device and record["mode"] == "Operating point"
    assert record["plasma"]["bt_sign"] == -1 and record["plasma"]["toroidal_field"] == 2
    test.dialog(app._load_config, "askopenfilename", config_path)
    assert app.last_result is first and app._current_cache is current_cache and not app._running
    print("New machine, validation, exact config round trip, stale snapshots and lazy diagnostics passed", flush=True)


def records_and_recovery(test):
    app = test.app
    record_path = test.work / "record.json"
    test.tab("Current")
    test.dialog(app._import_json, "askopenfilename", record_path)
    modern = test.solved()
    assert modern.op.feasible and app._current_cache[0] is modern
    config_path = test.work / "machine.json"
    test.dialog(app._load_config, "askopenfilename", config_path)
    assert model_state(modern.model) == model_state(test.effective())

    record = read_json(record_path)
    for field in ("ip_sign", "bt_sign", "tauE_enhancement", "q0", "delayed_loss_factor", "cm_energy_correction"):
        record["plasma"].pop(field)
    for beam in record["beams"]:
        for field in ("beam_width_m", "beam_height_m", "vertical_angle_deg", "energy_fractions"):
            beam.pop(field)
    legacy_path = test.work / "legacy.json"
    legacy_path.write_text(json.dumps(record), encoding="utf-8")
    test.dialog(app._import_json, "askopenfilename", legacy_path)
    legacy = test.solved(modern)
    p = legacy.model.plasma
    assert app._current_cache[0] is legacy and legacy.op.feasible
    assert (p.bt_sign, p.ip_sign, p.q0, p.delayed_loss_factor, p.tauE_enhancement) == (1., 1., 1., 0., 0.)
    assert not p.cm_energy_correction
    assert all(b.beam_width_m == b.beam_height_m == b.vertical_angle_deg == 0 for b in legacy.model.beams)

    test.dialog(app._load_config, "askopenfilename", config_path)
    test.edit({"plasma.central_density": 1e16, "beam0.power_MW": 100, "beam0.manual_shine_through_fraction": 0})
    app.stopping_selector._dropdown_callback("Manual")
    app.orbit_var.set(False)
    test.tab("Scan")
    assert app._run()
    bad = test.solved(legacy)
    assert bad.mode == "Scan" and not bad.op.feasible and test.dialog_warnings
    assert "feasible: False" in test.assumptions() and app.dash_values["Pf_tot"].cget("text") == "N/A"
    test.tab("Current")
    assert app._current_cache == (bad, None)
    test.dialog(app._load_config, "askopenfilename", config_path)
    test.tab("Scan")
    assert app._run()
    recovered = test.solved(bad)
    assert recovered.op.feasible and recovered.mode == "Scan" and app._last_infeasible_key is None
    assert app._current_cache is None and not app.result_input_notice.winfo_manager()
    test.tab("Current")
    assert app._current_cache[0] is recovered
    print("Modern and legacy records, infeasible results and recovery passed", flush=True)


def expected_restart_config(test):
    expected = read_json(test.work / "machine.json")
    # Aperture dimensions and equilibrium selection reset on startup.
    for beam in ("beam0", "beam1"):
        expected["inputs"][beam].update(beam_width_m=0.0, beam_height_m=0.0)
    expected["controls"].pop("equilibrium", None)
    return expected


def draft_restart(test):
    deadline = time.monotonic() + .3
    while time.monotonic() < deadline:
        test.pump()
        time.sleep(.015)
    assert not test.app._running and test.app.last_result is None
    assert test.app._config_document() == expected_restart_config(test)
    print("Window-manager close and restart preserved an unsolved draft", flush=True)


def restart(test):
    restored = test.solved()
    assert restored.device == "Release D/T check" and restored.op.feasible
    expected = expected_restart_config(test)
    assert test.app._config_document() == expected
    assert model_state(restored.model) == model_state(test.effective())
    print("Window-manager close saved settings and a fresh process resumed the solved inputs", flush=True)


def stopping_layout(test, label):
    app = test.app
    sections = {s._title: s for s in app.rail.winfo_children() if isinstance(s, gui.CollapsibleSection)}
    assert "Losses" not in sections
    assert app.entries["plasma.q0"].master is sections["Plasma"].body
    assert app.stopping_selector.master is sections["Models"].body
    assert app.stopping_selector.cget("values") == list(gui.SHINE_LABEL_TO_MODEL)
    for width, height in DIMENSIONS:
        app.geometry(f"{width}x{height}+0+0")
        for title in ("Models", "NBI-1", "NBI-2"):
            for name, section in sections.items():
                if section._expanded != (name == title):
                    section.toggle()
            app.rail._parent_canvas.yview_moveto(0)
            test.pump()
            assert (app.winfo_width(), app.winfo_height()) == (width, height)
            body = sections[title].body
            menus = [w for w in body.winfo_children() if isinstance(w, gui.ctk.CTkOptionMenu)]
            for menu in menus:
                assert menu._text_label.winfo_width() >= menu._text_label.winfo_reqwidth()
            if title.startswith("NBI"):
                assert not menus
                assert app.entries[f"beam{int(title[-1])-1}.manual_shine_through_fraction"].master is body
            for row in range(body.grid_size()[1]):
                cells = sorted(body.grid_slaves(row=row), key=lambda w: w.winfo_x())
                if len(cells) == 2:
                    left, right = cells
                    assert left.winfo_x() + left.winfo_width() <= right.winfo_x(), (title, row)
            test.capture(f"{title.lower()}-{label}")
    print(f"{label} stopping controls readable at 1360 × 880 and 1920 × 1080", flush=True)


def stopping(test):
    app = test.app
    menu = app.stopping_selector
    app.preset_buttons["TCV"].invoke()
    nominal = test.solved()
    menu._dropdown_callback("Manual")
    fractions = (.17, .31)
    test.edit({f"beam{i}.manual_shine_through_fraction": fraction for i, fraction in enumerate(fractions)})
    assert app._run()
    common = test.solved(nominal)
    assert common.op.feasible
    assert [b.shine_through_model for b in common.model.beams] == ["manual", "manual"]
    np.testing.assert_allclose(common.op.f_capture, [1 - f for f in fractions], atol=1e-14)
    for i in range(2):
        assert app.entries[f"beam{i}.manual_shine_through_fraction"].cget("text_color") == app._entry_text_color
    test.tab("Assumptions")
    stopping_layout(test, "common")

    config = app._config_document()
    config["controls"]["beam0_shine_through"] = "suzuki"
    beam2_power = config["inputs"]["beam1"]["power_MW"]
    config["inputs"]["beam1"]["power_MW"] = 0
    path = test.work / "mixed.json"
    path.write_text(json.dumps(config), encoding="utf-8")
    with patch.object(gui.messagebox, "askyesno") as confirmation:
        test.dialog(app._load_config, "askopenfilename", path)
        confirmation.assert_not_called()
    assert test.app._config_document() == config and menu.get() == "Mixed (legacy)"
    assert not app._running and app.last_result is common
    test.dialog(app._save_config, "asksaveasfilename", path)
    assert read_json(path) == config
    assert app._run()
    mixed_off = test.solved(common)
    assert mixed_off.op.feasible and mixed_off.model.beams[1].power_MW == 0
    assert "NBI stopping model: Mixed (legacy) · NBI-1 Suzuki · NBI-2 Manual" in test.assumptions()
    assert [b.shine_through_model for b in mixed_off.model.beams] == ["suzuki", "manual"]
    assert app.entries["beam0.manual_shine_through_fraction"].cget("text_color") != app._entry_text_color
    assert app.entries["beam1.manual_shine_through_fraction"].cget("text_color") != app._entry_text_color
    with patch.object(gui.messagebox, "askyesno", return_value=False) as confirmation:
        menu._dropdown_callback("Janev")
        confirmation.assert_called_once()
    assert app._config_document() == config and menu.get() == "Mixed (legacy)"
    assert not app.result_input_notice.winfo_manager()
    test.edit({"beam1.power_MW": beam2_power})
    assert app.entries["beam1.manual_shine_through_fraction"].cget("text_color") == app._entry_text_color
    assert app._run()
    mixed = test.solved(mixed_off)
    assert mixed.op.feasible
    assert [(b.shine_through_model, b.manual_shine_through_fraction) for b in mixed.model.beams] == [
        ("suzuki", .17), ("manual", .31)]
    np.testing.assert_allclose(mixed.op.f_capture[1], 1 - fractions[1], atol=1e-14)
    stopping_layout(test, "mixed")

    record = test.work / "mixed-record.json"
    test.dialog(app._export_json, "asksaveasfilename", record)
    with patch.object(gui.messagebox, "askyesno", return_value=True) as confirmation:
        menu._dropdown_callback("Janev")
        confirmation.assert_called_once()
    assert menu.get() == "Janev" and not app.mixed_stopping_note.winfo_manager()
    assert app._config_document()["controls"]["beam0_shine_through"] == "janev_suzuki"
    assert app._config_document()["controls"]["beam1_shine_through"] == "janev_suzuki"
    assert app.last_result is mixed and app.result_input_notice.winfo_manager()
    assert "NBI-1 Suzuki · NBI-2 Manual" in test.assumptions()
    test.dialog(app._import_json, "askopenfilename", record)
    resumed = test.solved(mixed)
    assert menu.get() == "Mixed (legacy)" and model_state(resumed.model) == model_state(mixed.model)
    app._save_settings()
    (test.work / "mixed-settings.json").write_bytes(test.settings.read_bytes())
    with patch.object(gui.messagebox, "askyesno") as confirmation:
        app.preset_buttons["TCV"].invoke()
        confirmation.assert_not_called()
    reset = test.solved(resumed)
    assert menu.get() == "Suzuki" and model_state(reset.model) == model_state(nominal.model)
    print("Common manual fractions, zero-power reactivation, mixed import/export, confirmation and reset passed",
          flush=True)


def stopping_restart(test):
    restored = test.solved()
    assert test.app.stopping_selector.get() == "Mixed (legacy)"
    assert [(b.shine_through_model, b.manual_shine_through_fraction) for b in restored.model.beams] == [
        ("suzuki", .17), ("manual", .31)]
    assert restored.op.feasible and not test.app.result_input_notice.winfo_manager()
    print("Saved mixed stopping session restarted with both models and fractions", flush=True)


def applicability(test):
    app = test.app
    test.edit(DRAFT_GEOMETRY | {
        "plasma.effective_charge": 2, "aux.p_icrh_MW": 100, "aux.icrh_f_e": 0, "aux.icrh_f_i": 1,
    })
    app.alpha_var.set(False)
    assert app._run()
    result = test.solved()
    op = result.op
    assert op.feasible and op.Ti0_keV > 100 and not test.dialog_warnings
    assert np.isnan(op.pf_total_w) and np.isnan(op.neutron_rate_s)
    assert not np.isfinite(result.scan["Pf_tot"]).any()
    assert "exceeds the thermal reactivity fit range" in test.assumptions()
    assert app.dash_values["Pf_tot"].cget("text") == "N/A"
    test.tab("Fusion")
    assert any("N/A" in t.get_text() for ax in app.fusion_fig.axes for t in ax.texts)
    destination = test.work / "fit-limit.json"
    test.dialog(app._export_json, "asksaveasfilename", destination)
    record = read_json(destination)["operating_point"]
    assert record["pf_total_w"] is None and record["neutron_rate_s"] is None
    test.tab("Results")
    q = app.scientific_view.result.quantities["fusion.total_power"]
    assert q.availability == "non_finite" and q.applicability == "outside_range"
    assert "Outside thermal fit range" in app.scientific_view.header.cget("text")
    print(f"Feasible power balance at Ti0={op.Ti0_keV:.4f} keV, outside the D–D fit range. "
          "GUI N/A, scan gaps and strict JSON null passed", flush=True)


def scientific_results(test):
    app = test.app
    test.tab("Results")
    view = app.scientific_view
    assert all(button.cget("state") == "disabled" for button in view.export_buttons.values())
    assert view.copy_button.cget("state") == "disabled"
    assert app._scientific_cache is None and not test.current_calls
    test.tab("Dashboard")
    with patch.object(app, "_run"):
        app._apply_preset("TCV")
    test.edit({"plasma.delayed_loss_factor": 1.0, "beam0.frac_full": 0.0, "beam0.frac_half": 60.0,
               "beam0.frac_third": 40.0, "beam0.vertical_angle_deg": 6})
    saved = test.work / "particle-config.json"
    test.edit({"diagnostics.confinement_multiplier": 4.5, "diagnostics.gas_temperature_K": 310})
    native = app._config_document()
    assert native["diagnostics"]["particle_balance"] == {"confinement_multiplier": 4.5, "gas_temperature_K": 310}
    test.dialog(app._save_config, "asksaveasfilename", saved)
    assert read_json(saved) == native
    legacy = {key: value for key, value in native.items() if key != "diagnostics"}
    legacy_path = test.work / "particle-legacy.json"
    legacy_path.write_text(json.dumps(legacy))
    test.dialog(app._load_config, "askopenfilename", legacy_path)
    assert app._particle_settings() == gui.PARTICLE_DEFAULTS
    bad = deepcopy(native)
    bad["diagnostics"]["particle_balance"]["confinement_multiplier"] = 1001
    legacy_path.write_text(json.dumps(bad))
    test.dialog(app._load_config, "askopenfilename", legacy_path)
    assert app.status.cget("text").startswith("Config not loaded:")
    assert app._particle_settings() == gui.PARTICLE_DEFAULTS
    test.dialog(app._load_config, "askopenfilename", saved)
    assert app._config_document() == native
    app._save_settings()
    assert float(read_json(test.settings)["diagnostics.gas_temperature_K"]) == 310
    test.edit({"diagnostics.confinement_multiplier": 0.001})
    assert app._run() is False and "between 0.01 and 1000" in app.status.cget("text")
    test.edit({"diagnostics.confinement_multiplier": 4.5})
    assert app._fast_ion_settings() == gui.FAST_ION_DEFAULTS
    app.fast_ion_angle.set("Parallel only")
    fast_config = app._config_document()
    assert fast_config["diagnostics"]["fast_ion_moments"] == {"angular_model": "parallel_only"}
    fast_path = test.work / "fast-ions-config.json"
    fast_path.write_text(json.dumps(fast_config))
    test.dialog(app._load_config, "askopenfilename", saved)
    assert app._fast_ion_settings() == gui.FAST_ION_DEFAULTS
    test.dialog(app._load_config, "askopenfilename", fast_path)
    assert app._fast_ion_settings().angular_model == "parallel_only"
    app._save_settings()
    assert read_json(test.settings)["_fast_ion_angular_model"] == "parallel_only"
    assert app._run()
    first = test.solved()
    assert first.op.feasible and app._scientific_cache is None and not test.current_calls

    def choose(menu, text):
        menu.set(text)
        menu.event_generate("<<ComboboxSelected>>")
        test.pump()

    def switch(name):
        view.view._buttons_dict[name].invoke()
        test.pump()

    def copy():
        view.copy_button.invoke()
        test.pump()
        text = app.clipboard_get()
        assert "Solved case\tTCV" in text
        assert "\t".join(view.columns) in text
        return text

    with patch.object(gui.HotJassModel, "operating_point", side_effect=AssertionError("unexpected solve")), \
         patch.object(gui.HotJassModel, "density_scan", side_effect=AssertionError("unexpected scan")), \
         patch.object(gui, "from_hotjass", wraps=gui.from_hotjass) as adapt, \
         patch.object(gui, "calculate_particle_balance", wraps=gui.calculate_particle_balance) as particle, \
         patch.object(gui, "calculate_fast_ion_moments", wraps=gui.calculate_fast_ion_moments) as fast:
        test.tab("Results")
        snapshot = view.result
        assert test.current_calls == [first.op] and adapt.call_count == 1
        assert app._scientific_cache[0] is app._current_cache[0] is first
        json_path = test.work / "scientific.json"
        zip_path = test.work / "scientific.zip"

        def export(kind, path):
            test.dialog(view.export_buttons[kind].invoke, "asksaveasfilename", path)
            test.pump()

        def nbi_export(path, *, cancel=False, stale=False, confirm=True, check_invalid=False):
            def choose_options():
                dialog = next(child for child in app.winfo_children() if isinstance(child, gui.ctk.CTkToplevel))
                try:
                    children = dialog.winfo_children()
                    points = next(child for child in children if isinstance(child, gui.ctk.CTkEntry))
                    pressure = next(child for child in children if isinstance(child, gui.ctk.CTkOptionMenu))
                    buttons = next(child for child in children if isinstance(child, gui.ctk.CTkFrame))
                    actions = {button.cget("text"): button for button in buttons.winfo_children()}
                    assert points.get() == "100" and pressure.get() == "Birth pitch + scattering"
                    assert dialog.winfo_width() >= dialog.winfo_reqwidth()
                    if cancel:
                        actions["Cancel"].invoke()
                        return
                    if check_invalid:
                        points.delete(0, "end")
                        points.insert(0, "4")
                        actions["Continue"].invoke()
                        assert dialog.winfo_exists()
                        assert any("integer from 5 to 1000" in child.cget("text") for child in children
                                   if isinstance(child, gui.ctk.CTkLabel))
                    points.delete(0, "end")
                    points.insert(0, "17")
                    pressure.set("Isotropic")
                    actions["Continue"].invoke()
                except BaseException:
                    dialog.destroy()
                    raise

            app.after(120, choose_options)
            with patch.object(gui.messagebox, "askokcancel", return_value=confirm) as review, \
                 patch.object(gui.filedialog, "asksaveasfilename", return_value=str(path)) as chooser:
                view.export_buttons["nbi_out"].invoke()
                test.pump()
            assert chooser.call_count == (0 if cancel else 1)
            assert review.call_count == int(stale and bool(path) and not cancel)

        with patch.object(gui, "export_scientific_result", wraps=gui.export_scientific_result) as writer:
            export("json", "")
            export("csv", "")
            assert not writer.called
            export("json", json_path)
            assert writer.call_args.args[0] is snapshot
        assert read_json(json_path)["export"]["inputs_stale"] is False
        balance = app._particle_cache[2]
        assert particle.call_count == 1 and balance.snapshot is snapshot
        data = read_json(json_path)["extensions"]["particle_balance"]
        assert data["settings"] == native["diagnostics"]["particle_balance"]
        assert data["quantities"]["species.D.external_demand"]["values"] == balance.species["D"]["external_demand"].values
        moments = app._fast_ion_cache[2]
        assert fast.call_count == 1 and moments.snapshot is snapshot
        extension = read_json(json_path)["extensions"]["fast_ion_moments"]
        assert extension["settings"]["angular_model"] == "parallel_only"
        assert extension["quantities"]["reconstructed.total.pressure_perpendicular"]["values"] == 0
        nbi_path = test.work / "nbi_out.dat"
        with patch.object(gui, "export_nbi_out", wraps=gui.export_nbi_out) as nbi_writer:
            nbi_export(nbi_path, cancel=True)
            nbi_export("", check_invalid=True)
            assert not nbi_writer.called and not nbi_path.exists()
            nbi_export(nbi_path)
            assert nbi_writer.call_args.args[:3] == (first.model, first.op, snapshot)
            assert nbi_writer.call_args.kwargs["current"] is app._current_cache[1]
        baseline_nbi = nbi_path.read_bytes()
        assert baseline_nbi.startswith(b"# NBI_OUT v1\n")
        assert b"NA1               17\n" in baseline_nbi
        for width, height in DIMENSIONS:
            app.geometry(f"{width}x{height}+0+0")
            test.pump()
            with patch.object(gui.physics, "thermalization_time", side_effect=AssertionError("unexpected thermalization")):
                test.tab("Beam")
                app.dep_view_var.set("Deposition and spectra")
                app._render_deposition(first)
                ax = app.dep_fig.axes[-1]
                total = next(line for line in ax.lines if line.get_label() == "Total")
                expected = gui.bin_fast_ion_spectrum(moments)
                edges = expected.grids["energy_edge"].coordinates[0].values
                population = np.dot(np.diff(edges), expected.quantities["population_per_keV"].values)
                y = total.get_ydata()
                assert np.isclose(np.dot(np.diff(total.get_xdata()), (y[:-1] + y[1:]) / 2), population)
                assert len(ax.lines) >= 3 and ax.get_ylabel() == "Particles / keV"
                test.tab("Results")
                switch("Fast Ions")
                choose(view.primary, "Spectra")
                choose(view.spectrum_kind, "Particle spectrum")
                assert "Bin average" in copy()
                choose(view.secondary, "Species")
                choose(view.entity, "D")
                choose(view.radius, "ρ 0.2")
                choose(view.spectrum_kind, "Cumulative energy")
                assert "Cumulative [J m^-3]" in copy()
                choose(view.secondary, "Beamline")
                choose(view.entity, "NBI-1 · D")
                choose(view.secondary, "Component")
                choose(view.entity, "NBI-1 · D · E/3")
                choose(view.spectrum_kind, "Pitch second moment")
                clipboard = copy()
                assert "Assumed pitch²" in clipboard and "np.float64" not in clipboard
                assert view.spectrum_kind.winfo_x() + view.spectrum_kind.winfo_width() <= view.filters.winfo_width()
                test.capture(f"spectra-{width}")
                with patch.object(gui, "export_scientific_result", wraps=gui.export_scientific_result) as exporter:
                    view.include_residence.set(True)
                    export("json", json_path)
                    assert exporter.call_args.kwargs["include_residence_samples"]
                    view.include_residence.set(False)
                spectra = read_json(json_path)["extensions"]["fast_ion_spectra"]
                assert spectra["includes_native_samples"] and spectra["local_rho"] == .2
            switch("Fast Ions")
            choose(view.primary, "Total")
            assert "Native · stored energy" in copy() and "Reconstructed · stored energy" in copy()
            choose(view.primary, "Beamlines")
            choose(view.entity, "NBI-1 · D")
            assert "NBI-1 · D" in copy()
            choose(view.primary, "Component profiles")
            choose(view.entity, "NBI-1 · D · E/3")
            choose(view.secondary, "energy density")
            assert len(view.rows) == len(first.op.deposition_rho)
            assert float(view.rows[23][1]) == first.op.deposition_rho[23]
            assert float(view.rows[23][2]) == moments.quantities[
                "reconstructed.component.profile.energy_density"].values[1][23]
            assert "NBI-1 · D · E/3" in copy()
            assert view.table.winfo_height() > 200
            assert view.view.winfo_x() + view.view.winfo_width() <= view.export_buttons["nbi_out"].winfo_x()
            test.capture(f"fast-ion-tables-{width}")
            test.tab("Profiles")
            app.profile_view._buttons_dict["Fast Ions"].invoke()
            test.pump()
            profiles = app.prof_fig.axes
            assert len(profiles) == 6 and all(ax.lines for ax in profiles)
            assert app.prof_fig._suptitle.get_text().endswith("Parallel only")
            for ax in profiles:
                assert list(ax.lines[0].get_xdata()) == first.op.deposition_rho
            test.capture(f"fast-ion-plots-{width}")
            test.tab("Results")
            assert app._fast_ion_cache[2] is moments and fast.call_count == 1
            switch("Particle Balance")
            choose(view.primary, "Species")
            choose(view.entity, "H")
            assert "Thermal inventory\t0.0" in copy()
            choose(view.entity, "D")
            assert "Signed external demand" in copy() and "Effective net exhaust" in copy()
            choose(view.primary, "Beamlines")
            assert "surviving" in copy().lower()
            choose(view.primary, "Energy components")
            choose(view.entity, "NBI-1 · D · E/3")
            assert "NBI-1 · D · E/3" in copy()
            choose(view.primary, "Reactions")
            choose(view.entity, "Beam–beam")
            assert "D–D proton branch" in copy()
            choose(view.primary, "Assumptions")
            assert "Gas-equivalent temperature [K]\t310.0" in copy()
            assert view.particle_note.winfo_x() + view.particle_note.winfo_width() <= view.filters.winfo_width()
            assert app._particle_cache[2] is balance
            test.capture(f"particle-balance-{width}")
            switch("Scalars")
            choose(view.primary, "Residuals")
            assert "stationary thermal power residual" in copy()
            switch("Profiles")
            choose(view.primary, "plasma_rho")
            choose(view.secondary, "electron density profile  [plasma]")
            assert len(view.rows) == len(first.op.rho_profile)
            assert float(view.rows[47][1]) == first.op.rho_profile[47]
            assert float(view.rows[47][2]) == first.op.ne_profile_m3[47]
            choose(view.secondary, "plasma volume weights")
            assert float(view.rows[47][2]) == snapshot.grids["plasma_rho"].measures[0].weights[47]
            choose(view.primary, "delayed_speed")
            choose(view.entity, "NBI-1 · D · E/3")
            view.radius.current(24)
            view.radius.event_generate("<<ComboboxSelected>>")
            test.pump()
            assert len(view.rows) == 64
            assert float(view.rows[15][2]) == first.op.beam_survival_u[1][24][15]
            assert float(view.rows[15][3]) == first.op.beam_survival_P[1][24][15]
            assert "NBI-1 · D · E/3" in copy()
            assert view.radius.winfo_x() + view.radius.winfo_width() <= view.filters.winfo_width()
            assert view.table.winfo_height() > 200
            test.capture(f"results-delayed-{width}")
            choose(view.primary, "scan_density")
            choose(view.secondary, "Te  [scan]")
            assert len(view.rows) == len(first.scan["n_e"])
            assert "Feasible" in view.columns
            choose(view.primary, "Unavailable profiles")
            choose(view.secondary, "fast parallel profile  [pressure]")
            assert "pressure tensor" in copy()
            switch("Beams")
            choose(view.primary, "Energy components")
            choose(view.entity, "NBI-1 · D · E/2")
            assert "NBI-1 · D · E/2" in copy()
            choose(view.primary, "Beamlines")
            choose(view.entity, "NBI-2 · D")
            assert "NBI-2 · D" in copy()
            switch("Provenance")
            text = copy()
            assert "Result.schema" in text and "Grid.delayed_speed" in text and "Inputs.tokamak" in text
            test.edit({"diagnostics.gas_temperature_K": 330})
            app.fast_ion_angle.set("Isotropic")
            test.pump()
            assert app.result_input_notice.winfo_ismapped()
            assert view.result is snapshot
            export("csv", zip_path)
            with ZipFile(zip_path) as archive:
                manifest = json.loads(archive.read("manifest.json"))
            assert manifest["export"]["inputs_stale"]
            assert manifest["extensions"]["particle_balance"]["settings"]["gas_temperature_K"] == 310
            assert any(row["scope"] == "particle_balance" for row in manifest["tables"])
            assert manifest["extensions"]["fast_ion_moments"]["settings"]["angular_model"] == "parallel_only"
            assert any(row["scope"] == "fast_ion_moments" for row in manifest["tables"])
            assert not manifest["extensions"]["fast_ion_spectra"]["includes_native_samples"]
            assert any(row["scope"] == "fast_ion_spectra" for row in manifest["tables"])
            assert manifest["result"]["effective_inputs"]["operating_density_m3"] == first.op.ne0_m3
            assert "component.delayed_survival" in manifest["result"]["quantities"]
            assert "fusion.total_power" in manifest["result"]["quantities"]
            assert all(button.winfo_ismapped() for button in view.export_buttons.values())
            nbi_button = view.export_buttons["nbi_out"]
            assert nbi_button.winfo_width() >= nbi_button.cget("width")
            stale_nbi_path = test.work / f"earlier-{width}.dat"
            nbi_export(stale_nbi_path, stale=True, confirm=False)
            assert not stale_nbi_path.exists()
            nbi_export(stale_nbi_path, stale=True)
            assert stale_nbi_path.read_bytes() == baseline_nbi
            with patch.object(gui.messagebox, "showerror") as error, \
                 patch("scientific_results_export.os.replace", side_effect=OSError("test replacement failure")):
                nbi_export(stale_nbi_path, stale=True)
                assert error.call_count == 1 and "test replacement failure" in error.call_args.args[1]
                assert stale_nbi_path.read_bytes() == baseline_nbi
                assert view.result is snapshot and app.result_input_notice.winfo_ismapped()
            with patch.object(gui.messagebox, "showerror") as error:
                export("json", test.work / "missing-dir" / "scientific.json")
                assert error.call_count == 1 and "Scientific export failed" in error.call_args.args[0]
                assert view.feedback.cget("text") == "Export failed"
                assert view.result is snapshot and app.result_input_notice.winfo_ismapped()
            test.tab("Current")
            summary = app.current_readout.cget("text")
            assert "Bootstrap native-grid integral" in summary and "Assumed Ip native-grid integral" in summary
            assert "configured axis" in summary and "effective axis" in summary
            assert any(line.get_label() == "unshielded NBI" for line in app.current_fig.axes[0].lines)
            test.tab("Results")
            switch("Scalars")
            choose(view.primary, "Current")
            assert "bootstrap profile relative residual" in copy() and "effective axis q" in copy()
            assert app._scientific_cache[0] is app._current_cache[0] is first
        assert test.current_calls == [first.op] and adapt.call_count == particle.call_count == fast.call_count == 1

    # A new solve invalidates both caches, even if a hidden Current tab was built.
    test.tab("Dashboard")
    with patch.object(app, "_run"):
        app._apply_preset("PONTE")
    test.edit({"plasma.central_density": 1e19})
    assert app._run()
    second = test.solved(first)
    assert not second.op.feasible and app._scientific_cache is app._current_cache is None
    test.tab("Results")
    switch("Scalars")
    choose(view.primary, "Heating and losses")
    assert app._scientific_cache[0] is app._current_cache[0] is second
    assert view.result.quantities["power.nbi_captured"].values == second.op.P_capt_w
    assert view.result.quantities["current.nbi"].availability == "infeasible"
    assert "Infeasible" in view.header.cget("text")
    export("json", json_path)
    partial_doc = read_json(json_path)
    partial = partial_doc["result"]
    partial_spectra = partial_doc["extensions"]["fast_ion_spectra"]["quantities"]
    assert partial_spectra["volume.total.population_bin"]["availability"] == "infeasible"
    assert partial_spectra["volume.total.population_bin"]["reason"]
    assert partial["feasible"] is False and partial["infeasible_reason"]
    assert partial["quantities"]["power.nbi_captured"]["values"] == second.op.P_capt_w
    assert partial["quantities"]["fusion.total_power"]["availability"] == "infeasible"
    assert partial["quantities"]["fusion.total_power"]["values"] is None
    switch("Fast Ions")
    choose(view.primary, "Total profiles")
    choose(view.secondary, "energy density")
    assert view.rows[0][1] == "N/A" and view.rows[0][3]
    assert app._fast_ion_cache[0] is second
    assert second.fast_ion_settings == gui.FAST_ION_DEFAULTS
    switch("Particle Balance")
    choose(view.primary, "Species")
    choose(view.entity, "D")
    view.copy_button.invoke()
    assert "Signed external demand\tN/A" in app.clipboard_get()
    assert second.particle_settings == gui.PARTICLE_DEFAULTS
    assert app._particle_cache[0] is second
    nbi_export(nbi_path)
    assert b"STATUS            -3\n" in nbi_path.read_bytes()
    test.tab("Current")
    assert len(test.current_calls) == 2
    assert any("infeasible" in text.get_text().lower() for ax in app.current_fig.axes for text in ax.texts)
    print("Results: six views including fast-ion native-grid tables and plots, native grids, clipboard, scientific and NBI_OUT exports, stale and "
          "infeasible results, and shared caches passed "
          "at 1360 × 880 and 1920 × 1080", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--screenshots", type=Path, help="Optional directory for Tk screenshots")
    parser.add_argument("--case", choices=("all", "presets", "workflow", "stopping", "applicability", "scientific"), default="all")
    parser.add_argument("--phase", choices=("presets", "legacy_preset", "legacy_preset_restart", "workflow",
                                          "draft_restart", "records_and_recovery", "restart", "stopping",
                                          "stopping_restart", "applicability", "scientific_results"),
                        help=argparse.SUPPRESS)
    parser.add_argument("--work", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.phase:
        if args.work is None:
            parser.error("--phase requires --work")
        test = Acceptance(args.work, args.screenshots,
                          short_scan=args.phase in ("presets", "legacy_preset", "legacy_preset_restart",
                                                        "records_and_recovery", "stopping", "stopping_restart",
                                                        "scientific_results"))
        globals()[args.phase](test)
        test.close()
        raise AssertionError("The window close callback did not exit")
    screenshots = args.screenshots.resolve() if args.screenshots else None
    if screenshots:
        screenshots.mkdir(parents=True, exist_ok=True)
    sequences = {
        "presets": ("presets", "legacy_preset", "legacy_preset_restart"),
        "workflow": ("workflow", "draft_restart", "records_and_recovery", "restart"),
        "stopping": ("stopping", "stopping_restart"),
        "applicability": ("applicability",),
        "scientific": ("scientific_results",),
    }
    wanted = sequences if args.case == "all" else (args.case,)
    with tempfile.TemporaryDirectory(prefix="hi-fns-acceptance-") as folder:
        for case in wanted:
            work = Path(folder) / case
            work.mkdir()
            for phase in sequences[case]:
                if phase in ("records_and_recovery", "legacy_preset"):
                    # Start import from a fresh Tk session. The restore check
                    # then consumes settings written by the real close path.
                    (work / "settings.json").unlink()
                if phase == "legacy_preset_restart":
                    (work / "settings.json").write_bytes((work / "legacy-settings.json").read_bytes())
                if phase == "stopping_restart":
                    (work / "settings.json").write_bytes((work / "mixed-settings.json").read_bytes())
                cmd = [sys.executable, "-B", "-m", "benchmarks.release_acceptance",
                       "--phase", phase, "--work", str(work)]
                if screenshots:
                    cmd += ["--screenshots", str(screenshots)]
                subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
