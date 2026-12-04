"""Verify JSON exchange through the real Tk Load config and Save config handlers."""

import argparse
from copy import deepcopy
from dataclasses import asdict
import json
from pathlib import Path
import tempfile
from unittest.mock import patch

from benchmarks.preset_scan import Comparison, MACHINES, ROOT, web_rail
from benchmarks.release_acceptance import Acceptance, gui, model_state, read_json
from hot_jass_config import SCAN_BOUNDS


SAVED_FILES = {
    "DANTE_config.json": "DANTE-1",
    "ITER_config.json": "ITER",
    "T15_config.json": "T-15MD",
    "hot_jass_config.json": "NEW MACHINE",
}
CUSTOM = {
    "device_name": "DANTE geometry study", "B0": -2.0, "Ip": -0.7,
    "R0": 1.2, "a": 0.35, "kappa": 1.5, "delta": 0.0, "ne0": 8e19, "Zeff": 1.0,
    "confinement": "IPB98(y,2) ELMy H-mode", "equipartition": False,
    "h_fraction": 0.125, "d_fraction": 0.375, "t_fraction": "",
    "tauE_e": "", "tauE_i": "", "tauE_enhancement": 0.23, "q0": 0.83,
    "orbit_model": "ST orbits - pitch-resolved", "shine_through_model": "Manual",
    "cm_energy_correction": True, "enable_beam_beam": True, "delayed_loss_factor": 1.25, "f_alpha": 0.0,
    "nbi1_power": 0.45, "nbi1_energy": 65.0, "nbi1_tangent_r": 1.15,
    "nbi1_species": "h", "nbi1_frac_full": 60.0, "nbi1_frac_half": 25.0, "nbi1_frac_third": "",
    "nbi1_width": 0.035, "nbi1_height": 0.047, "nbi1_vertical_angle": 7.0, "nbi1_manual_shine_frac": 0.08,
    "nbi2_species": "T", "nbi2_power": 0.25, "nbi2_energy": 80.0, "nbi2_tangent_r": 1.1,
    "nbi2_frac_full": 70.0, "nbi2_frac_half": 20.0,
    "nbi2_frac_third": 10.0, "nbi2_width": 0.020, "nbi2_height": 0.033, "nbi2_vertical_angle": -3.0,
    "nbi2_manual_shine_frac": 0.19, "cx_model": "Penetration (n0_LCFS/ne)",
    "cx_n0_lcfs_over_ne": 0.009, "rotation_model": "Momentum balance", "tau_phi_over_tauEi": 1.25,
    "ecrh_power": 0.4, "icrh_power": 0.1, "ecrh_fe": "", "icrh_fe": "", "icrh_fi": 0.75, "taup_over_tauE": 2.7,
    "fast_ion_pressure": "Isotropic",
}


def file_json(work, name, data):
    path = work / f"{name}.json"
    path.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    return path


def load(test, path, *, confirm=True):
    with patch.object(test.app, "_confirm_hot_jass_config", return_value=confirm) as dialog:
        test.dialog(test.app._load_config, "askopenfilename", path)
    test.pump()
    return dialog


def fresh_web(reference):
    rail = web_rail(reference / "app.py")
    rail["apply_rail_values"](rail["NEW_MACHINE_CFG"])
    return rail


def compare(test, reference, path, label, name, *, normalization_change=False):
    data = read_json(path)
    rail = fresh_web(reference)
    rail["apply_rail_values"](data)
    web = rail["_build_model"]()
    previous_result = test.app.last_result
    dialog = load(test, path)
    assert dialog.call_count == 1, (label, test.app.status.cget("text"))
    assert test.app.active_device == name and test.app.last_result is previous_result and not test.app._running
    assert test.app.status.cget("text") == "Configuration awaiting Run"
    detail = "\n".join(dialog.call_args.args[1])
    assert "taup_over_tauE=" in detail and "fast_ion_pressure=" in detail
    desktop = test.effective()
    inputs = Comparison(0.0, 0.0)
    inputs.compare(model_state(desktop), model_state(web), "model")
    left, right = desktop.operating_point(), web.operating_point()
    outputs = Comparison(0.0, 0.0)
    outputs.compare(asdict(left), asdict(right), "operating_point")
    if normalization_change:
        assert "HI-FNS normalizes" in detail
        assert inputs.failed == 3 and all("fraction" in line for line in inputs.examples), inputs.examples
        assert outputs.failed and left.feasible and right.feasible
        print(f"{label}: HI-FNS − HOT-JASS deltas from fraction normalization: "
              f"Te={left.Te_keV - right.Te_keV:+.6g} keV, Ti={left.Ti_keV - right.Ti_keV:+.6g} keV, "
              f"total fusion={left.pf_total_w - right.pf_total_w:+.6g} W "
              f"({outputs.failed} differing scalar and array entries)", flush=True)
    else:
        assert not inputs.failed and not outputs.failed, (label, inputs.examples, outputs.examples)
        print(f"{label}: {'feasible' if left.feasible else 'infeasible'}, "
              f"{inputs.failed} input / {outputs.failed} output mismatches, "
              f"max |Δ|={outputs.max_absolute:g}, {outputs.matching_nan} matching NaNs", flush=True)
    return data, detail


def run_cases(test, reference, samples):
    app, work = test.app, test.work
    for desktop_name, web_name in MACHINES:
        rail = fresh_web(reference)
        rail["_select_machine"](web_name)
        rail["machine_state"]["selected"] = web_name
        path = file_json(work, f"web-{web_name}", rail["rail_values"]())
        compare(test, reference, path, web_name, desktop_name)
        assert app._original_preset == desktop_name

    for filename, name in SAVED_FILES.items():
        sample = (samples or reference) / filename
        if sample.is_file() or samples is not None:
            compare(test, reference, sample, filename, name)

    rail = fresh_web(reference)
    rail["_select_machine"]("PONTE")
    custom = {**rail["rail_values"](), **CUSTOM}
    path = file_json(work, "inclined", custom)
    _, detail = compare(test, reference, path, "Signed H/T multi-energy", CUSTOM["device_name"])
    assert "t_fraction=0.5" in detail and "nbi1_frac_third=15.0" in detail and "icrh_fe=0.25" in detail
    native_path = work / "native.json"
    native = app._config_document()
    test.dialog(app._save_config, "asksaveasfilename", native_path)
    assert read_json(native_path) == native
    state = model_state(test.effective())
    app._new_machine()
    assert not load(test, native_path).called
    assert app._config_document() == native and model_state(test.effective()) == state

    pencil = {**custom, "nbi1_width": 0.0, "nbi1_height": 0.0, "nbi2_width": 0.0, "nbi2_height": 0.0}
    rotation = {**pencil, "device_name": "NSTX-U", "rotation_model": "Manual v_phi", "manual_v_phi_m_s": -12345.0,
                "B0": 1.5, "nbi2_species": "d", "cx_model": "Manual n0/ne",
                "orbit_model": "Large-aspect (q* rho_Li)", "nbi1_vertical_angle": 0.0, "nbi2_vertical_angle": 0.0}
    compare(test, reference, file_json(work, "co-counter", rotation), "Signed H/D manual rotation", "NSTX-U")
    legacy = {**pencil, "device_name": "SANTE", "nbi1_diameter": 0.021, "nbi2_diameter": 0.017,
              "orbit_model": "Large-aspect (q* rho_Li)", "nbi1_vertical_angle": 0.0, "nbi2_vertical_angle": 0.0,
              "cx_model": "Manual fraction", "cx_loss_fraction": 0.06, "f_alpha": 0.37}
    for key in ("nbi1_width", "nbi1_height", "nbi2_height", "nbi2_frac_full", "nbi2_frac_half", "nbi2_frac_third"):
        del legacy[key]
    _, detail = compare(test, reference, file_json(work, "legacy", legacy), "SANTE legacy aperture", "PONTE")
    assert app._original_preset == "PONTE" and "aperture width and height" in detail
    assert "nbi2_diameter converted to aperture height" in detail and "nbi2_frac_full=100.0" in detail
    legacy["device_name"] = "DANTE"
    state = model_state(test.effective())
    dialog = load(test, file_json(work, "old-name", legacy))
    assert "Legacy machine name DANTE" in "\n".join(dialog.call_args.args[1])
    assert app.active_device == "PONTE" and model_state(test.effective()) == state

    nearby = {**rotation, "device_name": CUSTOM["device_name"], "t_fraction": 0.50005}
    compare(test, reference, file_json(work, "fuel-normalization", nearby), "Rounded H/D/T shares", CUSTOM["device_name"],
            normalization_change=True)

    app._new_machine()
    zero_power = {**custom, "nbi2_power": 0, "nbi2_width": -0.02, "nbi2_frac_full": 0, "nbi2_frac_half": 0,
                  "nbi2_frac_third": 0}
    assert "inactive entries" in "\n".join(load(test, file_json(work, "inactive", zero_power)).call_args.args[1])
    assert app._config_document()["inputs"]["beam1"]["beam_width_m"] == -0.02
    assert test.effective().beams[1].beam_width_m == 0.0

    rail = fresh_web(reference)
    rail["machine_state"]["custom_name"] = "NEW MACHINE"
    draft = rail["rail_values"]()
    assert load(test, file_json(work, "draft", draft)).called
    assert app._config_document()["inputs"]["plasma"]["major_radius"] is None
    assert app._config_document()["inputs"]["plasma"]["tauE_e"] is None
    assert app._config_document()["inputs"]["beam0"]["beam_energy_keV"] == 80
    idle = {**rotation, "nbi1_power": 0.0, "nbi1_energy": "", "nbi1_tangent_r": ""}
    idle_path = file_json(work, "idle", idle)
    assert load(test, idle_path).called
    off_beam = test.effective().beams[0]
    assert off_beam.beam_energy_keV == 80.0 and off_beam.tangent_R_m == idle["R0"]
    app._set_entry("beam0.power_MW", 1.0)
    errors = app._apply_inputs(gui.HotJassModel())
    assert "NBI-1 tangent R [m] is required" in errors
    partial = file_json(work, "partial", {"device_name": "ALPHA custom", "R0": "2.0", "B0": None, "web_extra": 2})
    message = "\n".join(load(test, partial).call_args.args[1])
    assert "web_extra" in message and "JSON null treated as a blank cell: B0" in message
    document = app._config_document()
    assert document["inputs"]["plasma"]["major_radius"] == 2.0
    assert document["inputs"]["plasma"]["toroidal_field"] is None
    app._new_machine()
    assert load(test, partial).called and app._config_document() == document

    assert load(test, work / "web-PONTE.json").called
    app._run()
    solved = test.solved()
    assert solved.ok and solved.op.feasible
    test.tab("Current")
    calls = len(test.current_calls)
    assert calls == 1
    original_inputs = app._input_state()
    original_status = app.status.cget("text")
    assert not load(test, "", confirm=False).called
    assert load(test, partial, confirm=False).called
    assert app.status.cget("text") == original_status
    invalid_files = {
        "B0 magnitude": json.dumps({**custom, "B0": 0}),
        "nbi1_width": json.dumps({**custom, "nbi1_width": "NaN"}),
        "confinement": json.dumps({**custom, "confinement": "Unknown model"}),
        "nbi2_co_current": json.dumps({**custom, "nbi2_co_current": "false"}),
        "Duplicate": '{"R0": 1, "R0": 2, "device_name": "Test"}',
        "Invalid JSON number": '{"R0": 1, "device_name": "Test", "web_extra": NaN}',
        "Expected a versioned": '{"type": "HI-FNS run record", "inputs": {}}',
        "Unsupported configuration schema version": json.dumps({**native, "schema_version": 2}),
    }
    for expected, contents in invalid_files.items():
        invalid = work / "invalid.json"
        invalid.write_text(contents, encoding="utf-8")
        assert not load(test, invalid).called
        assert expected.lower() in app.status.cget("text").lower(), app.status.cget("text")
        assert app._input_state() == original_inputs and app.last_result is solved and not app._running
    assert len(test.current_calls) == calls
    assert load(test, partial).called
    assert app.last_result is solved and app._refresh_result_input_notice() and not app._running
    assert len(test.current_calls) == calls
    for size in ("1360x880", "1920x1080"):
        app.geometry(size)
        test.pump()
        assert size in app.geometry(), app.geometry()
        assert app.result_input_notice.winfo_ismapped()
        state = app._input_state()
        dimensions = []

        def check_dialog():
            popup = next(widget for widget in app.winfo_children() if isinstance(widget, gui.ctk.CTkToplevel))
            dimensions.append((popup.winfo_width(), popup.winfo_height()))
            cancel = next(child for frame in popup.winfo_children() for child in frame.winfo_children()
                          if isinstance(child, gui.ctk.CTkButton) and child.cget("text") == "Cancel")
            cancel.invoke()

        app.after(500, check_dialog)
        test.dialog(app._load_config, "askopenfilename", file_json(work, "long-draft", draft))
        assert dimensions and dimensions[0][0] < app.winfo_width() and dimensions[0][1] < app.winfo_height()
        assert app._input_state() == state and app.last_result is solved and not app._running
    print("Tk: native round trip, drafts, atomic cancel and validation, stale results and Current cache passed",
          flush=True)


def save_web(test, path, *, confirm=True):
    app = test.app

    def choose(**options):
        assert options["typevariable"].get() == "HI-FNS JSON"
        assert options["filetypes"] == [("HI-FNS JSON", "*.json"), ("HOT-JASS JSON", "*.json")]
        options["typevariable"].set("HOT-JASS JSON")
        return str(path)

    before = app._input_state(), app.last_result, app._current_cache
    with patch.object(gui.filedialog, "asksaveasfilename", side_effect=choose), \
         patch.object(app, "_confirm_hot_jass_config", return_value=confirm) as dialog, \
         patch.object(app, "_run") as run:
        app._save_config()
    test.pump()
    assert not run.called and not app._running and app._input_state() == before[0]
    assert app.last_result is before[1] and app._current_cache is before[2]
    return dialog


def export_round_trip(test, reference, label, *, fuel_normalized=False):
    app = test.app
    native = app._config_document()
    desktop = test.effective()
    path = test.work / "export.json"
    path.unlink(missing_ok=True)
    dialog = save_web(test, path)
    assert dialog.call_count == 1 and dialog.call_args.kwargs == {"exporting": True}, app.status.cget("text")
    notes = "\n".join(dialog.call_args.args[1])
    assert "scan bounds omitted" in notes and "provenance omitted" in notes
    assert "taup_over_tauE=2" in notes and "Fast-ion pressure exported as" in notes
    assert app._config_document() == native
    web_data = read_json(path)
    rail = fresh_web(reference)
    assert web_data.keys() == rail["rail_values"]().keys()
    assert web_data["device_name"] == native["machine_name"]
    assert web_data["fast_ion_pressure"] == {
        "birth_pitch_scattering": "Birth pitch + scattering",
        "isotropic": "Isotropic",
        "parallel_only": "Anisotropic (parallel)",
    }[app._fast_ion_settings().angular_model]
    rail["apply_rail_values"](web_data)
    web = rail["_build_model"]()
    expected = deepcopy(native)
    result = app.last_result
    app._new_machine()
    assert load(test, path).called and app.last_result is result and not app._running
    reloaded = test.effective()

    expected["inputs"]["plasma"].update(zip(("n_e_min", "n_e_max"), SCAN_BOUNDS))
    if expected["machine_name"] not in app.PLASMA_PRESETS:
        expected.pop("original_preset", None)
    if not desktop.plasma.alpha_heating:
        assert web_data["f_alpha"] == 0.0 and "zero self-heating" in notes
        assert web.plasma.alpha_heating and web.plasma.f_alpha == 0.0
        expected["inputs"]["models"]["f_alpha"] = 0.0
        expected["controls"]["alpha_heating"] = True
    if fuel_normalized:
        assert "effective normalized fractions" in notes
        for key in ("hydrogen_fraction", "deuterium_fraction", "tritium_fraction"):
            expected["inputs"]["plasma"][key] = getattr(desktop.plasma, key)
    assert app._config_document() == expected
    plasma_state, beams_state = model_state(desktop)
    plasma_state.update(zip(("n_e_min", "n_e_max"), SCAN_BOUNDS))
    if not desktop.plasma.alpha_heating:
        plasma_state.update(alpha_heating=True, f_alpha=0.0)
    inputs = Comparison(0.0, 0.0)
    inputs.compare((plasma_state, beams_state), model_state(web), "web")
    inputs.compare((plasma_state, beams_state), model_state(reloaded), "reimport")
    assert not inputs.failed, inputs.examples

    primary = desktop.operating_point()
    if not desktop.plasma.alpha_heating:
        assert primary.pf_dt_w > 0.0
        print(f"{label}: D–T fusion {primary.pf_dt_w:.6g} W with zero alpha feedback", flush=True)
    outputs = Comparison(0.0, 0.0)
    for variant, model in (("web", web), ("reimport", reloaded)):
        outputs.compare(asdict(primary), asdict(model.operating_point()), variant)
    assert primary.feasible and not outputs.failed, outputs.examples
    print(f"{label}: all effective inputs matched apart from disclosed differences, "
          f"both complete operating-point comparisons exact (max |Δ|={outputs.max_absolute:g})", flush=True)
    return web_data


def actual_save_dialog(test, format_index, path, *, action=None):
    """Select the file type in the actual Linux Tk file dialog."""
    app = test.app
    file_dialog = ".__tk_filedialog"
    details = []

    def choose():
        tk = app.tk
        assert tk.call(file_dialog + ".contents.f2.menu", "cget", "-text").startswith("HI-FNS JSON")
        tk.call(file_dialog + ".contents.f2.menu.m", "invoke", format_index)
        entry = file_dialog + ".contents.f2.ent"
        tk.call(entry, "delete", 0, "end")
        tk.call(entry, "insert", 0, str(path))
        tk.call(file_dialog + ".contents.f2.ok", "invoke")

    def review():
        popup = next(widget for widget in app.winfo_children() if isinstance(widget, gui.ctk.CTkToplevel))
        details.append((popup.winfo_width(), popup.winfo_height()))
        button = next(child for frame in popup.winfo_children() for child in frame.winfo_children()
                      if isinstance(child, gui.ctk.CTkButton) and child.cget("text") == action)
        button.invoke()

    app.after(500, choose)
    if action:
        app.after(1000, review)
    app._save_config()
    test.pump()
    if action:
        assert details and details[0][0] < app.winfo_width() and details[0][1] < app.winfo_height(), details


def run_export_cases(test, reference):
    app, work = test.app, test.work
    for name, _ in MACHINES:
        with patch.object(app, "_run"):
            app._apply_preset(name)
        export_round_trip(test, reference, f"Export {name}")

    native = read_json(ROOT / "docs/examples/dt-study.json")
    native["controls"].update(beam0_shine_through="manual", cm_energy_correction=True, beam1_co_current=False,
                              enable_beam_beam=True, rotation_model="momentum_balance")
    native["inputs"]["beam0"].update(beam_width_m=0.035, beam_height_m=0.047,
                                     manual_shine_through_fraction=0.08)
    native["inputs"]["beam1"].update(species="T", power_MW=0.25, frac_full=75.0, frac_half=20.0, frac_third=5.0,
                                      tangent_R_m=1.1, beam_width_m=0.02, beam_height_m=0.033,
                                      vertical_angle_deg=-5.0, manual_shine_through_fraction=0.19)
    native["inputs"]["models"].update(f_alpha=0.37, cx_n0_over_ne=0.0007, tau_phi_over_tauEi=1.25)
    native["inputs"]["plasma"]["hydrogen_fraction"] = 0.125
    native["inputs"]["plasma"]["tritium_fraction"] = 0.675
    assert not load(test, file_json(work, "native-custom", native)).called
    app.fast_ion_angle.set("Isotropic")
    web = export_round_trip(test, reference, "Export signed inclined D/T beams and alpha off")
    assert web["fast_ion_pressure"] == "Isotropic"
    assert web["B0"] == -2 and web["Ip"] == -0.7 and web["nbi2_vertical_angle"] == -5
    assert web["nbi1_manual_shine_frac"] == 0.08 and web["nbi2_manual_shine_frac"] == 0.19
    assert web["cx_n0_over_ne"] == 0.0007

    with patch.object(app, "_run"):
        app._apply_preset("TCV")
    app.machine_name_var.set("Rounded D/T study")
    # Keep a custom name with built-in provenance to exercise its omission.
    assert app._original_preset == "TCV"
    test.edit({"plasma.deuterium_fraction": 0.25, "plasma.tritium_fraction": 0.25})
    # The return trip preserves the name and normalized solver fractions.
    # The web format does not preserve provenance when the name is custom.
    export_round_trip(test, reference, "Export normalized D/T composition", fuel_normalized=True)

    app._new_machine()
    path = work / "draft-export.json"
    test.edit({"models.cx_n0_over_ne": "", "beam1.beam_energy_keV": "", "plasma.tauE_enhancement": ""})
    detail = "\n".join(save_web(test, path).call_args.args[1])
    draft = read_json(path)
    assert all(draft[key] == "" for key in ("R0", "B0", "tauE_e", "nbi1_tangent_r", "nbi2_energy"))
    assert draft["tauE_enhancement"] == 0 and "numeric slider" in detail
    assert "cx_n0_over_ne (HI-FNS 1e-05, HOT-JASS 0.0)" in detail
    assert "nbi2_energy (HI-FNS 180.0, HOT-JASS 80.0)" in detail
    rail = fresh_web(reference)
    rail["apply_rail_values"](draft)
    assert rail["rail_values"]()["R0"] == "" and rail["_build_model"]().beams[1].beam_energy_keV == 80
    assert load(test, path).called and app._config_document()["inputs"]["plasma"]["major_radius"] is None

    with patch.object(app, "_run"):
        app._apply_preset("PONTE")
    previous = app.last_result
    app._run()
    solved = test.solved(previous)
    assert solved.ok
    test.tab("Current")
    before = app._input_state(), app._current_cache, app.status.cget("text")
    test.dialog(app._save_config, "asksaveasfilename", "")
    assert app._input_state() == before[0] and app._current_cache is before[1] and app.status.cget("text") == before[2]
    forbidden = work / "unsaved.json"
    assert save_web(test, forbidden, confirm=False).called and not forbidden.exists()
    assert app.status.cget("text") == before[2]

    app.shine_var_1.set("Manual")
    assert not save_web(test, forbidden).called and not forbidden.exists()
    assert "one stopping model" in app.status.cget("text")
    app.shine_var_1.set(app.shine_var_0.get())
    app.orbit_var.set(False)
    assert not save_web(test, forbidden).called and not forbidden.exists()
    assert "always enables prompt orbit losses" in app.status.cget("text")
    app.orbit_var.set(True)
    app.confinement_var.set("Fixed tauE (input)")
    test.edit({"plasma.tauE_enhancement": 2})
    assert not save_web(test, forbidden).called and not forbidden.exists()
    assert "enhancement slider" in app.status.cget("text")
    test.edit({"plasma.tauE_enhancement": 0, "plasma.toroidal_field": -2.0})
    assert save_web(test, work / "missing" / "write.json").called
    assert "Config not saved:" in app.status.cget("text")

    for size, index, action in (("1360x880", 0, None), ("1360x880", 1, "Cancel"), ("1920x1080", 1, "Save config")):
        app.geometry(size)
        test.pump()
        path = work / f"picker-{size}-{index}.json"
        before = app._input_state()
        actual_save_dialog(test, index, path, action=action)
        assert app._input_state() == before and app.last_result is solved and not app._running
        if action == "Cancel":
            assert not path.exists()
        elif index == 0:
            assert read_json(path) == app._config_document()
        else:
            assert read_json(path)["B0"] == -2 and solved.model.plasma.bt_sign == 1
    print("Tk: native default, HOT-JASS File type, review and cancellation, rejected exports and immutable result passed",
          flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hot-jass", type=Path, default=ROOT.parent / "HOT-Jass_web")
    parser.add_argument("--samples", type=Path, help="Directory holding the four optional saved HOT-JASS examples")
    parser.add_argument("--case", choices=("all", "import", "export"), default="all")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="hi-fns-hot-jass-import-") as folder:
        test = Acceptance(Path(folder), None)
        try:
            if args.case in ("all", "import"):
                run_cases(test, args.hot_jass, args.samples)
            if args.case in ("all", "export"):
                run_export_cases(test, args.hot_jass)
        finally:
            test.app.destroy()


if __name__ == "__main__":
    main()
