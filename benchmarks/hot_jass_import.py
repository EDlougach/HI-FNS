"""Exercise HOT-JASS JSON imports through the real Tk Load config handler."""

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import tempfile
from unittest.mock import patch

from benchmarks.preset_scan import Comparison, MACHINES, ROOT, web_rail
from benchmarks.release_acceptance import Acceptance, gui, model_state, read_json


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
    with patch.object(test.app, "_confirm_hot_jass_import", return_value=confirm) as dialog:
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hot-jass", type=Path, default=ROOT.parent / "HOT-Jass_web")
    parser.add_argument("--samples", type=Path, help="Directory holding the four optional saved HOT-JASS examples")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="hi-fns-hot-jass-import-") as folder:
        test = Acceptance(Path(folder), None)
        try:
            run_cases(test, args.hot_jass, args.samples)
        finally:
            test.app.destroy()


if __name__ == "__main__":
    main()
