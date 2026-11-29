"""Third Panel prototype: a simplified HI-Jass window -- input rail on the
left, Summary-style results grid on the right.

This is the real structural test: does the actual HI-Jass widget palette
(numeric entries, checkbox, radio group, dropdown, Run button) port
cleanly to Panel widgets, laid out rail+results like the real app, and does
editing inputs -> Run -> refreshed plots actually work end to end? Builds
on app_summary.py's now-confirmed-working static-image + Zoom +/- pattern
(see its README section on why the grid is NOT interactive=True).

Left rail (mirrors real Tkinter/CTk widget types -> Panel equivalents):
  - Zoom +/- buttons             (pn.widgets.Button, from app_summary.py)
  - Mode radio (FUNCTIONAL)      CTkSegmentedButton -> pn.widgets.RadioButtonGroup
    switches the results area between "Operating point" (text Dashboard)
    and "Scan" (the Summary-style plot grid) -- mirrors the real app's own
    Operating point/Scan mode split.
  - 4 numeric fields             CTkEntry           -> pn.widgets.FloatInput,
    LABEL-LEFT (labeled_row()), not Panel's own default of the widget's name
    drawn ABOVE the field -- matches hi_jass_app.py's own _add_entries 2
    -column grid (label column=0, width=120 entry column=1) exactly,
    including the same 120px field width.
  - equipartition checkbox       CTkCheckBox        -> pn.widgets.Checkbox
  - confinement dropdown         CTkOptionMenu      -> pn.widgets.Select
    (using the SAME 4 v1 labels/mode-pairs as the real app's CONFINEMENT_MODES)
  - Run button                   CTkButton          -> pn.widgets.Button
  - Sections wrapped in titled, collapsible pn.Card's -- the Panel
    equivalent of hi_jass_app.py's own CollapsibleSection frames, using
    the SAME section names/grouping/default-expanded state ("Presets",
    "Plasma" starts expanded, "Losses" starts collapsed) so this scales
    the same way the real rail does: a future NBI-1/NBI-2/"Aux heating
    (ECRH/ICRH)" section would each just be another Card with labeled_row()
    entries inside, not a new layout paradigm.

Right results area, depending on the Mode radio:
  - "Operating point": TWO columns side by side --
      1) a scrollable text Dashboard (pn.pane.HTML, fixed width, own
         max-height/overflow-y box), one row per quantity, each label
         wrapped in a native HTML `title=` tooltip (hover for a short
         beginner-facing explanation) -- no extra JS/Panel widget,
         deliberately, to avoid a repeat of the ipympl sizing surprise;
      2) a geometry column, one wide static-image figure with two panels
         SIDE BY SIDE (a stacked/tall version clipped its lower panel in
         live testing -- a pn.Row does not give a tall Matplotlib pane the
         height room it asks for): tokamak + NBI top-view targeting
         geometry (left) and the Miller D-shape plasma poloidal
         cross-section (right) -- both reusing hi_jass_app.py's own
         drawing logic (_render_deposition's top-view panel and
         _render_scan's shape panel), simplified to drop the chord/
         attenuation overlay that needs the full deposition machinery.
         The Zoom +/- buttons scale this figure too (shares ZOOM_LEVELS/
         state["zoom_idx"] with the Scan grid), not just the Dashboard's
         own independent scroll box.
  - "Scan": NOT one 6-panel grid any more -- 3 sub-tabs (pn.Tabs): Profiles
    (Temperature, Heating), Fusion & Neutrons (Fusion power, Neutron rate),
    Confinement (Times, Toroidal beta). Each tab is its own small static
    image, still actually re-solved from HotJassModel on every Run click,
    still scaled by Zoom +/-. Checks whether the real app's own multi-tab
    grouping (Deposition/Fusion/References as separate tabs) carries over
    to Panel's pn.Tabs cleanly -- it does.
Both re-render immediately on switching the Mode radio, without needing Run.

Preset dropdown ("DANTE"/"JET", real numbers copied from hi_jass_app.py's
own PLASMA_PRESETS/MACHINE_HEATING_PRESETS): reconfigures R0/a/kappa/delta/
B0/Ip/n_e0/Z_eff/D-T mix/confinement AND the 2-beam NBI list all at once,
then re-solves -- the real app's own "device preset" pattern, untried here
until now.

Config file Save/Load (bottom of the rail): "Save Config As..." is a
custom `SaveAsButton` (ReactiveHTML, see its own docstring) using the
browser's File System Access API (`showSaveFilePicker`) so the user picks
the destination FOLDER, not just a fixed Downloads-folder drop like a
plain `pn.widgets.FileDownload` gives -- falls back to an ordinary
Blob-download for browsers without that API (Firefox/Safari). "Choose
File" (plain `pn.widgets.FileInput`) reloads a previously saved one.
Neither is a server-side settings file -- that would leak between
concurrent users, see below. Confirmed with an actual browser
download+upload round trip via Chrome DevTools Protocol, not just by
calling the Python functions directly (see README for the dead ends hit
along the way: `Browser.setDownloadBehavior` vs the correct
`Page.setDownloadBehavior`; `elementFromPoint` briefly looking like a
click-blocking overlay bug but wasn't; and `showSaveFilePicker` itself
needing a REAL trusted click, not a JS `.click()`, to even attempt to
open, though the actual native folder dialog can't be driven any further
than that in a headless, display-less sandbox).

**`showSaveFilePicker` needs a secure context** (`https://`, or the
special-cased `http://localhost`/`http://127.0.0.1`) -- it's simply
undefined everywhere else, e.g. `http://<lan-ip-or-hostname>:5006`, which
is exactly how this looked when first reported ("still just downloads, no
picker"): no error anywhere, because the code was *correctly* taking its
documented fallback branch, just silently. Reproduced by serving on
`0.0.0.0` and opening the app via the machine's real LAN IP instead of
`localhost` -- confirmed `window.isSecureContext === false` and
`window.showSaveFilePicker === undefined` there. Fixed not by working
around it (there's no way to) but by making it visible: the button now
shows an inline reason ("No folder picker: this page isn't a secure
context...", or "...this browser doesn't support it...") instead of
silently downloading with no explanation, so this is diagnosable from the
page itself next time, no dev tools needed.

Multi-user session isolation: `panel serve` re-runs this entire script
once per browser session/tab, so `model`/`state` are fresh per user, not
shared globally -- confirmed (not just assumed) by opening two independent
CDP tabs against the same running server, changing each to a different
preset/R0, and checking neither ever saw the other's values.

Styling: a gray, Tkinter-like page background, and turquoise (magenta when
selected) 3D/raised buttons -- see the BG_GRAY/BUTTON_CSS comments below
for how, and why a naive version of each silently failed at first.

Vertical borders (rail | Dashboard | geometry, or rail | Scan grid) are
mouse-draggable, thick, native-cursor "col-resize" splitters -- VSplitter,
a small custom ReactiveHTML component (see its docstring for why plain
pn.pane.HTML + a <script> tag can't do this at all: injected script tags
never execute).

Not wired into the main app. Standalone spike only.

Run:
    panel serve app_dashboard.py --show
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import panel as pn
import param

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from hotjass_core import BeamParams, HotJassModel  # noqa: E402 -- unmodified physics layer

# A gray, Tkinter-like page background ("#d9d9d9" is literally the classic
# Tk widget-background gray) -- body isn't inside any widget's shadow root,
# so a plain global stylesheet reaches it directly.
BG_GRAY = "#d9d9d9"

# design="material" switches every standard pn.widgets.* control (buttons,
# inputs, Select) to a Material-styled skin -- rounded, elevated, and gives
# Select an actual dropdown chevron instead of looking like a plain text box.
pn.extension(design="material", raw_css=[f"body {{ background-color: {BG_GRAY}; }}"])

# Every pn.widgets.Button/RadioButtonGroup option renders as <button
# class="bk-btn bk-btn-default"> (or bk-btn-primary), each inside that
# widget's OWN shadow root -- confirmed by walking the live DOM via Chrome
# DevTools Protocol, since a global stylesheet can't reach inside a shadow
# root. So this has to be attached per-widget via `stylesheets=[...]`,
# which Panel injects straight into that widget's shadow root. The
# currently-selected option of a RadioButtonGroup additionally gets
# `bk-active`, confirmed the same way -- that's the one CSS hook available
# to tell "selected" apart from "not selected".
#
# !important is load-bearing, not decoration: confirmed via CDP (dumped the
# shadow root's computed style) that our plain `.bk-btn { background-color:
# ... }` rule WAS injected (last <style> tag in the shadow root) but had NO
# visible effect -- Bokeh's own built-in rule targets the more specific
# `button.bk-btn.bk-btn-default` (element + 2 classes), which beats our
# single-class selector on specificity regardless of source order. Cheaper
# to out-rank it with !important than to chase every state/variant selector
# Bokeh's own stylesheet uses.
# Raised/"3D" look: a top-lit gradient (lighter at top, base color in the
# middle, darker at the bottom -- mimics light falling on a convex surface)
# plus a solid-color "lip" shadow under the button (box-shadow's 2nd,
# 0-blur layer) that reads as the button standing proud of the page, plus a
# soft blurred shadow behind that for depth. :active (mouse held down)
# shrinks both shadows and nudges the button down 2px, the classic
# press-in animation, so it also looks pressable, not just decorated.
BUTTON_CSS = """
.bk-btn {
    background: linear-gradient(180deg, #8ff5ee 0%, turquoise 55%, #24bdb3 100%) !important;
    border: 1px solid #17a399 !important;
    color: black !important;
    font-weight: 600;
    box-shadow: 0 3px 0 #128f86, 0 5px 10px rgba(0, 0, 0, 0.35) !important;
    transition: box-shadow 0.08s, transform 0.08s, filter 0.15s;
}
.bk-btn:hover {
    filter: brightness(1.05);
}
.bk-btn:active {
    box-shadow: 0 1px 0 #128f86, 0 2px 4px rgba(0, 0, 0, 0.35) !important;
    transform: translateY(2px);
}
.bk-btn.bk-active {
    background: linear-gradient(180deg, #ff8bff 0%, magenta 55%, #c400c4 100%) !important;
    border-color: #b800b8 !important;
    color: white !important;
    box-shadow: 0 3px 0 #8a008a, 0 5px 10px rgba(0, 0, 0, 0.35) !important;
}
.bk-btn.bk-active:active {
    box-shadow: 0 1px 0 #8a008a, 0 2px 4px rgba(0, 0, 0, 0.35) !important;
    transform: translateY(2px);
}
"""


class VSplitter(pn.reactive.ReactiveHTML):
    """A thick, mouse-draggable vertical divider: drop one of these between
    two fixed-width siblings in the same Row and drag it to resize the pane
    to its LEFT (the right-hand pane just keeps whatever width it has --
    the Row already scrolls horizontally, same as the Scan grid at high
    zoom, so nothing needs to "fill remaining space").

    Why ReactiveHTML and not a `pn.pane.HTML` with an inline <script>: a
    <script> tag inserted via innerHTML (which is how a plain HTML pane's
    content is mounted) never executes -- that's a browser security
    behaviour, not a Panel bug. ReactiveHTML is Panel's own supported way
    to bind real, executing JS event handlers to a custom template.

    Sibling lookup uses plain DOM traversal (`this.el.previousElementSibling`),
    not any cross-shadow-root querySelector: confirmed via a live CDP DOM
    walk (like the one that caught the button CSS specificity bug) that a
    ReactiveHTML component renders as its own shadow-host div sitting as a
    direct child inside its parent Row's shadow root, at the exact same
    level as the panes either side of it -- so plain previousElementSibling
    reaches the pane to resize without crossing any shadow boundary.
    """

    # `view.el` (the component's own root DOM node, a direct sibling of the
    # panes on either side within the parent Row's shadow root) and named
    # template ids as bare variables (`gutter`) are Panel's own ReactiveHTML
    # scripting convention -- copied from panel/layout/swipe.py's `Swipe`
    # component (its 'drag' script), Panel's own built-in drag-a-divider
    # component, rather than guessed: an earlier draft here wrote `self.el`,
    # which is wrong (`self` is for calling another named script, e.g.
    # `self.adjustSlider()` in Swipe -- `view` is the one with `.el`).
    _template = '<div id="gutter" class="v-splitter" onmousedown="${script(\'drag\')}"></div>'

    _scripts = {
        "drag": """
            const target = view.el.previousElementSibling
            if (!target) { return }
            const startX = (event || window.event).clientX
            const startWidth = target.getBoundingClientRect().width
            gutter.classList.add('dragging')
            document.body.style.cursor = 'col-resize'
            function handleDrag(e) {
                e = e || window.event
                e.preventDefault()
                const w = Math.max(60, startWidth + (e.clientX - startX))
                // setProperty(..., 'important'): confirmed via CDP (dragged,
                // then read back the DOM) that a plain target.style.width
                // assignment silently loses to some Panel/Bokeh widgets
                // (e.g. pn.pane.HTML/Matplotlib, which apparently declare
                // their own :host width as a stylesheet !important rule) --
                // the inline attribute was set correctly but the rendered
                // box ignored it. A plain Row/Column sibling (e.g. the rail)
                // was NOT affected, so this only bit some widget types.
                // Per the CSS cascade, only an inline !important beats a
                // stylesheet !important; a plain inline style does not.
                //
                // min-width also has to move WITH width: Panel sets both
                // width AND min-width inline to the same original value for
                // some widgets (pn.pane.HTML/Matplotlib) -- confirmed via
                // CDP by reading the DOM back after a drag that visually
                // failed: `width` had correctly become "240px !important"
                // but the box stayed 420px wide anyway, because a lingering
                // `min-width: 420px` (CSS always honours min-width over a
                // smaller width, regardless of !important on width alone)
                // was still clamping it.
                target.style.setProperty('width', w + 'px', 'important')
                target.style.setProperty('min-width', w + 'px', 'important')
                target.style.setProperty('flex', '0 0 ' + w + 'px', 'important')
            }
            function endDrag() {
                gutter.classList.remove('dragging')
                document.body.style.cursor = ''
                document.removeEventListener('mousemove', handleDrag)
                document.removeEventListener('mouseup', endDrag)
            }
            let e = event || window.event
            e.preventDefault()
            document.addEventListener('mousemove', handleDrag)
            document.addEventListener('mouseup', endDrag)
        """,
    }

    _stylesheets = ["""
        :host {
            display: block;
            width: 12px;
            min-width: 12px;
            align-self: stretch;
            cursor: col-resize;
        }
        .v-splitter {
            width: 100%;
            height: 100%;
            min-height: 60px;
            background: repeating-linear-gradient(
                180deg, #9a9a9a 0px, #9a9a9a 3px, transparent 3px, transparent 7px
            ), #c4c4c4;
            background-position: center;
            background-repeat: no-repeat, no-repeat;
            border-left: 1px solid #8a8a8a;
            border-right: 1px solid #8a8a8a;
        }
        .v-splitter:hover, .v-splitter.dragging {
            background: turquoise;
            border-color: #17a399;
        }
    """]


class SaveAsButton(pn.reactive.ReactiveHTML):
    """A "Save As..." button using the browser's File System Access API
    (`window.showSaveFilePicker`), so the user picks the destination
    FOLDER (and filename) via a real native dialog -- unlike
    `pn.widgets.FileDownload`, which always lands in the browser's fixed
    default Downloads folder with no choice of where. Falls back to an
    ordinary Blob-download `<a>` click (the same mechanism FileDownload
    itself uses) for browsers without the API -- it's Chromium-only as of
    this writing, not in Firefox/Safari.

    `content` is a plain param.String kept up to date from Python
    (`solve_and_refresh()` refreshes it after every solve/preset/config
    load, see below) -- deliberately NOT recomputed via a server round
    trip at click time. `showSaveFilePicker()` must be called
    SYNCHRONOUSLY within the click event's own call stack to count as a
    user gesture; a value that only arrives later over the websocket
    (after the click handler already returned control to the browser)
    would be rejected with "Failed to execute 'showSaveFilePicker': Must
    be handling a user gesture to show a file picker."
    """

    content = param.String(default="{}")
    filename = param.String(default="hi_jass_config.json")

    _template = (
        '<div style="display:flex; flex-direction:column; gap:3px;">'
        '<button id="btn" class="bk-btn save-as-btn" '
        'onclick="${script(\'save_as\')}">Save Config As...</button>'
        '<span id="msg" style="font-size:11px; color:#555;"></span>'
        '</div>'
    )

    _scripts = {
        "save_as": """
            async function run() {
                const text = data.content
                const name = data.filename
                // window.isSecureContext gates the File System Access API
                // entirely -- it's undefined outside HTTPS/localhost, which
                // silently produces the exact "still just downloads, no
                // picker" symptom with NO error anywhere, since the code
                // then correctly (but invisibly) takes the fallback branch.
                // Surfacing *why* here, instead of just falling back quietly,
                // is what actually lets you tell "wrong browser" apart from
                // "not a secure context" apart from "cancelled the dialog".
                if (!window.isSecureContext) {
                    msg.textContent = 'No folder picker: this page isn\\'t a secure context (needs https://, or http://localhost) -- saved to the default Downloads folder instead.'
                } else if (!window.showSaveFilePicker) {
                    msg.textContent = 'No folder picker: this browser doesn\\'t support it (Chrome/Edge only) -- saved to the default Downloads folder instead.'
                }
                if (window.showSaveFilePicker) {
                    try {
                        const handle = await window.showSaveFilePicker({
                            suggestedName: name,
                            types: [{description: 'JSON', accept: {'application/json': ['.json']}}],
                        })
                        const writable = await handle.createWritable()
                        await writable.write(text)
                        await writable.close()
                        msg.textContent = 'Saved.'
                    } catch (e) {
                        if (e.name === 'AbortError') { msg.textContent = 'Cancelled.' }
                        else { msg.textContent = 'Save failed: ' + e.message; console.error('Save failed:', e) }
                    }
                    return
                }
                // Fallback (no secure context, or no File System Access
                // API): a plain Blob-download link -- no folder choice, but
                // works everywhere, same mechanism pn.widgets.FileDownload
                // itself uses.
                const blob = new Blob([text], {type: 'application/json'})
                const url = URL.createObjectURL(blob)
                const a = document.createElement('a')
                a.href = url
                a.download = name
                document.body.appendChild(a)
                a.click()
                document.body.removeChild(a)
                URL.revokeObjectURL(url)
            }
            run()
        """,
    }

    _stylesheets = [BUTTON_CSS + """
        .save-as-btn { width: 100%; display: block; }
    """]


# Same 4 v1 modes/labels as hi_jass_app.py's CONFINEMENT_MODES.
CONFINEMENT_MODES = {
    "Fixed tauE (input)": ("fixed", "fixed"),
    "Kaye NSTX L-mode": ("kaye_nstx_lmode", "kaye_nstx_lmode"),
    "Kaye NSTX H-mode": ("kaye_nstx_hmode", "kaye_nstx_hmode"),
    "IPB98(y,2) ELMy H-mode": ("iter98y2", "iter98y2"),
}

# Real DANTE/JET numbers, copied straight from hi_jass_app.py's own
# PLASMA_PRESETS/MACHINE_HEATING_PRESETS (not re-derived), to check whether
# a "device preset reconfigures several fields + the beam list at once"
# dropdown -- something the real app has that this prototype hadn't tried
# -- ports cleanly to a Panel Select + callback. Two devices, two NBI beams
# each, per the user's ask. Neither device overrides tangent_R_m in the
# real app (both beams default to tangent_R_m = major_radius), so neither
# does here.
PRESETS_UI = {
    "DANTE": {
        "major_radius": 0.65, "minor_radius": 0.35, "elongation": 2.2, "triangularity": -0.35,
        "toroidal_field": 1.5, "plasma_current_MA": 1.5, "central_density": 1.0e20,
        "effective_charge": 2.0, "deuterium_fraction": 0.2, "tritium_fraction": 0.8,
        "confinement_mode": "Kaye NSTX H-mode",
        "beams": [("D", 10.0, 120.0, True), ("T", 0.1, 180.0, False)],
    },
    "JET": {
        "major_radius": 2.96, "minor_radius": 1.25, "elongation": 1.7, "triangularity": 0.32,
        "toroidal_field": 3.45, "plasma_current_MA": 4.0, "central_density": 6.0e19,
        "effective_charge": 1.5, "deuterium_fraction": 0.5, "tritium_fraction": 0.5,
        "confinement_mode": "IPB98(y,2) ELMy H-mode",
        "beams": [("D", 13.25, 108.0, True), ("D", 13.25, 108.0, True)],
    },
}

DPI = 100
ZOOM_LEVELS = [0.7, 1.0, 1.3, 1.6, 2.0]

model = HotJassModel()  # bare constructor == DANTE preset (existing anchor)
state = {
    "scan": model.density_scan(),
    "op": model.operating_point(),
    "zoom_idx": ZOOM_LEVELS.index(1.0),
}

# A representative subset of the real Dashboard's rows (hi_jass_app.py
# DASH_ROWS), each with a short beginner-facing explanation. Tooltip is a
# plain HTML `title` attribute -- the native browser tooltip, no JS/Panel
# widget needed, so it can't have the ipympl-style surprises the plot
# sizing did.
DASHBOARD_ROWS = [
    ("Feasibility", "feasible",
     "Whether a valid 0-D power-balance solution exists here at all -- it "
     "can fail if, e.g., there isn't enough heating power for the chosen "
     "confinement time."),
    ("tau_E,e / tau_E,i [s]", "tauE",
     "Energy confinement time: how long the plasma retains its thermal "
     "energy against transport losses. Higher = harder to cool down."),
    ("T_e [keV]", "Te", "Volume-averaged electron temperature (1 keV ≈ 11.6 million K)."),
    ("T_i [keV]", "Ti", "Volume-averaged thermal-ion temperature."),
    ("n_e0 [m^-3]", "ne0", "Central electron density."),
    ("P_NB injected [MW]", "P_NB",
     "Total neutral-beam power injected into the vessel, before any losses."),
    ("P shine-through [MW]", "P_shine",
     "Beam power that passes straight through the plasma without ionising -- wasted, hits the far wall."),
    ("P first-orbit loss [MW]", "P_orbit",
     "Newly-ionised fast ions whose first gyration carries them straight back out of the plasma."),
    ("P charge-exchange loss [MW]", "P_cx",
     "Fast ions neutralised by charge exchange with background neutrals before they thermalise; the neutral escapes with the fast ion's energy."),
    ("P useful (to plasma) [MW]", "P_useful",
     "Beam power that actually heats the plasma, after shine-through/orbit/CX losses are subtracted."),
    ("  -> electrons P_e / ions P_i [MW]", "P_ei_split",
     "How the useful beam power splits between directly heating electrons and ions (via Coulomb drag on the fast ions)."),
    ("P_alpha self-heating [MW]", "P_alpha",
     "Power delivered to the plasma by confined fusion alpha particles (only if alpha self-heating is enabled)."),
    ("P_fusion total [MW]", "Pf_tot",
     "Total fusion power, all channels: D-T + D-D, thermal + beam-target + beam-beam."),
    ("neutron rate [1/s]", "Y_n",
     "Fusion neutrons produced per second (14 MeV from D-T, 2.45 MeV from D-D)."),
    ("Q = P_fus / P_NB", "Q",
     "Fusion gain: fusion power produced per unit of injected beam power. Q=1 is 'scientific breakeven' against the beam alone."),
    ("<E_fast> [keV]", "E_fast",
     "Power-weighted mean energy of the fast (beam) ion population."),
    ("beta_t [%]", "beta_t",
     "Toroidal beta: ratio of plasma pressure to magnetic pressure -- how efficiently the field confines the plasma."),
]


def dashboard_html(op) -> str:
    def fmt(value, spec="{:.3g}"):
        return spec.format(value) if isinstance(value, (int, float)) else str(value)

    mw = 1.0e-6
    values = {
        "feasible": "FEASIBLE" if op.feasible else "INFEASIBLE",
        "tauE": f"{fmt(op.tau_E_s)} / {fmt(op.tau_Ei_s)}",
        "Te": fmt(op.Te_keV), "Ti": fmt(op.Ti_keV),
        "ne0": fmt(op.ne0_m3, "{:.3e}"),
        "P_NB": fmt(op.P_NB_total_w * mw), "P_shine": fmt(op.P_shine_w * mw),
        "P_orbit": fmt(op.P_orbit_loss_w * mw), "P_cx": fmt(op.P_cx_loss_w * mw),
        "P_useful": fmt(op.P_useful_w * mw),
        "P_ei_split": f"{fmt(op.P_e_w * mw)} / {fmt(op.P_i_w * mw)}",
        "P_alpha": fmt(op.P_alpha_w * mw), "Pf_tot": fmt(op.pf_total_w * mw),
        "Y_n": fmt(op.neutron_rate_s, "{:.3e}"),
        "Q": fmt(op.pf_total_w / op.P_NB_total_w if op.P_NB_total_w else float("nan")),
        "E_fast": fmt(op.avg_fast_energy_keV), "beta_t": fmt(op.beta_t * 100.0),
    }
    rows_html = "".join(
        f'<div style="display:flex; justify-content:space-between; '
        f'padding:6px 4px; border-bottom:1px solid #e5e5e5;">'
        f'<span title="{tooltip}" style="cursor:help; border-bottom:1px dotted #888;">{label}</span>'
        f'<span style="font-family:monospace; font-weight:600;">{values.get(key, "-")}</span>'
        f'</div>'
        for label, key, tooltip in DASHBOARD_ROWS
    )
    feasible_color = "#2f7d32" if op.feasible else "#c0504d"
    return (
        f'<div style="border:1px solid #ddd; border-radius:6px; padding:8px 12px;">'
        f'<div style="color:{feasible_color}; font-weight:700; margin-bottom:4px;">'
        f'{"FEASIBLE" if op.feasible else "INFEASIBLE"}</div>'
        f'{rows_html}</div>'
    )


# Defined here (ahead of the rest of the rail, further down) because
# refresh_results() below needs to read its value on every render.
mode_radio = pn.widgets.RadioButtonGroup(
    name="Mode", options=["Operating point", "Scan"], value="Operating point",
    button_type="default", stylesheets=[BUTTON_CSS],
)


def panels_from_scan(scan):
    n_e = scan["n_e"] / 1e20
    return n_e, [
        ("Temperature [keV]", [("T_e", scan["Te"]), ("T_i", scan["Ti"])]),
        ("Heating [MW]", [("P_e", scan["P_e"]), ("P_i", scan["P_i"])]),
        ("Fusion power [MW]", [("P_f,tot", scan["Pf_tot"]), ("P_f,th", scan["Pf_th"]),
                                ("P_f,b", scan["Pf_b"]), ("P_f,bb", scan["Pf_bb"])]),
        ("Neutron rate [1/s]", [("Y_n", scan["Y_neutron"])]),
        ("Times [s]", [("tau_S", scan["tau_S"]), ("tau_Ee", scan["tauE_e"]),
                       ("tau_Ei", scan["tauE_i"]), ("tau_IE", scan["tau_IE"])]),
        ("Toroidal beta [%]", [("beta_t", scan["beta_T"])]),
    ]


# Scan mode as 2-3 sub-tabs instead of one 6-panel grid -- the real app
# groups related plots too (its own Summary tab); this checks whether
# Panel's own pn.Tabs carries that grouping pattern cleanly. Grouping
# follows panels_from_scan's own list order/index, so the two only ever
# need to agree on ORDER, not be kept in sync field-by-field.
SCAN_TAB_GROUPS = [
    ("Profiles", [0, 1]),        # Temperature, Heating
    ("Fusion & Neutrons", [2, 3]),  # Fusion power, Neutron rate
    ("Confinement", [4, 5]),     # Times, Toroidal beta
]
SCAN_TAB_FIGSIZE = (6.4, 3.0)  # one row x 2 panels, per tab


def build_scan_tabs(zoom: float) -> pn.Tabs:
    n_e, panels = panels_from_scan(state["scan"])
    w_in, h_in = SCAN_TAB_FIGSIZE[0] * zoom, SCAN_TAB_FIGSIZE[1] * zoom
    fs = 8 * zoom
    tabs = []
    for title, idxs in SCAN_TAB_GROUPS:
        fig = plt.Figure(figsize=(w_in, h_in), dpi=DPI)
        axes = fig.subplots(1, len(idxs))
        for ax, i in zip(axes, idxs):
            panel_title, series = panels[i]
            for label, y in series:
                ax.plot(n_e, y, label=label)
            ax.set_title(panel_title, fontsize=fs * 1.15)
            ax.set_xlabel("n_e [1e20 m^-3]", fontsize=fs * 0.85)
            ax.tick_params(labelsize=fs * 0.8)
            if len(series) > 1:
                ax.legend(fontsize=fs * 0.8)
            ax.grid(alpha=0.3)
        fig.tight_layout()
        # Static (interactive=False): see app_summary.py's README section
        # ("the ipympl dead end") for why -- width/height derived from the
        # exact figsize*dpi used to build the figure are trustworthy here.
        w_px, h_px = int(w_in * DPI), int(h_in * DPI)
        pane = pn.pane.Matplotlib(fig, dpi=DPI, tight=True, width=w_px, height=h_px)
        tabs.append((title, pane))
    return pn.Tabs(*tabs)


GEOM_FIGSIZE = (8.4, 4.2)  # side by side, not stacked -- see note below
GEOM_DPI = 100


def build_geometry_pane(zoom: float = 1.0) -> pn.pane.Matplotlib:
    """Two panels reusing hi_jass_app.py's own drawing logic, SIDE BY SIDE:
    left = tokamak + NBI top-view geometry (_render_deposition's subplot
    221, minus the chord/attenuation overlay, which needs the full
    deposition machinery this prototype doesn't carry); right = the Miller
    D-shape plasma poloidal cross-section (_render_scan's ax_s panel).

    Originally stacked vertically (2 rows x 1 col) in a tall/narrow figure;
    live-browser testing showed the lower panel clipped -- a pn.Row's flex
    layout does not give a tall Matplotlib pane the room its own declared
    height asks for the way a plain block layout would. Side by side avoids
    the tall aspect ratio (and the clipping) entirely.

    Both panels read straight off `model.plasma`/`model.beams`, so they're
    always in sync with whatever Run last set -- no separate state entry
    needed.

    `zoom` scales figsize (and font sizes, same `fs = base * zoom` pattern
    as `build_scan_tabs`/`app_summary.py`) -- shares ZOOM_LEVELS/state["zoom_idx"]
    with the Scan grid's Zoom +/- buttons, per the user's request to have
    Zoom also apply to these figures in Operating-point view, not just Scan.
    """
    plasma = model.plasma
    R0, a = plasma.major_radius, plasma.minor_radius
    w_in, h_in = GEOM_FIGSIZE[0] * zoom, GEOM_FIGSIZE[1] * zoom
    fig = plt.Figure(figsize=(w_in, h_in), dpi=GEOM_DPI)
    fs = 8 * zoom

    # left: tokamak + NBI top view (torus outline, centrepost, beam chords)
    ax1 = fig.add_subplot(121)
    th = np.linspace(0.0, 2.0 * np.pi, 240)
    for r, st in ((R0 - a, "-"), (R0 + a, "-"), (R0, "--")):
        ax1.plot(r * np.cos(th), r * np.sin(th), st, color="0.6", lw=1.0)
    r_cp = plasma.centrepost_radius if getattr(plasma, "centrepost_radius", -1.0) > 0.0 else (R0 - a)
    ax1.fill(r_cp * np.cos(th), r_cp * np.sin(th), color="0.75", zorder=0)
    colors = ["tab:blue", "tab:orange", "tab:green", "tab:red"]
    nb = len(model.beams)
    for i, beam in enumerate(model.beams):
        c = colors[i % len(colors)]
        phi = np.deg2rad(38.0 * (i - (nb - 1) / 2.0))
        Rt = min(float(beam.tangent_R_m or R0), R0 + a)
        p = np.array([Rt * np.cos(phi), Rt * np.sin(phi)])
        d = np.array([-np.sin(phi), np.cos(phi)])
        t_entry, t_end = -0.6 * a, 0.6 * a
        if not beam.co_current:
            t_entry, t_end = -t_end, -t_entry
            d = -d
        p1, p2 = p + d * t_entry, p + d * t_end
        ax1.plot([p1[0], p2[0]], [p1[1], p2[1]], color=c, lw=1.5, alpha=0.9)
        ax1.annotate("", xy=(p1 + (p2 - p1) * 0.55), xytext=p1,
                      arrowprops=dict(arrowstyle="-|>", color=c, lw=1.7))
        ax1.plot([p[0]], [p[1]], "o", color=c, ms=4)
        ax1.text(p2[0] * 1.06, p2[1] * 1.06,
                  f"NBI-{i + 1} ({'co' if beam.co_current else 'ctr'})",
                  color=c, fontsize=fs * 0.85, ha="center", va="center")
    lim = (R0 + a) * 1.32
    ax1.set_xlim(-lim, lim)
    ax1.set_ylim(-lim, lim)
    ax1.set_aspect("equal")
    ax1.set_title("Tokamak + NBI geometry (top view)", fontsize=fs * 1.15, fontweight="bold")
    ax1.set_xlabel("X [m]", fontsize=fs)
    ax1.set_ylabel("Y [m]", fontsize=fs)
    ax1.tick_params(labelsize=fs * 0.85)
    ax1.grid(alpha=0.2)

    # right: plasma poloidal cross-section (Miller D-shape)
    ax2 = fig.add_subplot(122)
    theta = np.linspace(0.0, 2.0 * np.pi, 400)
    delta = np.clip(plasma.triangularity, -0.999, 0.999)
    ax2.plot(R0 + a * np.cos(theta + np.arcsin(delta) * np.sin(theta)),
              plasma.elongation * a * np.sin(theta))
    ax2.plot(R0, 0.0, marker="+", color="tab:red", markersize=9, markeredgewidth=1.5)
    ax2.set_title(
        f"Plasma shape: $R_0$={R0:.2f}, $a$={a:.2f}, "
        f"$\\kappa$={plasma.elongation:.2f}, $\\delta$={plasma.triangularity:.2f}",
        fontsize=fs * 1.05, fontweight="bold")
    ax2.set_xlabel("R [m]", fontsize=fs)
    ax2.set_ylabel("Z [m]", fontsize=fs)
    ax2.tick_params(labelsize=fs * 0.85)
    ax2.set_aspect("equal")
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    w_px, h_px = int(w_in * GEOM_DPI), int(h_in * GEOM_DPI)
    return pn.pane.Matplotlib(fig, dpi=GEOM_DPI, tight=True, width=w_px, height=h_px)


# ------------------------------------------------------------------ results
DASH_WIDTH = 420  # was stretch_width (full results area) -- too wide with
                   # nothing else in the row; now fixed so the geometry
                   # column has room to its right.

# max-height + overflow-y so the (long) Dashboard list scrolls inside its own
# box instead of pushing the page down; overflow-x still needed for the
# Scan grid at high zoom levels (same reasoning as app_summary.py's plot_slot).
results_slot = pn.Column(
    sizing_mode="stretch_width",
    styles={"overflow-x": "auto", "overflow-y": "auto", "max-height": "80vh"},
)
zoom_label = pn.pane.Markdown(f"**{int(ZOOM_LEVELS[state['zoom_idx']] * 100)}%**")


def refresh_results() -> None:
    if mode_radio.value == "Scan":
        results_slot[:] = [build_scan_tabs(ZOOM_LEVELS[state["zoom_idx"]])]
    else:
        # Two columns: text Dashboard (own scroll box, fixed width -- it
        # used to take the WHOLE results area via stretch_width, which is
        # why it looked too wide) + geometry (top-view NBI + plasma shape),
        # both reflecting whatever Run last solved.
        dash_pane = pn.pane.HTML(
            dashboard_html(state["op"]), width=DASH_WIDTH,
            styles={"max-height": "70vh", "overflow-y": "auto", "display": "block"},
        )
        # Fresh VSplitter each render, same as dash_pane/geometry pane
        # themselves: it's stateless (looks up its neighbour live on every
        # drag, not at construction time), so there's no reason to persist
        # one across Mode/Run refreshes -- simpler than tracking identity.
        results_slot[:] = [pn.Row(dash_pane, VSplitter(sizing_mode="stretch_height"),
                                   build_geometry_pane(ZOOM_LEVELS[state["zoom_idx"]]))]
    zoom_label.object = f"**{int(ZOOM_LEVELS[state['zoom_idx']] * 100)}%**"


def set_zoom(delta: int) -> None:
    state["zoom_idx"] = max(0, min(len(ZOOM_LEVELS) - 1, state["zoom_idx"] + delta))
    refresh_results()


mode_radio.param.watch(lambda event: refresh_results(), "value")
refresh_results()  # initial render, now that build_scan_tabs/dashboard_html both exist


# --------------------------------------------------------------- input rail
zoom_out_btn = pn.widgets.Button(name="Zoom −", width=90, stylesheets=[BUTTON_CSS])
zoom_in_btn = pn.widgets.Button(name="Zoom +", width=90, stylesheets=[BUTTON_CSS])
zoom_out_btn.on_click(lambda event: set_zoom(-1))
zoom_in_btn.on_click(lambda event: set_zoom(+1))
zoom_row = pn.Row(zoom_out_btn, zoom_in_btn, zoom_label)

RAIL_WIDGET_WIDTH = 230  # narrower than the rail's own 260px -- breathing room

# label-left, field-right rows -- hi_jass_app.py's own 2-column layout for
# numeric entries (_add_entries: CTkLabel at grid column=0, a width=120
# CTkEntry at column=1), which reads much better for a long field list than
# Panel's own FloatInput default of drawing its name ABOVE the field. Field
# width (120px) matches the real app's own entry width exactly.
LABEL_WIDTH = 95
FIELD_WIDTH = 120


def labeled_row(label: str, widget, field_width: int | None = FIELD_WIDTH,
                 label_width: int = LABEL_WIDTH) -> pn.Row:
    widget.name = ""  # suppress the widget's own above-field label
    if field_width is None:
        # Let the field stretch to fill whatever room the row has, instead
        # of a fixed pixel width -- needed for the Confinement dropdown,
        # whose longest option ("IPB98(y,2) ELMy H-mode") got clipped
        # behind its own chevron at a plain numeric-entry width (120px).
        widget.width = None
        widget.sizing_mode = "stretch_width"
    else:
        widget.width = field_width
    return pn.Row(pn.pane.Markdown(f"**{label}**", width=label_width, margin=(8, 0, 0, 5)),
                  widget, margin=(0, 0, 0, 0), sizing_mode="stretch_width")


preset_select = pn.widgets.Select(
    name="Preset", options=list(PRESETS_UI), value="DANTE", width=RAIL_WIDGET_WIDTH,
)

r0_input = pn.widgets.FloatInput(value=model.plasma.major_radius,
                                  start=0.1, end=10.0, step=0.05)
a_input = pn.widgets.FloatInput(value=model.plasma.minor_radius,
                                 start=0.05, end=5.0, step=0.05)
bt_input = pn.widgets.FloatInput(value=model.plasma.toroidal_field,
                                  start=0.1, end=15.0, step=0.1)
ip_input = pn.widgets.FloatInput(value=model.plasma.plasma_current / 1e6,
                                  start=0.05, end=20.0, step=0.1)

equip_checkbox = pn.widgets.Checkbox(
    name="e-i equipartition", value=model.plasma.enable_equipartition,
)

confinement_select = pn.widgets.Select(
    options=list(CONFINEMENT_MODES), value="Fixed tauE (input)",
)

# Sections wrapped in titled, collapsible Cards -- the Panel equivalent of
# hi_jass_app.py's own CollapsibleSection frames, matching its actual
# section names/grouping/default-expanded state (Plasma starts expanded,
# Losses starts collapsed) so this scales the same way the real rail does:
# a future NBI-1/NBI-2/"Aux heating (ECRH/ICRH)" section would each just be
# another one of these, with labeled_row() entries inside.
CARD_STYLE = dict(margin=(0, 0, 8, 0), header_background=BG_GRAY, sizing_mode="stretch_width")

presets_card = pn.Card(preset_select, title="Presets", **CARD_STYLE)
plasma_card = pn.Card(
    labeled_row("R0 [m]", r0_input),
    labeled_row("a [m]", a_input),
    labeled_row("B0 [T]", bt_input),
    labeled_row("Ip [MA]", ip_input),
    equip_checkbox,
    title="Plasma", collapsed=False, **CARD_STYLE,
)
losses_card = pn.Card(
    labeled_row("Confinement", confinement_select, field_width=175, label_width=70),
    title="Losses", collapsed=True, **CARD_STYLE,
)

run_btn = pn.widgets.Button(name="▶  Run", button_type="primary", stylesheets=[BUTTON_CSS])
status = pn.pane.Markdown("Ready", styles={"color": "gray"})

config_download = SaveAsButton(width=RAIL_WIDGET_WIDTH)
config_upload = pn.widgets.FileInput(accept=".json", width=RAIL_WIDGET_WIDTH)


def solve_and_refresh() -> None:
    status.object = "Running..."
    # Keep the Save-As button's content current regardless of whether the
    # solve below succeeds -- it only reflects INPUT state (rail widget
    # values), not solve results, so there's no reason to gate it on
    # success.
    config_download.content = json.dumps(build_config_dict(), indent=2)
    try:
        state["scan"] = model.density_scan()
        state["op"] = model.operating_point()
        refresh_results()
        status.object = "Ready"
    except Exception as exc:  # surface, don't crash the session
        status.object = f"Error: {exc}"


def run_clicked(event) -> None:
    model.plasma.major_radius = r0_input.value
    model.plasma.minor_radius = a_input.value
    model.plasma.toroidal_field = bt_input.value
    model.plasma.plasma_current = ip_input.value * 1e6
    model.plasma.enable_equipartition = equip_checkbox.value
    ee_mode, ei_mode = CONFINEMENT_MODES[confinement_select.value]
    model.plasma.tau_Ee_mode = ee_mode
    model.plasma.tau_Ei_mode = ei_mode
    solve_and_refresh()


def apply_preset(name: str) -> None:
    """Reconfigure R0/a/kappa/delta/B0/Ip/n_e0/Z_eff/D-T mix/confinement
    AND the beam list all at once, matching hi_jass_app.py's own device
    -preset mechanism (a gap flagged after the previous round of testing --
    only individual fields had been tried here, never a preset that
    reconfigures several things together, including replacing model.beams).
    """
    cfg = PRESETS_UI[name]
    p = model.plasma
    p.major_radius = cfg["major_radius"]
    p.minor_radius = cfg["minor_radius"]
    p.elongation = cfg["elongation"]
    p.triangularity = cfg["triangularity"]
    p.toroidal_field = cfg["toroidal_field"]
    p.plasma_current = cfg["plasma_current_MA"] * 1e6
    p.central_density = cfg["central_density"]
    p.effective_charge = cfg["effective_charge"]
    p.deuterium_fraction = cfg["deuterium_fraction"]
    p.tritium_fraction = cfg["tritium_fraction"]
    ee_mode, ei_mode = CONFINEMENT_MODES[cfg["confinement_mode"]]
    p.tau_Ee_mode = ee_mode
    p.tau_Ei_mode = ei_mode
    model.beams = [
        BeamParams(species=sp, power_MW=pw, beam_energy_keV=en,
                   tangent_R_m=cfg["major_radius"], co_current=co,
                   shine_through_model="janev_suzuki")
        for sp, pw, en, co in cfg["beams"]
    ]

    # reflect onto the visible rail widgets too, so the UI matches the model
    r0_input.value = p.major_radius
    a_input.value = p.minor_radius
    bt_input.value = p.toroidal_field
    ip_input.value = p.plasma_current / 1e6
    confinement_select.value = cfg["confinement_mode"]

    solve_and_refresh()


def build_config_dict() -> dict:
    return {
        "preset": preset_select.value,
        "R0": r0_input.value, "a": a_input.value, "B0": bt_input.value, "Ip": ip_input.value,
        "equipartition": equip_checkbox.value,
        "confinement": confinement_select.value,
        "mode": mode_radio.value,
        "zoom_idx": state["zoom_idx"],
    }


def apply_config(cfg: dict) -> None:
    """Load a previously saved config. Deliberately round-trips through a
    browser-local JSON file (FileDownload/FileInput), NOT a server-side
    settings file the way hi_jass_app.py's own ~/.hi_jass/settings.json
    does -- a shared server file would leak between concurrent users'
    sessions, exactly the thing multi-session testing (see README) checks
    is NOT happening.

    Applies the named preset FIRST, so the beam list/confinement mode/etc.
    all match that device's baseline, then overlays whatever the saved
    file had for the individual fields -- covers a config saved after the
    user tweaked a field away from the raw preset.
    """
    preset_name = cfg.get("preset")
    if preset_name in PRESETS_UI:
        # Call directly rather than relying on the preset_select watcher:
        # if the saved config's preset happens to already match the
        # widget's current value, assigning .value is a no-op and the
        # watcher never fires, silently skipping the beam-list reset.
        apply_preset(preset_name)
        preset_select.value = preset_name  # keep the widget display in sync
    if "R0" in cfg:
        r0_input.value = cfg["R0"]
    if "a" in cfg:
        a_input.value = cfg["a"]
    if "B0" in cfg:
        bt_input.value = cfg["B0"]
    if "Ip" in cfg:
        ip_input.value = cfg["Ip"]
    if "equipartition" in cfg:
        equip_checkbox.value = cfg["equipartition"]
    if "confinement" in cfg:
        confinement_select.value = cfg["confinement"]
    if "mode" in cfg:
        mode_radio.value = cfg["mode"]
    if "zoom_idx" in cfg:
        state["zoom_idx"] = cfg["zoom_idx"]
    run_clicked(None)


def on_config_upload(event) -> None:
    if not config_upload.value:
        return
    try:
        cfg = json.loads(config_upload.value.decode("utf-8"))
        apply_config(cfg)
        status.object = f"Config loaded ({cfg.get('preset', '?')})"
    except Exception as exc:
        status.object = f"Error loading config: {exc}"


run_btn.on_click(run_clicked)
preset_select.param.watch(lambda event: apply_preset(event.new), "value")
config_upload.param.watch(on_config_upload, "value")
config_download.content = json.dumps(build_config_dict(), indent=2)  # so Save-As works pre-Run too

config_card = pn.Card(config_download, config_upload, title="Config file", **CARD_STYLE)

rail = pn.Column(
    "### Inputs",
    zoom_row,
    pn.layout.Divider(),
    mode_radio,
    pn.layout.Divider(),
    presets_card,
    plasma_card,
    losses_card,
    pn.layout.Divider(),
    run_btn,
    status,
    config_card,
    width=260,
    margin=(0, 25, 0, 0),  # breathing room from the results grid to its right
)

# ------------------------------------------------------------------- page
page = pn.Column(
    "# HI-Jass → Panel prototype #3: rail + results, like the real app",
    "Edit the inputs on the left (real `HotJassModel` fields), click **Run** "
    "to re-solve. The **Mode** buttons switch the results area between the "
    "text **Operating point** Dashboard (hover a label for a tooltip) and "
    "the **Scan** plot grid. Real DANTE-preset defaults. Zoom +/- from "
    "prototype #2 carried over unchanged (Scan mode only).",
    pn.Row(rail, VSplitter(sizing_mode="stretch_height"), results_slot),
    styles={"background-color": BG_GRAY},
)
page.servable(title="HI-Jass Panel prototype 3")
