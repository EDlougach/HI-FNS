"""HI-Jass -> Panel prototype #4: a Windows-style MODAL DIALOG, testing every
dialog-specific interaction pattern needed for a desktop-app feel -- not a
full app page like app.py/app_dashboard.py/app_summary.py.

Untracked spike folder (Panel_proto/ is git-ignored), not wired into the main
app. See README.md for how earlier prototypes were actually verified (a
headless google-chrome + Chrome DevTools Protocol screenshot pipeline, since
there's no display in this sandbox) -- the same method applies here.

What this specifically tests (each should get a README finding once
screenshot-verified, positive or negative):
  1. pn.Modal opened automatically on load, sized SMALLER than the browser
     viewport (width=880 x height=720) -- "a dialog", not a full page.
  2. background_close=False -- clicking the dark backdrop must NOT dismiss
     it (real Windows modal dialogs block until you act on a button).
  3. show_close_button=False -- Panel's own generic close X is hidden;
     instead a hand-built title bar (with its own "x" button) lives INSIDE
     the modal's object list, styled via the Modal's `stylesheets=` hook
     (injected into its shadow root -- NOT via pn.extension(raw_css=...),
     which the VSplitter work already found doesn't reach a shadow root).
  4. Standard controls: Select (dropdown), 2x RadioButtonGroup, 2x
     FloatSlider, Checkbox -- reactively redrawing a real DANTE NBI-geometry
     Matplotlib figure (adapted from hi_jass_app.py's
     _render_deposition() top-view panel) in the dialog's centre, so the
     dialog is doing real work, not just holding static widgets.
  5. Static (interactive=False) pn.pane.Matplotlib inside a Modal, sized
     from figsize*dpi -- the README's "confirmed working reliably" path;
     deliberately AVOIDS the ipympl/ interactive=True dead end app.py hit.
  6. OK / Cancel / Exit as three DISTINCT dialog actions:
       OK     -- reads all widget values into a status readout placed on the
                 BACKDROP page (not inside the modal's own footer -- that
                 was tried first and confirmed broken: the readout vanishes
                 the instant modal.open=False hides everything inside it,
                 in the same callback, before the user can ever see it).
                 Closes the modal.
       Cancel -- resets widgets to their defaults (which re-fires the
                 reactive redraw via the same watchers), closes.
       Exit   -- meant to end the session Windows-dialog-style. A
                 client-side `window.close()` was tried (js_on_click) but
                 REMOVED after testing: it actually closes a tab whose
                 navigation history has exactly one entry (confirmed -- the
                 tab vanishes from CDP's /json/list), which is the fresh
                 single-navigation tab this prototype's own screenshot
                 pipeline happens to create, but NOT a normal multi-entry
                 desktop-browser tab (confirmed separately, refused per
                 spec) -- and even that refusal left the page's Python
                 round-trip broken (see the comment above `exit_button`).
                 Exit is Python-only now: hides the modal, shows a plain
                 "you may close this browser tab" message on the backdrop.
  7. A 3-way View switch (RadioButtonGroup: Geometry / Multi-plot / Text)
     for the centre pane, inside a fixed-height pn.Column(scroll="y-auto"):
       Geometry   -- the single reactive plot from point 4, unchanged.
       Multi-plot -- 3 stacked Matplotlib panes (reactive top-view + a
                     static poloidal D-shape + a static beam-power bar),
                     deliberately taller than the box, to test the
                     scrollbar actually appearing on overflow.
       Text       -- a References-tab-style panel: real citations (copied
                     from hi_jass_app.py's own REFERENCES dict, not
                     fabricated) as clickable Markdown links, plus GitHub/
                     feedback Buttons wired with a bare js_on_click (no
                     Python on_click alongside it -- see the Exit finding
                     above for why that combination is the risky one).
  8. A SECOND pn.Modal, opened from a button INSIDE the first (parent)
     dialog -- "Open sub-dialog...". Tests whether a dialog can launch
     another dialog on top of itself, both real independent pn.Modal
     instances on the same page.
  9. A pn.layout.FloatPanel ("Show live notes" button) -- a genuinely
     NON-modal floating window (draggable, no dimmed backdrop, doesn't
     block the parent dialog) as the answer to "can it be un-modal too".
 10. A real background calculation (HotJassModel.operating_point() over the
     11-point D:T scan from docs/dante_dt_split_neutron_yield.py) launched
     via threading.Thread + pn.state.execute() for thread-safe UI updates,
     driving a determinate pn.indicators.Progress bar (not just
     decorative -- value tracks completed points) and a
     pn.indicators.LoadingSpinner as the "busy/clock" indicator, exactly
     the pattern a longer HotJassModel scan in a real dialog-based GUI
     would need.
 11. The MAIN dialog defaults to near-fullscreen (90vw x 93vh) AND is
     resizable by dragging its bottom-right corner (native CSS
     `resize: both`), both at once -- see MAIN_MODAL_CSS's own comment for
     why the two don't fight (an !important size rule would have beaten
     the browser's own resize-drag inline style on every frame; a plain
     rule doesn't, and Modal(sizing_mode="stretch_both") is what keeps
     Bokeh from emitting a competing inline pixel width/height of its own
     in the first place). The child sub_modal stays fixed-size on purpose.

Points 12-18 below cover GUI_design_next_steps.txt's follow-up list -- full
mechanism detail lives in the inline comment right above each piece of code
(RADIO_CSS-style) and in README.md's own dedicated section; this is just
the index:
 12. A typed, VALIDATED TextInput (central density) -- parsed and
     bounds-checked by hand (a FloatInput/spinner auto-clamps, which never
     lets an invalid value exist to show an error for), with a real error
     state (red border + inline message) and a real consequence: it gates
     the D:T scan via an error dialog, not just a disabled control.
 13. pn.Accordion replacing the flat Beam-controls Card, grouped by what
     each section is FOR (direction / geometry / plasma & display) --
     tests whether the "several collapsible sections" pattern survives
     inside a resizable pn.Modal body.
 14. A toast (pn.state.notifications) alongside the backdrop status line on
     OK/Cancel -- and a dedicated red-titlebar error pn.Modal (reusing the
     same machinery as sub_modal) for the density-validation failure.
 15. Minimize/maximize on the MAIN dialog's own title bar (3 CSS variants
     of MAIN_MODAL_CSS's own approach, swapped via modal.stylesheets); a
     SECOND independent FloatPanel to test multiple simultaneous floating
     windows and jsPanel's native bring-to-front-on-click.
 16. Cooperative cancellation of the running D:T scan (threading.Event,
     checked once per step -- Python threads can't be force-killed) and a
     re-verification that this file's threading pattern still keeps two
     browser sessions fully isolated (confirmed: started the scan in one
     CDP tab, screenshotted a second, still "Idle").
 17. Save/Load settings AS JSON from buttons inside the open modal
     (FileDownload + FileInput) -- confirms a real native browser
     file-picker (not the File System Access folder-picker already covered
     in app_dashboard.py) behaves normally while a pn.Modal's dark overlay
     is on screen.
 18. Enter/Escape keyboard shortcuts, routed to whichever dialog is
     topmost (sub_modal > error_modal > main modal) by checking each
     .dialog-container's own computed `display`, since Modal hides via a
     CSS class rather than removing its DOM (see the FloatPanel status
     finding in point 9). A pn.pane.HTML's embedded <script> DOES execute
     (confirmed with an isolated test) -- the bug that initially made this
     look broken was elsewhere: querySelectorAll never crosses a shadow
     boundary, so hunting for <button> inside a found .dialog-container
     needs the SAME recursive shadow-root walk used to find the container
     in the first place, not a plain nested querySelectorAll.
 19. The I_p arrow lives on the magnetic axis (the R0 circle, dashed) --
     moved there from the plasma EDGE (R0+a) per a direct user request --
     and animates around that axis via a pn.state.add_periodic_callback
     (120ms tick, independent of the scan's own 11 per-step updates)
     started when "Run D:T scan..." begins and stopped in _done() (which
     runs for both a normal finish and a cancellation), imitating a real
     toroidal current flowing while a calculation is in progress.
 20. A gray / turquoise / violet 3D raised button palette, ported from
     app_dashboard.py's own BUTTON_CSS (same gradient + lip-shadow + press-in
     construction) via `_raised_button_css()`: turquoise for primary/confirm
     actions (OK, sub-dialog Close, error Dismiss, Run scan, GitHub link,
     Save (PDF)), gray for secondary/neutral ones (Cancel, Exit, Cancel
     scan, the dialog-launcher/save-settings buttons), and violet as the
     RadioButtonGroup's own selected/active state (RADIO_CSS, replacing the
     earlier flat blue).
 21. A THIRD independent pn.Modal (`assumptions_modal`, opened by
     "Assumptions..." in dialog_tools_row): a scrollable Markdown document of
     real, condensed HI-Jass physics assumptions with actual LaTeX equations
     (pn.extension("mathjax"), the whole rendering mechanism -- no separate
     widget needed) alongside SAVE (PDF) / Close. ASSUMPTIONS_BLOCKS is the
     one source for both the on-screen Markdown and the PDF (built with
     matplotlib's own PdfPages/mathtext, same FileDownload(callback=...)
     pattern already proven for Save settings), restricted to the LaTeX
     subset both MathJax and mathtext render identically.

Run:      .venv/bin/panel serve Panel_proto/app_dialog.py --show
Headless: .venv/bin/panel serve Panel_proto/app_dialog.py --address 0.0.0.0 --port 8000
          (pick any free, Chrome-"safe" port -- 5006 is Panel/Bokeh's own
          default and may already be taken by another prototype; Chrome
          outright refuses a handful of ports as unsafe, e.g. 5061)
"""

import io
import json
import os
import sys
import textwrap
import threading
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import panel as pn
from matplotlib.backends.backend_pdf import PdfPages

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hotjass import physics
from hotjass_core import BeamParams, HotJassModel, PlasmaParams

# jsPanel (FloatPanel's backing library) always self-assigns z-index from
# its own global auto-incrementing counter (jsPanel.ziBase = 100, see
# panel/dist/bundled/floatpanel/jspanel4@4.12.0/dist/jspanel.js) -- a
# per-instance `config={"zIndex": ...}` is silently ignored (confirmed:
# inspected the live .jsPanel element's inline style after passing that
# config, it still read "100"). That leaves it WAY below pn.Modal's own
# .dialog-overlay/.dialog-content (z-index 100001/100002 -- see MODAL_CSS's
# neighbourhood), so an open FloatPanel rendered behind an open Modal
# appears dimmed by the modal's dark scrim instead of on top of it --
# confirmed by screenshot before this fix. Since jsPanel's z-index is set
# as an INLINE style on a plain <div class="jsPanel"> that's a direct
# child of <body> (confirmed via a light-DOM query, not inside any shadow
# root), a global `!important` rule reaches it -- unlike the Modal's own
# internals, which live inside a shadow root that pn.extension(raw_css=...)
# can NOT reach (see the per-component `stylesheets=` comments below for
# that case). !important is safe here specifically because nothing ever
# needs to drag-resize the live-notes FloatPanel the way the main dialog's
# corner handle does, so there's no later legitimate inline-style update to
# fight (contrast with why MAIN_MODAL_CSS deliberately avoids !important).
pn.extension("modal", "floatpanel", "mathjax", notifications=True,
             raw_css=[".jsPanel { z-index: 100100 !important; }"])

# --------------------------------------------------------------- DANTE defaults
# Copied straight from hotjass_core.HotJassModel.__init__ / hi_jass_app.py's
# own PLASMA_PRESETS["DANTE"] -- same convention app_dashboard.py already
# uses (duplicated on purpose, this is a throwaway spike, not wired to the
# real app).
PLASMA = PlasmaParams()  # major_radius=0.65, minor_radius=0.35, elongation=2.2, ...
R0, A_MIN = PLASMA.major_radius, PLASMA.minor_radius

# --------------------------------------------------------------------- CSS
# Injected via Modal(stylesheets=[...]) -- lands INSIDE the Modal's own
# shadow root (Layoutable.stylesheets), unlike pn.extension(raw_css=...)
# which only reaches the main document.
MODAL_CSS = """
.dialog-content {
    padding: 0 !important;
    border-radius: 6px;
    border: 1px solid #86a3c7;
    box-shadow: 0 10px 34px rgba(0,0,0,.45);
    font-family: "Segoe UI", Tahoma, Arial, sans-serif;
    overflow: hidden;
}
"""

# Resizable-by-drag, default-near-fullscreen variant of the above, for the
# MAIN dialog only (the sub-dialog stays fixed-size -- resize handles on a
# small "Advanced settings" popup would be pointless). The width/height
# here are plain (NOT !important) rules on purpose: Modal(sizing_mode=
# "stretch_both") makes Bokeh stop emitting its own inline pixel width/
# height (confirmed via getComputedStyle -- it only sets small inline
# min-width/min-height instead), which leaves these vw/vh rules free to
# actually apply (a plain external rule loses to ANY inline style, but
# there's no competing inline width/height left to lose to). The browser's
# native `resize: both` drag then writes a FRESH inline width/height onto
# the element on every drag step -- since that's a real inline style, it
# correctly outranks these plain vw/vh rules afterward, so the drag
# actually sticks. An !important version of this rule would have instead
# permanently pinned the size and fought the resize on every frame.
MAIN_MODAL_CSS = MODAL_CSS + """
.dialog-content {
    width: 90vw;
    height: 93vh;
    resize: both;
    overflow: auto;
    min-width: 480px;
    min-height: 400px;
}
"""

TITLEBAR_STYLE = {
    "background": "linear-gradient(180deg, #3f7fd8 0%, #2a5fb8 100%)",
    "color": "white",
    "padding": "6px 6px 6px 12px",
    "font-family": "'Segoe UI', Tahoma, Arial, sans-serif",
    "font-size": "13px",
    "font-weight": "600",
    "align-items": "center",
}
BODY_STYLE = {"background": "#f0f0f0", "padding": "14px", "font-family": "'Segoe UI', Tahoma, Arial, sans-serif"}
FOOTER_STYLE = {
    "background": "#f0f0f0", "padding": "10px 14px 14px 14px",
    "border-top": "1px solid #d9d9d9", "font-family": "'Segoe UI', Tahoma, Arial, sans-serif",
}
# All the clickable actions live in a bar right under the title, not at the
# bottom: when the dialog is dragged smaller (the resize handle added
# above), the BOTTOM of the box is exactly what gets clipped/scrolled away
# first -- confirmed by shrinking it and watching OK/Cancel/Exit disappear
# before anything else. Putting every button (OK/Cancel/Exit, the two
# dialog-launcher buttons, Run scan) in one bar directly below the title
# bar means they stay reachable at any dialog size; only the Beam-controls
# Card and the View content area (which already scroll internally) end up
# in the part that can get visually squeezed.
ACTION_BAR_STYLE = {
    "background": "#f0f0f0", "padding": "10px 14px",
    "border-bottom": "1px solid #d9d9d9", "font-family": "'Segoe UI', Tahoma, Arial, sans-serif",
}
# box-sizing: border-box on both -- confirmed real bug, reported by the
# user with a screenshot: without it, an element's `padding`+`border` are
# added ON TOP OF its explicit width= (the CSS default, content-box), so
# controls (Accordion, width=260, 6px padding + 1px border here) actually
# rendered ~14px wider than the 260px the body Row's flex layout allocated
# for it -- overlapping into the neighbouring right_col's "View:" label,
# visible in the screenshot as the card's right edge/shadow encroaching
# past where it should stop. border-box makes padding+border count INSIDE
# the declared width instead, matching what the width= number actually
# means everywhere else in this file.
CARD_STYLE = {
    "background": "white", "border": "1px solid #c8c8c8", "border-radius": "4px",
    "padding": "6px", "box-sizing": "border-box",
}
CONTENT_STYLE = {
    "background": "white", "border": "1px solid #ddd", "border-radius": "4px",
    "padding": "8px", "box-sizing": "border-box",
}
WIN_BTN = {"width": "84px", "border-radius": "3px"}

# Real citations copied verbatim from hi_jass_app.py's own REFERENCES dict
# (a subset relevant to what this dialog's beams/geometry actually use) --
# not fabricated for this prototype. REPO_URL/feedback address likewise
# copied from hi_jass_app.py's own constants, same duplication convention as
# the rest of Panel_proto/.
REPO_URL = "https://github.com/EDlougach/HI-Jass"
FEEDBACK_MAILTO = "mailto:eugenia.dlougach@real-nbi.com?subject=HI-Jass%20feedback"
REFERENCE_ENTRIES = [
    ("DANTE - internal low-aspect design point; no external publication.", ""),
    ("Janev, Boley & Post, Nucl. Fusion 29 (1989) 2125 - beam stopping cross-sections", ""),
    ("Rivière, Nucl. Fusion 11 (1971) 363 - attenuation of fast neutral hydrogen beams", ""),
    ("Bosch & Hale, Nucl. Fusion 32 (1992) 611 - improved D-T fusion reactivity & cross-section",
     "https://doi.org/10.1088/0029-5515/32/4/I07"),
    ("Wesson, Tokamaks (4th ed., Oxford, 2011) - Sect. 3.10 particle orbits; neoclassical estimates", ""),
    ("Hinton, Wiley, Düchs, Furth & Rutherford, Phys. Rev. Lett. 29 (1972) 698 - "
     "finite-orbit neoclassical ion transport", "https://doi.org/10.1103/PhysRevLett.29.698"),
    ("Goldston, White & Boozer, Phys. Rev. Lett. 47 (1981) 1004 - confinement of high-energy trapped particles",
     "https://doi.org/10.1103/PhysRevLett.47.1004"),
    ("NRL Plasma Formulary (2019 rev.) - collision rates, thermal equilibration",
     "https://www.nrl.navy.mil/News-Media/Publications/nrl-plasma-formulary/"),
]


# ------------------------------------------------------------- geometry plot
def render_geometry(beam2_species: str, dir1_co: bool, dir2_co: bool,
                     rt1: float, rt2: float, show_ip: bool,
                     ip_phase: float = 0.4) -> plt.Figure:
    """DANTE top-down NBI targeting geometry -- adapted from
    hi_jass_app.py's _render_deposition() subplot(221), trimmed to only what
    a small dialog figure needs (no birth-rate/attenuation subpanels).

    ip_phase [rad]: current angular position of the I_p arrow along the
    magnetic axis (the R0 circle, dashed) -- previously fixed at the plasma
    EDGE (R0+a); moved to the axis per a direct user request, and made a
    parameter (rather than a fixed angle) so a periodic callback can
    animate it going around during a running scan, imitating current
    actually flowing around the torus. Static (show_ip alone, no
    animation) callers just use the default.
    """
    a = A_MIN
    beams = [
        BeamParams(species="D", beam_energy_keV=120.0, tangent_R_m=rt1, co_current=dir1_co),
        BeamParams(species=beam2_species, beam_energy_keV=180.0, tangent_R_m=rt2, co_current=dir2_co),
    ]
    colors = ["tab:blue", "tab:orange"]
    rcp = PLASMA.centrepost_radius if PLASMA.centrepost_radius > 0.0 else (R0 - a)

    fig = plt.Figure(figsize=(5.6, 5.0), dpi=100)
    ax = fig.add_subplot(111)
    th = np.linspace(0.0, 2.0 * np.pi, 240)
    for r, st in ((R0 - a, "-"), (R0 + a, "-"), (R0, "--")):
        ax.plot(r * np.cos(th), r * np.sin(th), st, color="0.6", lw=1.0)
    ax.fill(rcp * np.cos(th), rcp * np.sin(th), color="0.75", zorder=0)
    ax.text(0.0, 0.0, "post", ha="center", va="center", fontsize=7, color="0.4")
    if show_ip:
        half_span = np.deg2rad(15.0)
        a0, a1 = ip_phase - half_span, ip_phase + half_span
        ax.annotate("", xy=(R0 * np.cos(a1), R0 * np.sin(a1)),
                     xytext=(R0 * np.cos(a0), R0 * np.sin(a0)),
                     arrowprops=dict(arrowstyle="-|>", color="0.4", lw=1.8))
        # Label stays at a fixed spot near the axis (doesn't chase the
        # animated arrow around -- a moving label would be harder to read,
        # and real machine diagrams label "I_p" once, not per-instant).
        ax.text(R0 * 1.12, 0.0, r"$I_p$", color="0.4", fontsize=9, va="center")

    nb = len(beams)
    for i, beam in enumerate(beams):
        c = colors[i % len(colors)]
        phi = np.deg2rad(38.0 * (i - (nb - 1) / 2.0))
        Rt = min(float(beam.tangent_R_m or R0), R0 + a)
        p = np.array([Rt * np.cos(phi), Rt * np.sin(phi)])
        d = np.array([-np.sin(phi), np.cos(phi)])
        ch = physics.tangential_chord(R0, a, PLASMA.elongation, tangent_R_m=beam.tangent_R_m,
                                       R_centrepost_m=rcp)
        blocked = False
        if ch is not None:
            s, rho, R = ch
            i_tan = int(np.argmin(R))
            blocked = bool(i_tan >= len(s) - 2)
            t_entry, t_end = -float(s[i_tan]), float(s[-1] - s[i_tan])
        else:
            t_entry, t_end = -0.6 * a, 0.6 * a
        if not beam.co_current:
            t_entry, t_end = -t_end, -t_entry
            d = -d
        p1, p2 = p + d * t_entry, p + d * t_end
        ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=c, lw=1.6, alpha=0.9)
        ax.annotate("", xy=(p1 + (p2 - p1) * 0.55), xytext=p1,
                     arrowprops=dict(arrowstyle="-|>", color=c, lw=1.8))
        ax.plot([p[0]], [p[1]], "o", color=c, ms=4.5)
        if blocked:
            ax.plot([p2[0]], [p2[1]], "x", color=c, ms=8, mew=2)
        ax.text(p2[0] * 1.07, p2[1] * 1.07,
                f"NBI-{i + 1} {beam.species} ({'co' if beam.co_current else 'ctr'})"
                + ("  blocked" if blocked else ""),
                color=c, fontsize=8, ha="center", va="center")

    lim = (R0 + a) * 1.32
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_title("DANTE - NBI targeting geometry (top view)", fontsize=10, fontweight="bold")
    ax.set_xlabel("X [m]", fontsize=8)
    ax.set_ylabel("Y [m]", fontsize=8)
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    return fig


def render_poloidal() -> plt.Figure:
    """DANTE poloidal cross-section (Miller D-shape) -- same construction as
    hi_jass_app.py's _render_summary() Geometry panel. Static: depends only
    on PLASMA (this dialog has no shape controls), not the beam widgets."""
    fig = plt.Figure(figsize=(5.2, 3.2), dpi=100)
    ax = fig.add_subplot(111)
    theta = np.linspace(0.0, 2.0 * np.pi, 400)
    delta = np.clip(PLASMA.triangularity, -0.999, 0.999)
    R = R0 + A_MIN * np.cos(theta + np.arcsin(delta) * np.sin(theta))
    Z = PLASMA.elongation * A_MIN * np.sin(theta)
    ax.plot(R, Z, color="tab:blue", lw=1.6)
    ax.plot(R0, 0.0, marker="+", color="tab:red", markersize=10, mew=2)
    ax.set_aspect("equal")
    ax.set_title("DANTE - poloidal cross-section (Miller D-shape)", fontsize=9, fontweight="bold")
    ax.set_xlabel("R [m]", fontsize=8)
    ax.set_ylabel("Z [m]", fontsize=8)
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    return fig


def render_beam_bar() -> plt.Figure:
    """Illustrative NBI power split (DANTE default D/T powers -- this dialog
    has no power sliders of its own, only direction/tangent-radius)."""
    fig = plt.Figure(figsize=(5.2, 2.8), dpi=100)
    ax = fig.add_subplot(111)
    ax.bar(["D beam", "T beam"], [10.0, 0.1], color=["tab:blue", "tab:orange"],
           edgecolor="black", linewidth=0.6, width=0.5)
    ax.set_ylabel("Power [MW]", fontsize=8)
    ax.set_title("NBI power (DANTE default, illustrative)", fontsize=9, fontweight="bold")
    ax.tick_params(labelsize=8)
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    return fig


# ------------------------------------------------------------------ widgets
# Three "3D" raised button skins -- gray (secondary/neutral), turquoise
# (primary/confirm) and violet (accent/selected) -- ported from
# app_dashboard.py's own BUTTON_CSS (same top-lit gradient + solid "lip"
# shadow + blurred drop shadow + press-in :active construction, confirmed
# working there; see its own comment for why !important is load-bearing:
# Bokeh's built-in `button.bk-btn.bk-btn-default` rule out-specifies a
# plain single-class selector). Applied per-widget via `stylesheets=`, which
# Panel injects into that widget's own shadow root -- a global
# pn.extension(raw_css=...) rule can't reach in there (same reasoning as
# MODAL_CSS below).
def _raised_button_css(top: str, mid: str, bottom: str, border: str, lip: str,
                        text_color: str = "black") -> str:
    return f"""
    .bk-btn {{
        background: linear-gradient(180deg, {top} 0%, {mid} 55%, {bottom} 100%) !important;
        border: 1px solid {border} !important;
        color: {text_color} !important;
        font-weight: 600;
        box-shadow: 0 3px 0 {lip}, 0 5px 10px rgba(0, 0, 0, 0.35) !important;
        transition: box-shadow 0.08s, transform 0.08s, filter 0.15s;
    }}
    .bk-btn:hover {{ filter: brightness(1.06); }}
    .bk-btn:active {{
        box-shadow: 0 1px 0 {lip}, 0 2px 4px rgba(0, 0, 0, 0.35) !important;
        transform: translateY(2px);
    }}
    """


TURQUOISE_BUTTON_CSS = _raised_button_css("#8ff5ee", "turquoise", "#24bdb3", "#17a399", "#128f86")
GRAY_BUTTON_CSS = _raised_button_css("#f5f5f5", "#c9c9c9", "#9a9a9a", "#8a8a8a", "#7a7a7a",
                                      text_color="#222")
VIOLET_BUTTON_CSS = _raised_button_css("#c9a8ff", "#8a4fe0", "#5a2ca8", "#4a1f8f", "#3d1a75",
                                        text_color="white")

# RadioButtonGroup finding (confirmed via CDP getComputedStyle, not
# eyeballed): with button_type="primary", the active and inactive options
# render with the IDENTICAL background color (rgb(0,114,181) both) -- the
# `bk-active` class is applied correctly (selection state is right), Bokeh's
# default theme just gives it zero visual contrast against its own
# unselected siblings. RADIO_CSS below forces a real light/flat-vs-raised
# split so the selected option is actually readable at a glance -- the
# active option now reuses the same violet gradient as VIOLET_BUTTON_CSS
# (previously flat blue), so "selected" reads consistently as the one
# accent color across radios and buttons alike.
RADIO_CSS = """
.bk-btn:not(.bk-active) {
    background-color: #e4e7eb !important; color: #333 !important; box-shadow: none !important;
}
.bk-btn.bk-active {
    background: linear-gradient(180deg, #c9a8ff 0%, #8a4fe0 55%, #5a2ca8 100%) !important;
    border: 1px solid #4a1f8f !important;
    color: white !important;
    box-shadow: 0 3px 0 #3d1a75, 0 4px 8px rgba(0, 0, 0, 0.3) !important;
    font-weight: 600;
}
.bk-btn.bk-active:active {
    box-shadow: 0 1px 0 #3d1a75, 0 2px 4px rgba(0, 0, 0, 0.3) !important;
    transform: translateY(2px);
}
"""
species_select = pn.widgets.Select(
    name="Beam 2 species", options=["T", "D"], value="T", width=160)
dir1_radio = pn.widgets.RadioButtonGroup(
    name="Beam 1 (D) direction", options=["co-current", "counter-current"],
    value="co-current", button_type="primary", width=230, stylesheets=[RADIO_CSS])
dir2_radio = pn.widgets.RadioButtonGroup(
    name="Beam 2 direction", options=["co-current", "counter-current"],
    value="counter-current", button_type="primary", width=230, stylesheets=[RADIO_CSS])
rt1_slider = pn.widgets.FloatSlider(
    name="Beam 1 tangent R_t [m]", start=round(R0 - A_MIN, 2), end=round(R0 + A_MIN, 2),
    value=0.5, step=0.01, width=230)
rt2_slider = pn.widgets.FloatSlider(
    name="Beam 2 tangent R_t [m]", start=round(R0 - A_MIN, 2), end=round(R0 + A_MIN, 2),
    value=0.6, step=0.01, width=230)
ip_checkbox = pn.widgets.Checkbox(name="Show plasma-current arrow", value=True)

# ----------------------------------------------------------- validated input
# Point 1 from GUI_design_next_steps.txt: a typed field, not a slider, with
# a real error state -- a FloatSpinner/FloatInput auto-CLAMPS to its
# start/end bounds, which never lets an invalid value exist to show an
# error for (confirmed by reading Panel's own spinner behaviour). A plain
# TextInput does let the user type garbage, so validation has to be done by
# hand here: parse on every keystroke, and if it fails, mark the field AND
# gate the one thing that actually consumes this value (the D:T scan)
# instead of silently clamping.
DENSITY_MIN, DENSITY_MAX = 1.0, 20.0  # [1e19 m^-3], sane bounds for this demo
ERROR_INPUT_CSS = "input { border: 2px solid #c0392b !important; background: #fdecea !important; }"
density_input = pn.widgets.TextInput(name="Central density n_e0 [1e19 m^-3]", value="10.0", width=230)
density_error = pn.pane.Markdown("", styles={"color": "#c0392b", "font-size": "11px", "margin": "2px 0 0 0"})
density_state = {"valid_value": 10.0, "ok": True}


def _validate_density(event=None):
    raw = density_input.value.strip()
    try:
        v = float(raw)
    except ValueError:
        v = None
    if v is None or not (DENSITY_MIN <= v <= DENSITY_MAX):
        density_input.stylesheets = [ERROR_INPUT_CSS]
        density_error.object = f"Enter a number between {DENSITY_MIN:.0f} and {DENSITY_MAX:.0f}."
        density_state["ok"] = False
    else:
        density_input.stylesheets = []
        density_error.object = ""
        density_state["ok"] = True
        density_state["valid_value"] = v


density_input.param.watch(_validate_density, "value")

DEFAULTS = dict(species="T", dir1="co-current", dir2="counter-current", rt1=0.5, rt2=0.6, ip=True,
                density="10.0")

# Mutable, not a plain float: read/written from both the normal callback
# context (_redraw, on any beam-control change) and the periodic-callback
# animation tick started/stopped alongside the D:T scan (see "I_p animation"
# near run_scan_button) -- a dict avoids needing a `global` statement in
# either place.
ip_state = {"angle": 0.4}

geometry_pane = pn.pane.Matplotlib(
    render_geometry(DEFAULTS["species"], True, False, DEFAULTS["rt1"], DEFAULTS["rt2"], DEFAULTS["ip"],
                     ip_state["angle"]),
    dpi=100, tight=True, interactive=False, width=540, height=470, margin=0,
)


def _redraw(event=None):
    geometry_pane.object = render_geometry(
        species_select.value,
        dir1_radio.value == "co-current",
        dir2_radio.value == "co-current",
        rt1_slider.value, rt2_slider.value, ip_checkbox.value,
        ip_state["angle"],
    )


# ------------------------------------------------------------- view switcher
# Tests: (a) swapping the whole centre pane between a single reactive plot,
# a taller-than-the-container stack of plots, and a References-style text
# panel with real clickable links/buttons; (b) a scrollbar actually
# appearing when content overflows content_area's fixed height, and NOT
# appearing when it doesn't (Geometry alone fits; Multi-plot and Text are
# both built deliberately taller than the 480px box).
view_mode = pn.widgets.RadioButtonGroup(
    name="View", options=["Geometry", "Multi-plot", "Text"], value="Geometry",
    button_type="primary", width=280, stylesheets=[RADIO_CSS])

content_area = pn.Column(
    geometry_pane, height=500, width=560, scroll="y-auto", styles=CONTENT_STYLE,
)


def _view_multiplot():
    top = render_geometry(
        species_select.value, dir1_radio.value == "co-current", dir2_radio.value == "co-current",
        rt1_slider.value, rt2_slider.value, ip_checkbox.value, ip_state["angle"],
    )
    return [
        pn.pane.Markdown(
            "**Multi-plot view** -- 3 panels, taller than the box: scroll to see all of it.",
            styles={"color": "#666", "font-size": "11px", "margin": "0 0 4px 0"},
        ),
        pn.pane.Matplotlib(top, dpi=100, tight=True, interactive=False, width=520, height=340, margin=0),
        pn.pane.Matplotlib(render_poloidal(), dpi=100, tight=True, interactive=False, width=520, height=340, margin=0),
        pn.pane.Matplotlib(render_beam_bar(), dpi=100, tight=True, interactive=False, width=520, height=300, margin=0),
    ]


def _view_text():
    lines = ["### References for the active models", ""]
    for label, url in REFERENCE_ENTRIES:
        lines.append(f"- [{label}]({url})" if url else f"- {label}")
    ref_md = pn.pane.Markdown("\n".join(lines), styles={"font-size": "12.5px"})

    github_btn = pn.widgets.Button(name="HI-Jass on GitHub", button_type="primary", width=160,
                                    stylesheets=[TURQUOISE_BUTTON_CSS])
    github_btn.js_on_click(code=f"window.open('{REPO_URL}', '_blank');")
    feedback_btn = pn.widgets.Button(name="Send feedback", width=140, stylesheets=[GRAY_BUTTON_CSS])
    feedback_btn.js_on_click(code=f"window.open('{FEEDBACK_MAILTO}', '_blank');")
    return [ref_md, pn.Row(github_btn, feedback_btn, styles={"margin-top": "10px"})]


def _refresh_view(event=None):
    mode = view_mode.value
    if mode == "Geometry":
        _redraw()
        content_area.objects = [geometry_pane]
    elif mode == "Multi-plot":
        content_area.objects = _view_multiplot()
    else:
        content_area.objects = _view_text()


def _on_beam_control_change(event=None):
    _redraw()
    if view_mode.value == "Multi-plot":
        content_area.objects = _view_multiplot()


for w in (species_select, dir1_radio, dir2_radio, rt1_slider, rt2_slider, ip_checkbox):
    w.param.watch(_on_beam_control_change, "value")
view_mode.param.watch(_refresh_view, "value")

# Lives on the BACKDROP page, not inside the modal: a status line placed
# inside the modal's own footer (the natural first instinct) disappears the
# instant OK/Cancel sets modal.open=False in the same callback -- confirmed
# live via CDP click+screenshot, the confirmation text never became visible
# even for a frame. Putting it on the page behind the dialog means it's
# revealed, not destroyed, once the modal closes.
status = pn.pane.Markdown(
    "_(no changes applied yet)_",
    styles={"font-size": "13px", "color": "#444", "text-align": "center"},
)

# ---------------------------------------------------------------- title bar
# min_button/max_button (point 5, window chrome) and file_menu (point 7) are
# built here so the title bar layout can be assembled now; their actual
# callbacks are wired further down, once modal/body/action_bar exist (see
# "window state" and "file menu" near the bottom of the file) -- Python
# only needs those names to exist by the time a click actually happens, not
# at button-creation time.
#
# BUG, found from a real user report ("only Minimize and Maximize aren't
# working") after this file's own automated CDP tests had all passed --
# worth remembering *why* they still passed: every earlier test clicked
# freshly-computed getBoundingClientRect() coordinates in a brand-new
# session, which happened to land correctly regardless of this bug. Root
# cause, confirmed by elimination, not guessed: these three buttons'
# `name=` was a LONE special-Unicode-glyph string ("–", "□",
# "✕" -- en dash, white square, multiplication x) with no other
# characters. Confirmed real via CDP's own `DOM.getNodeForLocation` (the
# actual hit-testing API, not the JS `elementFromPoint` proxy that gave
# misleading identical answers for both working and broken buttons) --
# it correctly identified a genuine `<button>` element at the click
# coordinates, and even calling `.click()` directly on that exact resolved
# DOM node (bypassing synthetic mouse coordinates entirely) still did
# nothing: no Python callback, no js_on_click, nothing in the server log.
# Renaming the SAME three buttons to plain ASCII ("Min"/"Max"/"X") with no
# other change made every one of them work immediately, confirmed the same
# way. Never fully root-caused beyond that correlation (would need to read
# Bokeh's own button-label rendering/event-binding source to say exactly
# why a lone special character breaks it -- "☰ Menu" on the File
# MenuButton, which pairs a special character WITH other text, worked fine
# throughout, consistent with the bug being specific to a label that is
# ONLY a special character). Lesson for any future icon-only button in a
# dialog like this one: verify a real click on it, in a real browser,
# before trusting it -- don't assume a visually-correct Unicode glyph is a
# functionally-correct button.
close_x = pn.widgets.Button(name="X", width=28, height=24, button_type="danger")
min_button = pn.widgets.Button(name="Min", width=28, height=24)
max_button = pn.widgets.Button(name="Max", width=28, height=24)

# Minimize/maximize bug, confirmed by reproducing it and testing the fix
# directly (not just reasoned about): drag-resizing the dialog first (the
# resize handle MAIN_MODAL_CSS's own rule enables) leaves a REAL inline
# width/height on .dialog-content. That inline size then STAYS in effect
# even after modal.stylesheets is swapped to the maximized/minimized CSS
# WITH !important added -- confirmed by reading getComputedStyle before and
# after clicking Maximize post-resize, byte-identical both times. This is
# a genuine browser quirk, not a specificity bug on our end: the CSS
# `resize` feature's manually-set size apparently isn't just "an inline
# style" for cascade purposes in Chromium, since !important (which beats
# ANY plain inline style by spec) still didn't move it. The only thing
# that actually worked, confirmed the same way: clearing the inline
# style's width/height directly via `element.style.removeProperty(...)`.
# So min_button/max_button fire this AS WELL AS their Python callback
# (js_on_click runs immediately client-side; the Python-driven stylesheet
# swap arrives a moment later over the websocket and then applies cleanly
# with no inline override left to fight). Scoped to the MAIN dialog only
# (checked by its title text, via the same nested-shadow-root text walk
# used elsewhere in this file) so it doesn't also strip sub_modal's or
# error_modal's own intentional fixed-size inline styles if either happens
# to be open at the same time.
CLEAR_RESIZE_JS = """
function* allRoots(root) {
  yield root;
  const walker = document.createTreeWalker(root, NodeFilter.SHOW_ELEMENT);
  let n;
  while (n = walker.nextNode()) { if (n.shadowRoot) { yield* allRoots(n.shadowRoot); } }
}
function subtreeText(el) {
  let text = '';
  for (const r of allRoots(el)) { text += r.textContent || ''; }
  return text;
}
for (const r of allRoots(document)) {
  const els = r.querySelectorAll ? r.querySelectorAll('.dialog-content') : [];
  for (const e of els) {
    if (subtreeText(e).includes('Operating Point')) {
      e.style.removeProperty('width');
      e.style.removeProperty('height');
    }
  }
}
"""
min_button.js_on_click(code=CLEAR_RESIZE_JS)
max_button.js_on_click(code=CLEAR_RESIZE_JS)
MENU_BTN_CSS = ".bk-btn { background: rgba(255,255,255,0.15) !important; color: white !important; border: none !important; }"
file_menu = pn.widgets.MenuButton(
    name="☰ Menu", items=["About", None, "Exit"], width=90, height=24,
    stylesheets=[MENU_BTN_CSS],
)
titlebar = pn.Row(
    file_menu,
    pn.pane.Markdown("DANTE — Operating Point", styles={"color": "white", "margin": "0 0 0 8px"}),
    pn.HSpacer(), min_button, max_button, close_x, styles=TITLEBAR_STYLE,
)

# ------------------------------------------------------------------ buttons
# Exit / window.close() finding (confirmed via two CDP scenarios, not
# assumed): a tab whose navigation history has exactly ONE entry (created
# fresh via CDP's /json/new?url=...) DOES get closed for real by
# `window.close()` -- confirmed by the tab vanishing from /json/list
# afterward. But a tab with real history (navigated more than once, i.e.
# every ordinary desktop-browser tab) has window.close() silently refused by
# Chrome, per spec -- AND, worse, even the refused call left the page in a
# broken state where neither the original modal nor the Python-driven
# fallback message rendered correctly (confirmed: DOM dump after the click
# showed the pre-click state frozen, no "Session closed" text anywhere,
# unlike the reliable OK/Cancel round trip). Conclusion: js_on_click(...
# window.close()) is NOT safe to pair with a Python callback that also needs
# to update the SAME page -- dropped here. The reliable path is the Python
# _on_exit() fallback below alone; that one round-trips exactly like OK/
# Cancel, which were both confirmed working live.
ok_button = pn.widgets.Button(name="OK", button_type="primary", styles=WIN_BTN,
                               stylesheets=[TURQUOISE_BUTTON_CSS])
cancel_button = pn.widgets.Button(name="Cancel", styles=WIN_BTN, stylesheets=[GRAY_BUTTON_CSS])
exit_button = pn.widgets.Button(name="Exit", styles=WIN_BTN, stylesheets=[GRAY_BUTTON_CSS])

# ------------------------------------------------- second (nested) dialog
# Point 8 test: a genuinely separate pn.Modal, opened by a button INSIDE
# the first one. Declared at the PAGE level (see `page = pn.Column(...)`
# near the bottom), not nested inside the parent modal's own object list --
# same reasoning as the Bug-3 finding above (a Modal reserves layout space
# wherever it lives in the tree; nesting it inside the parent's flow-laid-
# out body risked reintroducing that). Both dialogs' `.dialog-content` use
# position:fixed at the same z-index, so paint order is decided by DOM
# order alone: sub_modal must come AFTER modal in `page` to stack on top,
# regardless of which button (inside modal's body) triggers it.
sub_close = pn.widgets.Button(name="Close", button_type="primary", styles=WIN_BTN,
                               stylesheets=[TURQUOISE_BUTTON_CSS])
# sub_content is mutable (not a fixed string) so the File-menu's "About" item
# can reuse this same dialog with different text instead of building a
# third near-identical Modal -- see _open_sub_dialog().
sub_content = pn.pane.Markdown(styles={"padding": "8px 12px", "margin": "0"})
sub_modal = pn.Modal(
    sub_content,
    pn.Row(pn.HSpacer(), sub_close, styles={"padding": "0 12px 10px 12px"}),
    name="sub-dialog", open=False, background_close=False,
    stylesheets=[MODAL_CSS], width=420, height=220, margin=0,
)
open_sub_button = pn.widgets.Button(name="Open sub-dialog...", width=160,
                                     stylesheets=[GRAY_BUTTON_CSS])


def _open_sub_dialog(markdown_text: str):
    sub_content.object = markdown_text
    sub_modal.open = True


open_sub_button.on_click(lambda event: _open_sub_dialog(
    "### Advanced settings\n\nThis is a second, independent `pn.Modal`, "
    "opened by a button inside the first dialog -- testing whether a "
    "dialog can launch another dialog on top of itself."
))

# --------------------------------------------------------------- error dialog
# Point 4 (heavyweight half): a modal specifically for validation failures --
# same pn.Modal machinery as sub_modal, but a red title bar instead of blue,
# a single OK, and its content set fresh each time _show_error() is called
# rather than being static. Triggered for real by the density field being
# invalid when "Run D:T scan..." is clicked (see _on_run_scan) -- not a
# demo-only button, an actual consequence of the validation above.
ERROR_TITLEBAR_STYLE = {
    "background": "linear-gradient(180deg, #e05252 0%, #b83232 100%)",
    "color": "white", "padding": "6px 6px 6px 12px",
    "font-family": "'Segoe UI', Tahoma, Arial, sans-serif",
    "font-size": "13px", "font-weight": "600", "align-items": "center",
}
error_message = pn.pane.Markdown("", styles={"padding": "10px 14px", "margin": "0"})
error_ok = pn.widgets.Button(name="Dismiss", button_type="primary", styles=WIN_BTN,
                              stylesheets=[TURQUOISE_BUTTON_CSS])
error_modal = pn.Modal(
    pn.Row(pn.pane.Markdown("⚠ Error", styles={"color": "white", "margin": "0", "font-weight": "700"}),
           styles=ERROR_TITLEBAR_STYLE),
    error_message,
    pn.Row(pn.HSpacer(), error_ok, styles={"padding": "0 14px 12px 14px"}),
    name="error-dialog", open=False, background_close=False,
    stylesheets=[MODAL_CSS], width=380, height=210, margin=0,
)
error_ok.on_click(lambda event: setattr(error_modal, "open", False))


def _show_error(message: str):
    error_message.object = message
    error_modal.open = True


sub_close.on_click(lambda event: setattr(sub_modal, "open", False))

# --------------------------------------------------------- assumptions dialog
# Point 21 test: a THIRD independent pn.Modal -- a scrollable text/LaTeX
# document (real HI-Jass physics assumptions, condensed from User_Manual.md,
# not fabricated) with SAVE (to PDF) / Close actions. Two things this proves
# beyond sub_modal/error_modal:
#   - LaTeX math rendering in a Panel Markdown pane: pn.extension("mathjax")
#     (added at the top of this file) is the whole mechanism -- once loaded,
#     $...$/$$...$$ inside any pn.pane.Markdown/HTML is typeset by MathJax
#     client-side, no extra widget needed.
#   - A real PDF export triggered from a button inside an open Modal, same
#     FileDownload(callback=...) pattern already proven for Save settings
#     (point 6/17) -- just returning a matplotlib-rendered PDF instead of a
#     JSON blob. ASSUMPTIONS_BLOCKS is the SINGLE source of content for both
#     the on-screen Markdown and the PDF, restricted to the LaTeX subset both
#     MathJax and matplotlib's own mathtext understand (\frac, \int, \sum,
#     \sin/\cos/\arcsin/\exp as upright operators, \left(...\right)/
#     \left[...\right] for auto-sized brackets, Greek letters, \mathrm{},
#     \times, \leq, \quad) -- deliberately NOT amsmath extras like \Big or \!,
#     which mathtext doesn't support, so the two renderers never diverge.
ASSUMPTIONS_BLOCKS = [
    ("h", "HI-Jass -- Key Physics Assumptions"),
    ("p", "A condensed excerpt of the model's core assumptions and governing "
          "equations, for reference alongside a run -- see User_Manual.md for "
          "the full derivations, limitations and literature references."),
    ("h2", "Plasma shape (Miller D-shape)"),
    ("p", "The poloidal cross-section used throughout (geometry panels, chord "
          "integrals) is the single-triangularity Miller D-shape:"),
    ("eq", r"R(\theta) = R_0 + a\cos\left(\theta+\arcsin(\delta)\sin\theta\right),"
           r"\quad Z(\theta)=\kappa a\sin\theta"),
    ("h2", "Density profile and the Greenwald limit"),
    ("p", "Electron density follows an analytic peaking profile, compared "
          "against the empirical Greenwald density limit:"),
    ("eq", r"n_e(\rho) = n_{e0}(1-\rho^2)^{2p_n}, \quad 0 \leq \rho \leq 1"),
    ("eq", r"n_{GW} = \frac{I_p[\mathrm{MA}]}{\pi a^2}\times10^{20}\ \mathrm{m^{-3}}"),
    ("h2", "Energy confinement: IPB98(y,2) ELMy H-mode"),
    ("p", "The default confinement scaling (ITER Physics Basis, Nucl. Fusion "
          "39 (1999) 2175), fit from conventional-aspect-ratio devices and "
          "flagged as an extrapolation below A = R0/a < 2:"),
    ("eq", r"\tau_E = 0.0562\, I_p^{0.93} B_t^{0.15} n_{19}^{0.41} P_{loss}^{-0.69}"
           r" R_0^{1.97} \kappa^{0.78} \varepsilon^{0.58} M_{eff}^{0.19}"),
    ("h2", "Neutral-beam shine-through"),
    ("p", "The captured/shine-through power split comes from the optical "
          "depth along each beam's tangential chord through the shaped "
          "plasma, not a fixed efficiency:"),
    ("eq", r"\tau_b=\sigma_{stop}(E_b/A_b)\int_{chord} n_e(\rho(s))\,ds,"
           r"\quad f_{shine,b}=e^{-\tau_b}"),
    ("h2", "Charge-exchange loss (survival integral)"),
    ("p", "In the physics-based n0/ne mode, the fast-ion power-loss fraction "
          "integrates the CX rate against the same slowing-down kernel used "
          "for thermalization time:"),
    ("eq", r"f_{cx,P}=\int_0^{E_b}\frac{E}{E_b}\,\frac{\nu_{cx}(E)}{|dE/dt|}\,S(E)\,dE,"
           r"\quad S(E)=\exp\left[-\int_E^{E_b}\frac{\nu_{cx}(E')}{|dE'/dt|}\,dE'\right]"),
    ("h2", "Fusion power (thermal + beam-target)"),
    ("p", "Thermal D-T fusion uses the Bosch-Hale reactivity at T_i; each "
          "beam's beam-target term integrates its slowing-down distribution "
          "against the stationary target-species cross-section:"),
    ("eq", r"P_{f,thermal}=n_{D0}\,n_{T0}\,\langle\sigma v\rangle_{DT}(T_i)\,V\,E_f"),
    ("eq", r"P_{f,beam}=\sum_j V E_f\int_0^{E_{b,j}} n_{target,j}\,f_j(E)\,[\sigma v]_j(E)\,dE"),
]


def _assumptions_markdown() -> str:
    parts = []
    for kind, text in ASSUMPTIONS_BLOCKS:
        if kind == "h":
            parts.append(f"# {text}")
        elif kind == "h2":
            parts.append(f"### {text}")
        elif kind == "eq":
            parts.append(f"$$\n{text}\n$$")
        else:
            parts.append(text)
    return "\n\n".join(parts)


# A4 portrait, matplotlib's own OO Figure/PdfPages interface (not pyplot's
# stateful plt.figure()/plt.close(), matching how every other figure in this
# file is built) -- paginates automatically once a block would run past the
# bottom margin, so longer future revisions of ASSUMPTIONS_BLOCKS just grow
# to more pages instead of overflowing one.
_PDF_PAGE_W_IN, _PDF_PAGE_H_IN = 8.27, 11.69
_PDF_TOP, _PDF_BOTTOM, _PDF_LEFT = 0.94, 0.06, 0.09
_PDF_WRAP_CHARS = 92


def _render_assumptions_pdf() -> io.BytesIO:
    buf = io.BytesIO()
    with PdfPages(buf) as pdf:
        fig = plt.Figure(figsize=(_PDF_PAGE_W_IN, _PDF_PAGE_H_IN))
        y = _PDF_TOP
        for kind, text in ASSUMPTIONS_BLOCKS:
            if kind == "h":
                lines, size, weight, ha, gap = [text], 17, "bold", "left", 0.05
            elif kind == "h2":
                lines, size, weight, ha, gap = [text], 13, "bold", "left", 0.035
            elif kind == "eq":
                lines, size, weight, ha, gap = [f"${text}$"], 13, "normal", "center", 0.045
            else:
                lines = textwrap.wrap(text, _PDF_WRAP_CHARS) or [""]
                size, weight, ha, gap = 10, "normal", "left", 0.026
            need = gap * len(lines)
            if y - need < _PDF_BOTTOM:
                pdf.savefig(fig)
                fig = plt.Figure(figsize=(_PDF_PAGE_W_IN, _PDF_PAGE_H_IN))
                y = _PDF_TOP
            x = 0.5 if ha == "center" else _PDF_LEFT
            for line in lines:
                fig.text(x, y, line, fontsize=size, fontweight=weight, ha=ha, va="top")
                y -= gap
            y -= 0.012
        pdf.savefig(fig)
    buf.seek(0)
    return buf


assumptions_pane = pn.pane.Markdown(_assumptions_markdown(), styles={"font-size": "13px"})
assumptions_scroll = pn.Column(
    assumptions_pane, height=500, scroll="y-auto", styles=CONTENT_STYLE,
    margin=(10, 14, 0, 14),
)
assumptions_save = pn.widgets.FileDownload(
    callback=_render_assumptions_pdf, filename="hi_jass_assumptions.pdf",
    label="Save (PDF)", width=130, stylesheets=[TURQUOISE_BUTTON_CSS],
)
assumptions_close = pn.widgets.Button(name="Close", width=90, stylesheets=[GRAY_BUTTON_CSS])
assumptions_modal = pn.Modal(
    assumptions_scroll,
    pn.Row(pn.HSpacer(), assumptions_save, assumptions_close,
           styles={"padding": "10px 14px 14px 14px", "gap": "8px"}),
    name="assumptions-dialog", open=False, background_close=False,
    stylesheets=[MODAL_CSS], width=720, height=600, margin=0,
)
assumptions_close.on_click(lambda event: setattr(assumptions_modal, "open", False))
open_assumptions_button = pn.widgets.Button(name="Assumptions...", width=140,
                                             stylesheets=[GRAY_BUTTON_CSS])
open_assumptions_button.on_click(lambda event: setattr(assumptions_modal, "open", True))

# ---------------------------------------------------- save / load settings
# Point 6 (Save/Load config triggered from INSIDE an open modal): a plain
# FileDownload (ordinary browser download, universally supported) for save,
# and a FileInput (opens the browser's native file-picker) for load -- the
# thing actually worth checking here is whether that native OS file picker
# behaves normally while a pn.Modal's dark overlay is on screen, not the
# File System Access API folder-picker flow (already confirmed working, at
# the page level, in app_dashboard.py).
def _settings_to_dict() -> dict:
    return {
        "species": species_select.value, "dir1": dir1_radio.value, "dir2": dir2_radio.value,
        "rt1": rt1_slider.value, "rt2": rt2_slider.value, "ip": ip_checkbox.value,
        "density": density_input.value,
    }


def _save_callback():
    return io.BytesIO(json.dumps(_settings_to_dict(), indent=2).encode("utf-8"))


save_settings_button = pn.widgets.FileDownload(
    callback=_save_callback, filename="dante_settings.json",
    label="Save settings", width=160, stylesheets=[GRAY_BUTTON_CSS],
)
load_settings_input = pn.widgets.FileInput(accept=".json", width=160)


def _on_load_settings(event):
    if not load_settings_input.value:
        return
    try:
        data = json.loads(load_settings_input.value.decode("utf-8"))
    except (ValueError, UnicodeDecodeError):
        _show_error("Could not read that file -- is it valid JSON from **Save settings**?")
        return
    species_select.value = data.get("species", DEFAULTS["species"])
    dir1_radio.value = data.get("dir1", DEFAULTS["dir1"])
    dir2_radio.value = data.get("dir2", DEFAULTS["dir2"])
    rt1_slider.value = data.get("rt1", DEFAULTS["rt1"])
    rt2_slider.value = data.get("rt2", DEFAULTS["rt2"])
    ip_checkbox.value = data.get("ip", DEFAULTS["ip"])
    density_input.value = data.get("density", DEFAULTS["density"])
    pn.state.notifications.success("Settings loaded.", duration=3000)


load_settings_input.param.watch(_on_load_settings, "value")

# --------------------------------------------------- non-modal floating panel
# Point 9 test: pn.layout.FloatPanel -- a real jsPanel-backed floating,
# draggable window with NO dimmed backdrop, that does not block interaction
# with the dialog behind it (unlike pn.Modal, which always adds a
# full-viewport `.dialog-overlay`). Toggled by ADDING/REMOVING it from an
# empty placeholder Column's `.objects`, rather than via FloatPanel's own
# `status="closed"` -- its `_scripts` (panel/layout/float.py) show that once
# `status` is set to "closed" once, later setting any other status just
# re-closes it (`state.closed` latches true and short-circuits reopening);
# only a fresh mount (a new object added to a container) reliably reopens
# it. The placeholder itself lives at the PAGE level, not inside the modal,
# so it isn't clipped by the modal's own shadow-root boundary.
live_notes_holder = pn.Column(height=0, margin=0)
show_notes_button = pn.widgets.Button(name="Show live notes", width=160,
                                       stylesheets=[GRAY_BUTTON_CSS])


def _toggle_notes(event):
    if live_notes_holder.objects:
        live_notes_holder.objects = []
        return
    notes = pn.layout.FloatPanel(
        pn.pane.Markdown(
            "Drag me by my title bar. I don't dim or block the dialog "
            "behind me -- try clicking a radio button while I'm open."
        ),
        name="Live notes (non-modal)", contained=False, position="right-top",
        width=260, height=160, margin=20,
        # NOT config={"zIndex": ...} -- confirmed silently ignored by
        # jsPanel (see the pn.extension(raw_css=...) comment near the top
        # of this file for the fix that actually works and why).
    )
    live_notes_holder.objects = [notes]


show_notes_button.on_click(_toggle_notes)

# A SECOND, independent FloatPanel -- point 5 (multiple simultaneous
# floating windows + bring-to-front). Different position ("left-top") so
# it doesn't just stack on the same spot as live_notes. jsPanel's own
# z-index auto-increments per panel (jsPanel.ziBase, see the raw_css
# comment above) -- confirmed that alone is enough for whichever panel was
# created/clicked-into most recently to end up on top of the other, with no
# extra code needed here beyond the same z-index-over-Modal fix already
# applied globally to the .jsPanel class.
help_notes_holder = pn.Column(height=0, margin=0)
help_notes_button = pn.widgets.Button(name="Show help", width=160,
                                       stylesheets=[GRAY_BUTTON_CSS])


def _toggle_help(event):
    if help_notes_holder.objects:
        help_notes_holder.objects = []
        return
    panel = pn.layout.FloatPanel(
        pn.pane.Markdown(
            "This is a SECOND FloatPanel, independent of \"Live notes\". "
            "Open both at once and click one to bring it in front of the "
            "other."
        ),
        name="Help (non-modal)", contained=False, position="left-top",
        width=260, height=160, margin=20,
    )
    help_notes_holder.objects = [panel]


help_notes_button.on_click(_toggle_help)

# ------------------------------------------------ progress bar / busy spinner
# Point 10 test: a REAL background calculation (not a fake timer) --
# HotJassModel.operating_point() over the same 11-point D:T scan as
# docs/dante_dt_split_neutron_yield.py -- run on a threading.Thread so the
# Bokeh server's own event loop stays responsive, with pn.state.execute()
# used for every widget update from that thread (the documented way to
# touch Bokeh models safely from outside the event-loop thread; a direct
# `.value = ...` from the worker thread is a race condition). A 0.25s sleep
# per step is a SYNTHETIC delay so the progress bar's animation is actually
# observable in a screenshot sequence -- the real solve itself is too fast
# (<10ms/point) to demonstrate anything -- documented here so it's never
# mistaken for a real solve-time measurement.
SCAN_STEPS = 11
scan_progress = pn.indicators.Progress(value=0, max=SCAN_STEPS, width=300, bar_color="info")
scan_spinner = pn.indicators.LoadingSpinner(value=False, size=24, width=24, height=24)
scan_status = pn.pane.Markdown("_Idle._", styles={"font-size": "12px", "color": "#444", "margin": "4px 0 0 0"})
run_scan_button = pn.widgets.Button(name="Run D:T scan...", width=160,
                                     stylesheets=[TURQUOISE_BUTTON_CSS])
# Point 6 (cancel): a plain threading.Event the worker checks once per
# step -- Python threads can't be forcibly killed, so cooperative
# cancellation (the worker noticing and stopping itself) is the only
# correct way to do this. stop_scan_button starts disabled -- there's
# nothing to cancel until a scan is actually running.
_scan_cancel = threading.Event()
stop_scan_button = pn.widgets.Button(name="Cancel scan", styles=WIN_BTN, disabled=True,
                                      stylesheets=[GRAY_BUTTON_CSS])


def _run_scan_worker():
    results = []
    n_e0 = density_state["valid_value"] * 1.0e19
    cancelled_at = None
    for i in range(SCAN_STEPS):
        if _scan_cancel.is_set():
            cancelled_at = i
            break
        p_d = 10.0 * i / (SCAN_STEPS - 1)
        p_t = 10.0 - p_d
        m = HotJassModel()
        m.plasma.central_density = n_e0
        m.beams[0].power_MW, m.beams[1].power_MW = p_d, p_t
        op = m.operating_point()
        results.append(op.neutron_rate_s)
        time.sleep(0.25)  # synthetic -- see comment above

        step, pd_, pt_ = i + 1, p_d, p_t

        def _update(step=step, pd_=pd_, pt_=pt_):
            scan_progress.value = step
            scan_status.object = f"Step {step}/{SCAN_STEPS}: D={pd_:.1f} MW, T={pt_:.1f} MW"

        pn.state.execute(_update)

    def _done():
        _stop_ip_animation()
        scan_spinner.value = False
        run_scan_button.disabled = False
        stop_scan_button.disabled = True
        if cancelled_at is not None:
            scan_status.object = f"_Cancelled at step {cancelled_at}/{SCAN_STEPS}._"
        else:
            ymin, ymax = min(results), max(results)
            scan_status.object = (
                f"**Done** -- {SCAN_STEPS}/{SCAN_STEPS} points solved. "
                f"Neutron yield range: {ymin:.2e} to {ymax:.2e} n/s."
            )

    pn.state.execute(_done)


def _on_run_scan(event):
    if not density_state["ok"]:
        _show_error(
            f"Central density is invalid: **{density_input.value}**.\n\n"
            f"Enter a number between {DENSITY_MIN:.0f} and {DENSITY_MAX:.0f} "
            "(x10¹⁹ m⁻³) before running the scan."
        )
        return
    _scan_cancel.clear()
    run_scan_button.disabled = True
    stop_scan_button.disabled = False
    scan_progress.value = 0
    scan_spinner.value = True
    scan_status.object = "_Starting scan..._"
    _start_ip_animation()
    threading.Thread(target=_run_scan_worker, daemon=True).start()


def _on_stop_scan(event):
    _scan_cancel.set()
    stop_scan_button.disabled = True


stop_scan_button.on_click(_on_stop_scan)

# ---------------------------------------------- I_p animation while scanning
# Direct user request, after the arrow was moved onto the magnetic axis
# above: make it actually move around that axis while a calculation is
# running, like a real current flowing around the torus -- not just a
# static direction indicator. A dedicated periodic callback, not just
# piggybacking on the scan's own 11 per-step updates -- 11 discrete jumps
# every 0.25s would look like a slow strobe, not a flowing current. Ticks
# independently of scan_progress/scan_status, redrawing geometry_pane (and
# content_area too, if Multi-plot happens to be the active view). Started
# in _on_run_scan, stopped in _done() -- _done() runs for BOTH a normal
# finish and a cancellation (see _run_scan_worker), so one stop call
# covers both without duplicating it in _on_stop_scan too.
IP_ANIMATION_PERIOD_MS = 120
IP_ANIMATION_STEP_RAD = 0.35
_ip_animation = {"callback": None}


def _tick_ip_animation():
    ip_state["angle"] = (ip_state["angle"] + IP_ANIMATION_STEP_RAD) % (2.0 * np.pi)
    _redraw()
    if view_mode.value == "Multi-plot":
        content_area.objects = _view_multiplot()


def _start_ip_animation():
    if _ip_animation["callback"] is None:
        _ip_animation["callback"] = pn.state.add_periodic_callback(
            _tick_ip_animation, period=IP_ANIMATION_PERIOD_MS)


def _stop_ip_animation():
    cb = _ip_animation["callback"]
    if cb is not None:
        cb.stop()
        _ip_animation["callback"] = None
    ip_state["angle"] = 0.4  # same resting position render_geometry defaults to
    _redraw()
    if view_mode.value == "Multi-plot":
        content_area.objects = _view_multiplot()


run_scan_button.on_click(_on_run_scan)

# Point 3: an Accordion instead of one flat Card -- tests whether the real
# app's "several collapsible sections" pattern (hi_jass_app.py's
# CollapsibleSection) survives being put inside a resizable pn.Modal body.
# Grouped by what each section is FOR, not by widget type: direction is a
# beam-targeting decision, tangent radius+species is geometry, and the
# density input + display toggle are "everything else". Only the first
# section starts expanded (active=[0]) -- with 3 sections a flat list would
# be the taller, harder-to-scan default; this is the actual point of an
# accordion once there are more than a handful of controls.
# Second box-sizing fix, needed after a follow-up screenshot showed the
# overlap still there even with CARD_STYLE's border-box fix in place.
# Reason: `styles=CARD_STYLE` on the Accordion only fixes its OWN outer
# wrapper -- pn.Accordion separately auto-wraps EACH (title, content) tuple
# in its own internal Card (class "accordion"), which gets its own
# default padding/border on top of a width matching the Accordion's own
# width=260, in the exact same content-box-adds-on-top-of-width pattern as
# the first bug. Confirmed via the same nested-shadow walk used elsewhere
# in this file: the outer wrapper (already fixed) measured exactly
# 260px/right edge at x=345, but the INNER per-section Card measured right
# edge at x=357 -- 12px further right, landing exactly on top of where
# "View:" starts, matching the screenshot pixel-for-pixel. There's no
# Python-level handle to style that auto-generated inner Card directly (it
# isn't one of the tuples passed in below), so it's fixed via the
# Accordion's own `stylesheets=` instead -- confirmed the header buttons
# and inner per-section cards share the same shadow root (no additional
# boundary crossed getting from one to the other), so a rule injected here
# reaches both.
ACCORDION_CSS = (
    ".accordion { box-sizing: border-box !important; width: 100% !important; "
    "min-width: 0 !important; }"
)
controls = pn.Accordion(
    ("Beam direction", pn.Column(dir1_radio, dir2_radio)),
    ("Beam geometry", pn.Column(species_select, rt1_slider, rt2_slider)),
    ("Plasma & display", pn.Column(density_input, density_error, ip_checkbox)),
    active=[0], width=260, styles=CARD_STYLE, stylesheets=[ACCORDION_CSS],
)

view_toolbar = pn.Row(
    pn.pane.Markdown("**View:**", styles={"margin": "0 8px 0 0"}), view_mode,
    styles={"align-items": "center", "margin-bottom": "6px"},
)
right_col = pn.Column(view_toolbar, content_area)
body = pn.Row(controls, pn.Spacer(width=12), right_col, styles=BODY_STYLE)

main_actions_row = pn.Row(pn.HSpacer(), ok_button, cancel_button, exit_button)
dialog_tools_row = pn.Row(
    open_sub_button, show_notes_button, help_notes_button, open_assumptions_button,
    save_settings_button, load_settings_input,
    styles={"margin-top": "8px", "gap": "8px", "align-items": "center"},
)
progress_row = pn.Row(
    run_scan_button, stop_scan_button, scan_spinner, scan_progress,
    styles={"margin-top": "8px", "align-items": "center", "gap": "10px"},
)
action_bar = pn.Column(
    main_actions_row,
    pn.layout.Divider(margin=(8, 0)),
    dialog_tools_row, progress_row, scan_status,
    styles=ACTION_BAR_STYLE,
)

modal = pn.Modal(
    titlebar, action_bar, body,
    name="dante-dialog", open=True,
    show_close_button=False, background_close=False,
    stylesheets=[MAIN_MODAL_CSS], sizing_mode="stretch_both", margin=0,
)

# ------------------------------------------------------------- backdrop page
backdrop = pn.Column(
    pn.pane.Markdown(
        "### HI-Jass → Panel prototype #4 — dialog test\n\n"
        "_(the dialog above should block interaction with this page until "
        "OK / Cancel / Exit is pressed)_",
        styles={"color": "#8a8f98", "text-align": "center"},
    ),
    status,
    styles={"margin-top": "80px", "width": "100%"},
)
exit_overlay = pn.Column(
    pn.pane.Markdown(
        "## Session closed\n\nYou may now close this browser tab.",
        styles={"text-align": "center", "margin-top": "160px", "color": "#333"},
    ),
    visible=False,
)


def _apply_status(prefix: str):
    status.object = (
        f"**{prefix}** — beam2={species_select.value}, "
        f"dir1={dir1_radio.value}, dir2={dir2_radio.value}, "
        f"R_t1={rt1_slider.value:.2f} m, R_t2={rt2_slider.value:.2f} m, "
        f"n_e0={density_input.value}e19 m^-3, I_p arrow={'on' if ip_checkbox.value else 'off'}"
    )


def _on_ok(event):
    _apply_status("Applied")
    # Point 4 (lightweight half): a toast IN ADDITION TO the backdrop status
    # line -- unlike that line, a notification renders in its own overlay
    # layer that isn't hidden by modal.open=False in the same callback, so
    # it's the one actually visible for its full duration even though the
    # modal closes immediately under it.
    pn.state.notifications.success("Applied.", duration=3000)
    modal.open = False


def _on_cancel(event):
    species_select.value = DEFAULTS["species"]
    dir1_radio.value = DEFAULTS["dir1"]
    dir2_radio.value = DEFAULTS["dir2"]
    rt1_slider.value = DEFAULTS["rt1"]
    rt2_slider.value = DEFAULTS["rt2"]
    ip_checkbox.value = DEFAULTS["ip"]
    density_input.value = DEFAULTS["density"]
    _validate_density()
    status.object = "_Cancelled — reverted to defaults._"
    pn.state.notifications.info("Cancelled.", duration=3000)
    modal.open = False


def _on_exit(event):
    modal.open = False
    body.visible = False
    action_bar.visible = False
    exit_overlay.visible = True


ok_button.on_click(_on_ok)
cancel_button.on_click(_on_cancel)
exit_button.on_click(_on_exit)
close_x.on_click(_on_exit)

# ------------------------------------------------------------ window state
# Point 5 (minimize/maximize): three CSS variants of the SAME approach
# MAIN_MODAL_CSS already uses (sizing_mode="stretch_both" so Bokeh doesn't
# emit a competing inline width/height, then a plain -- not !important --
# rule sets the actual size), swapped by reassigning modal.stylesheets.
# Maximized disables the resize handle (resize:none) to match real OS
# window behaviour -- you don't drag-resize a maximized window either.
# Minimized shrinks to a title-bar-only strip; body/action_bar are also
# hidden with .visible=False so there's nothing to scroll to underneath.
# Width tuned to 460px after actually minimizing and finding the first
# guess (320px) squeezed the maximize/close buttons off the visible strip
# (Menu + title + 3 icon buttons need more room than a plain "just the
# title bar" guess suggests) -- confirmed by screenshot, not assumed.
#
# BUG, confirmed by reproducing it, then fixed -- and the first fix
# attempted here (this !important) turned out NOT to be enough, also
# confirmed rather than assumed: dragging the resize handle first
# (MAIN_MODAL_CSS's own plain, non-!important rule) leaves a REAL inline
# width/height on .dialog-content, written by the browser on every drag
# step. After that, clicking Maximize/Minimize appeared to do nothing --
# reproduced it, then tried marking these two variants' width/height
# !important (reasoning: !important beats any plain inline style by spec).
# That did NOT fix it -- read getComputedStyle before and after clicking
# Maximize post-resize with the !important rule in place, and it was still
# byte-identical to the dragged size, not 100vw/100vh. So this browser's
# CSS-`resize`-driven inline size isn't just an ordinary inline style for
# cascade purposes; something about how Chromium applies a manual resize
# override isn't beaten by !important the way the spec's normal cascade
# says a plain inline style should be. The !important here is kept anyway
# (harmless, and correct in the fresh-load case with no prior resize) but
# the REAL fix is JS clearing the inline style directly, wired onto
# min_button/max_button below (see CLEAR_RESIZE_JS) -- confirmed THAT
# actually works by clearing it manually over CDP and watching the size
# snap back to the CSS-driven value.
MAXIMIZED_MODAL_CSS = MODAL_CSS + """
.dialog-content {
    width: 100vw !important;
    height: 100vh !important;
    resize: none;
    overflow: auto;
    border-radius: 0;
}
"""
MINIMIZED_MODAL_CSS = MODAL_CSS + """
.dialog-content {
    width: 460px !important;
    height: auto !important;
    resize: none;
    overflow: hidden;
    min-height: 0;
}
"""
window_state = {"mode": "normal"}  # "normal" | "maximized" | "minimized"


def _apply_window_state():
    mode = window_state["mode"]
    if mode == "minimized":
        modal.stylesheets = [MINIMIZED_MODAL_CSS]
        body.visible = False
        action_bar.visible = False
    elif mode == "maximized":
        modal.stylesheets = [MAXIMIZED_MODAL_CSS]
        body.visible = True
        action_bar.visible = True
    else:
        modal.stylesheets = [MAIN_MODAL_CSS]
        body.visible = True
        action_bar.visible = True


def _on_minimize(event):
    window_state["mode"] = "normal" if window_state["mode"] == "minimized" else "minimized"
    _apply_window_state()


def _on_maximize(event):
    window_state["mode"] = "normal" if window_state["mode"] == "maximized" else "maximized"
    _apply_window_state()


min_button.on_click(_on_minimize)
max_button.on_click(_on_maximize)

# ------------------------------------------------------------------ file menu
# Point 7: deliberately minimal -- GUI_design_next_steps.txt flagged a full
# menu bar as an open question, not obviously needed. This demonstrates the
# pattern (MenuButton, watch its `clicked` param) and wires it to two real
# actions that already exist rather than inventing menu-only behaviour.
# Save/Load settings stay as their own visible buttons in dialog_tools_row,
# not menu items -- a MenuButton item can't trigger a browser file dialog
# the way a real <button>/<input type=file> click can (no user-gesture
# click event to hang the download/picker off of), so routing them through
# the menu would either silently fail or need a workaround not worth it
# for what this is testing.
def _on_file_menu(event):
    choice = event.new
    if choice == "About":
        _open_sub_dialog(
            "### About\n\nHI-Jass -> Panel dialog prototype #4.\n\n"
            "This About panel and \"Advanced settings\" are the SAME "
            "`pn.Modal`, just with different content swapped in -- see "
            "`_open_sub_dialog()`."
        )
    elif choice == "Exit":
        _on_exit(event)


file_menu.param.watch(_on_file_menu, "clicked")

# --------------------------------------------------------------- keyboard
# Point 2: Enter -> the topmost dialog's default action, Escape -> the
# topmost dialog's dismiss action. "Topmost" is decided by checking each
# .dialog-container's OWN computed `display` (confirmed via CDP: an open
# Modal's container computes to "flex", a closed one to "none" -- Modal
# hides by CSS class, it never removes the DOM, so existence alone can't
# tell open from closed, per the FloatPanel status finding earlier in this
# file). Keyboard events are "composed" (they cross shadow-DOM boundaries
# by spec), so one document-level listener sees keys pressed anywhere,
# including inside a widget's own shadow root -- confirmed live, not just
# assumed from spec, by dispatching a real Enter/Escape via CDP and
# watching the corresponding button's Python on_click callback fire.
KEYBOARD_JS = """
<script>
document.addEventListener('keydown', function(ev) {
  if (ev.key !== 'Enter' && ev.key !== 'Escape') return;
  function* allRoots(root) {
    yield root;
    const walker = document.createTreeWalker(root, NodeFilter.SHOW_ELEMENT);
    let n;
    while (n = walker.nextNode()) { if (n.shadowRoot) { yield* allRoots(n.shadowRoot); } }
  }
  function findVisibleButton(text) {
    for (const r of allRoots(document)) {
      const containers = r.querySelectorAll ? r.querySelectorAll('.dialog-container') : [];
      for (const c of containers) {
        if (getComputedStyle(c).display === 'none') continue;
        // c.querySelectorAll('button') is NOT enough here: each Button
        // widget inside the dialog is its own custom element with its OWN
        // shadow root, and plain querySelectorAll never crosses a shadow
        // boundary. Confirmed the hard way -- this originally returned no
        // matches at all (verified via a manual container/button-count
        // dump over CDP) until the search was made to walk EVERY nested
        // shadow root inside the container too, not just its light DOM.
        for (const r2 of allRoots(c)) {
          const btns = r2.querySelectorAll ? r2.querySelectorAll('button') : [];
          for (const b of btns) {
            if (b.textContent.trim() === text) return b;
          }
        }
      }
    }
    return null;
  }
  // Priority order for whichever dialog is topmost: sub-dialog ("Close")
  // beats the error dialog ("Dismiss") beats the main dialog (OK/Cancel) --
  // matches z-index/DOM-order stacking (sub_modal and error_modal are both
  // declared after modal in `page`, see the comment above `page = pn.Column`).
  const topmostDismiss = findVisibleButton('Close') || findVisibleButton('Dismiss');
  if (ev.key === 'Enter') {
    const target = topmostDismiss || findVisibleButton('OK');
    if (target) { target.click(); ev.preventDefault(); }
  } else if (ev.key === 'Escape') {
    const target = topmostDismiss || findVisibleButton('Cancel');
    if (target) { target.click(); ev.preventDefault(); }
  }
});
</script>
"""
keyboard_shortcuts = pn.pane.HTML(KEYBOARD_JS, width=0, height=0, margin=0, sizing_mode="fixed")

# Modal LAST in the Column, not between backdrop and exit_overlay: finding,
# confirmed by walking computed styles up from the exit_overlay text node
# after a real Exit click -- modal.open=False hides the dialog visually but
# does NOT collapse the 880x680 box Panel reserves for it in the page's
# normal flow, so anything placed AFTER it in DOM order gets pushed below
# the fold (our first attempt had exit_overlay invisible off-screen for
# exactly this reason, confirmed via getComputedStyle showing it WAS
# display:visible, just scrolled out of the viewport). The Modal's own
# dialog-content/overlay use position:fixed with a very high z-index, so
# moving it later in DOM order doesn't change stacking when it IS open.
# sub_modal comes AFTER modal for the same reason (paint order on ties),
# so it stacks visually on top when opened from the button inside modal.
page = pn.Column(
    keyboard_shortcuts,
    backdrop, exit_overlay, live_notes_holder, help_notes_holder, modal, sub_modal, error_modal,
    assumptions_modal,
    styles={"background": "#dfe3e8", "min-height": "100vh", "width": "100%"},
    sizing_mode="stretch_width",
)
page.servable(title="HI-Jass dialog prototype")
