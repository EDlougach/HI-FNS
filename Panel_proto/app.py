"""Panel prototype: click-to-enlarge matplotlib panels + real data-zoom.

Standalone spike, NOT wired into hi_jass_app.py or any production path.
Purpose: validate, before committing to a Panel-based HOT-Jass web port,
that the "Summary tab is unreadable as tiny multi-panel plots" problem has
a real fix in Panel:

  1. Data-zoom (drag a rectangle to zoom into one panel's data) -- via
     `pn.pane.Matplotlib(..., interactive=True)`, which swaps in the ipympl
     backend: a genuine live matplotlib canvas with the normal navigation
     toolbar, per panel.
  2. Click-to-enlarge (a tiny panel is hard to read/interact with at all,
     so let the user pop it up bigger first) -- via `pn.Modal`, a real
     dialog-window component with a boolean `.open` param and
     `.show()`/`.hide()` methods, populated on demand.

Two tabs demonstrate two different ways to structure the click target:

  Tab A -- each panel is already its OWN small `pn.pane.Matplotlib`, with an
    explicit "Expand" button underneath it (no gesture ambiguity with the
    ipympl toolbar's own pan/zoom click-drag).
  Tab B -- all panels stay in ONE combined Figure (`fig.subplots(2, 3)`,
    matching how HI-Jass's actual `_render_summary` builds its 3x4 grid
    today) and a click is routed to the right panel via matplotlib's own
    `button_press_event` + `event.inaxes` -- so porting Summary would not
    strictly require breaking it into separate figures first.

The demo data is a REAL `HotJassModel().density_scan()` run (bare
constructor = the DANTE preset, the app's own regression anchor) --
`hotjass_core.py` / `hotjass/` are imported completely unmodified, which is
itself part of what this spike is meant to demonstrate (physics layer
untouched, only the GUI layer changes).

Run interactively (opens a browser):
    panel serve app.py --show

Run as a headless server only (what a real Ubuntu/ARM deployment looks
like -- no window manager, no --show):
    panel serve app.py --address 0.0.0.0 --port 5006
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import panel as pn

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from hotjass_core import HotJassModel  # noqa: E402 -- unmodified physics layer

pn.extension("modal")

# ------------------------------------------------------------------ data
model = HotJassModel()  # bare constructor == DANTE preset (existing anchor)
scan = model.density_scan()
n_e = scan["n_e"] / 1e20

PANELS = [
    ("Temperature [keV]", [("T_e", scan["Te"]), ("T_i", scan["Ti"])]),
    ("Heating [MW]", [("P_e", scan["P_e"]), ("P_i", scan["P_i"])]),
    ("Fusion power [MW]", [("P_f,tot", scan["Pf_tot"]), ("P_f,th", scan["Pf_th"]),
                            ("P_f,b", scan["Pf_b"]), ("P_f,bb", scan["Pf_bb"])]),
    ("Neutron rate [1/s]", [("Y_n", scan["Y_neutron"])]),
    ("Times [s]", [("tau_S", scan["tau_S"]), ("tau_Ee", scan["tauE_e"]),
                   ("tau_Ei", scan["tauE_i"]), ("tau_IE", scan["tau_IE"])]),
    ("Toroidal beta [%]", [("beta_t", scan["beta_T"])]),
]


# An interactive (ipympl) matplotlib pane has FIXED intrinsic pixel
# dimensions = figsize * dpi -- it does not rescale to fit a differently
# declared Panel width/height, it just gets clipped by the wrapping div.
# So every place that sizes a pn.pane.Matplotlib(interactive=True, ...)
# must derive width/height from the SAME figsize/dpi used here, not a
# separately-guessed number (found the hard way: an earlier version
# declared height=520 against a 5.2in*120dpi=624px-tall figure and
# silently clipped the bottom ~100px).
SMALL_FIGSIZE, SMALL_DPI = (2.6, 2.0), 100
BIG_FIGSIZE, BIG_DPI = (6.8, 5.2), 120
BIG_W, BIG_H = int(BIG_FIGSIZE[0] * BIG_DPI), int(BIG_FIGSIZE[1] * BIG_DPI)


def draw(ax, series, small: bool) -> None:
    for label, y in series:
        ax.plot(n_e, y, label=label)
    ax.set_xlabel("n_e [1e20 m^-3]", fontsize=7 if small else 10)
    if not small:
        ax.legend(fontsize=9)
        ax.grid(alpha=0.3)


def make_fig(title: str, series, small: bool) -> plt.Figure:
    figsize, dpi = (SMALL_FIGSIZE, SMALL_DPI) if small else (BIG_FIGSIZE, BIG_DPI)
    fig = plt.Figure(figsize=figsize, dpi=dpi)
    ax = fig.add_subplot(111)
    draw(ax, series, small)
    ax.set_title(title, fontsize=8 if small else 13)
    fig.tight_layout()
    return fig


# ------------------------------------------------------------- shared modal
# Modal sized with headroom over the big pane's own BIG_W x BIG_H for the
# heading line + the Modal's own title bar/close button/margin.
modal = pn.Modal(
    pn.pane.Markdown("_(click a panel, or its Expand button, to see it here)_"),
    name="Enlarged panel", margin=20, width=BIG_W + 60, height=BIG_H + 140,
)


def open_enlarged(title: str, series) -> None:
    big_fig = make_fig(title, series, small=False)
    big_pane = pn.pane.Matplotlib(
        big_fig, interactive=True, dpi=BIG_DPI, tight=True,
        width=BIG_W, height=BIG_H,
    )
    modal[:] = [f"### {title}  (drag to zoom, use the toolbar to pan/reset)", big_pane]
    modal.open = True


# --------------------------------------- Tab A: independent tiles + button
def tile(title: str, series) -> pn.Column:
    fig = make_fig(title, series, small=True)
    pane = pn.pane.Matplotlib(fig, dpi=100, tight=True, width=260, height=200)
    btn = pn.widgets.Button(name="Expand ⤢", button_type="light", width=90)
    btn.on_click(lambda event, t=title, s=series: open_enlarged(t, s))
    return pn.Column(pane, btn, width=280, margin=10)


tab_a = pn.FlexBox(*[tile(title, series) for title, series in PANELS])

# ---------------------------- Tab B: one combined figure + click-on-panel
COMBINED_FIGSIZE, COMBINED_DPI = (9.5, 5.8), 100
COMBINED_W = int(COMBINED_FIGSIZE[0] * COMBINED_DPI)
COMBINED_H = int(COMBINED_FIGSIZE[1] * COMBINED_DPI)

combined_fig = plt.Figure(figsize=COMBINED_FIGSIZE, dpi=COMBINED_DPI)
axes = combined_fig.subplots(2, 3)
ax_to_panel = {}
for ax, (title, series) in zip(axes.flat, PANELS):
    draw(ax, series, small=True)
    ax.set_title(title, fontsize=8)
    ax_to_panel[ax] = (title, series)
combined_fig.tight_layout()

# Same fixed-intrinsic-size rule as the modal's big_pane above -- width/
# height must match COMBINED_FIGSIZE * COMBINED_DPI exactly, no stretch
# mode (which only ever adjusts CSS layout, never the canvas's own pixels).
combined_pane = pn.pane.Matplotlib(
    combined_fig, interactive=True, dpi=COMBINED_DPI, tight=True,
    width=COMBINED_W, height=COMBINED_H,
)


def on_combined_click(event) -> None:
    if event.inaxes is None:
        return
    entry = ax_to_panel.get(event.inaxes)
    if entry:
        open_enlarged(*entry)


combined_fig.canvas.mpl_connect("button_press_event", on_combined_click)

tab_b = pn.Column(
    "Click *inside* a subplot's data area (not on the toolbar) to enlarge it. "
    "The combined figure is itself already zoomable per-panel via the toolbar below it.",
    combined_pane,
)

# ------------------------------------------------------------------- page
page = pn.Column(
    "# HI-Jass → Panel prototype: click-to-enlarge + real data-zoom",
    "Data below is a real `HotJassModel().density_scan()` run (DANTE preset) "
    "-- `hotjass_core.py`/`hotjass/` are imported completely unmodified.",
    pn.Tabs(
        ("A: independent tiles + Expand button", tab_a),
        ("B: one combined figure + click-on-subplot", tab_b),
    ),
    modal,
)
page.servable(title="HI-Jass Panel prototype")
