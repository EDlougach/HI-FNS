"""Second Panel prototype: a self-contained "Summary window" card with a
Zoom +/- button pair -- deliberately avoids pn.Modal entirely.

Why a second file instead of fixing app.py further: app.py's pn.Modal-based
click-to-enlarge view got MORE clipped after correcting the pane's own
width/height to match figsize*dpi exactly, which means the Modal's actual
effective viewport isn't simply "whatever width/height Panel is told" --
there's a CSS constraint (likely a max-height on the dialog itself) that
this environment has no browser to inspect. Rather than keep guessing pixel
numbers blindly, this version removes the popup/overlay concept entirely.

Design: reuse the SAME "Aa 100%" zoom-button paradigm HI-Jass's desktop app
already has (see memory note ui-scale-accessibility.md) -- but apply it to
the plot figures themselves, not just widget/font scale, which the desktop
app's zoom button does not do today. Two buttons cycle a shared zoom level;
the whole Summary-style grid regenerates at a bigger/smaller figsize (same
dpi) IN PLACE on the page, and the browser's own natural scrolling handles
anything that doesn't fit -- no custom auto-scroll, no Modal, and no
fixed-vs-actual pixel mismatch, because the pane's width/height are always
derived directly from the SAME figsize*dpi used to build the figure (the
exact bug that broke app.py's enlarged view).

UPDATE after live browser testing: the combined grid was originally
interactive=True (ipympl), for a real drag-to-zoom-rectangle toolbar on top
of the discrete zoom levels. Four different attempts at sizing that
interactive pane correctly all failed the same way in a real browser
(content stuck around ~500px wide regardless of explicit width/height, or
of sizing_mode=stretch_width on every parent container) -- symptomatic of
the ipywidgets_bokeh bridge Panel uses for interactive=True, not a
parameter we were getting wrong. The grid below is now a plain STATIC
image (interactive=False): no more drag-to-zoom-rectangle on the combined
grid, but width/height are trustworthy again since a static image is just
an ordinary CSS-sized <img>, and the discrete Zoom +/- levels (the actual
thing being validated here) work reliably.

Not wired into the main app. Standalone spike only, like app.py.

Run:
    panel serve app_summary.py --show
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import panel as pn

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from hotjass_core import HotJassModel  # noqa: E402 -- unmodified physics layer

pn.extension()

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

BASE_FIGSIZE = (9.0, 5.4)  # inches, at zoom level 1.0
DPI = 100
ZOOM_LEVELS = [0.7, 1.0, 1.3, 1.6, 2.0]
zoom_idx = ZOOM_LEVELS.index(1.0)


def build_pane(zoom: float) -> pn.pane.Matplotlib:
    w_in, h_in = BASE_FIGSIZE[0] * zoom, BASE_FIGSIZE[1] * zoom
    fig = plt.Figure(figsize=(w_in, h_in), dpi=DPI)
    axes = fig.subplots(2, 3)
    fs = 8 * zoom
    for ax, (title, series) in zip(axes.flat, PANELS):
        for label, y in series:
            ax.plot(n_e, y, label=label)
        ax.set_title(title, fontsize=fs * 1.15)
        ax.set_xlabel("n_e [1e20 m^-3]", fontsize=fs * 0.85)
        ax.tick_params(labelsize=fs * 0.8)
        if len(series) > 1:
            ax.legend(fontsize=fs * 0.8)
        ax.grid(alpha=0.3)
    fig.tight_layout()
    # STATIC (interactive=False), not ipympl: four separate attempts at
    # sizing an interactive=True pane correctly (explicit width/height,
    # removing them, adding sizing_mode=stretch_width on every parent) all
    # failed the same way -- content stuck at ~500px regardless of what was
    # declared. That's the ipywidgets_bokeh bridge, not a parameter we're
    # getting wrong. A static PNG is a plain <img>, sized via ordinary CSS,
    # with none of that bridge involved -- width/height below are trustworthy
    # here in a way they were not for the interactive pane above.
    # Trade-off: no more drag-to-zoom-rectangle on the combined grid itself.
    w_px, h_px = int(w_in * DPI), int(h_in * DPI)
    return pn.pane.Matplotlib(fig, dpi=DPI, tight=True, width=w_px, height=h_px)


plot_slot = pn.Column(build_pane(ZOOM_LEVELS[zoom_idx]))
zoom_label = pn.pane.Markdown(f"**{int(ZOOM_LEVELS[zoom_idx] * 100)}%**")


def set_zoom(delta: int) -> None:
    global zoom_idx
    zoom_idx = max(0, min(len(ZOOM_LEVELS) - 1, zoom_idx + delta))
    plot_slot[:] = [build_pane(ZOOM_LEVELS[zoom_idx])]
    zoom_label.object = f"**{int(ZOOM_LEVELS[zoom_idx] * 100)}%**"


zoom_out_btn = pn.widgets.Button(name="Zoom −", width=90)
zoom_in_btn = pn.widgets.Button(name="Zoom +", width=90)
zoom_out_btn.on_click(lambda event: set_zoom(-1))
zoom_in_btn.on_click(lambda event: set_zoom(+1))

toolbar = pn.Row(zoom_out_btn, zoom_in_btn, zoom_label, margin=(0, 0, 10, 0))

# plot_slot itself scrolls horizontally once the figure is wider than its
# container (expected at high zoom levels -- 6 panels at 200% is ~1800px,
# wider than most windows, same as zooming into any image); explicit so the
# overflow is a deliberate, visible scrollbar rather than an accidental
# sliver the container's own default sizing produced before.
plot_slot.styles = {"overflow-x": "auto"}

window = pn.Card(
    toolbar, plot_slot,
    title="HOT-Jass — Summary (prototype)",
    sizing_mode="stretch_width",
)

# ------------------------------------------------------------------- page
# stretch_width on both the Card (above) and this root Column: without it,
# Panel's default page width left the whole app narrower than the browser
# window even at zoom=100% (900px figure), which is what made the very
# first zoom level look clipped rather than just "too zoomed in".
page = pn.Column(
    "# HI-Jass → Panel prototype #2: Summary window, zoom buttons, no Modal",
    "Same real DANTE-preset data as prototype #1 (`app.py`). This version has "
    "no popup/overlay at all: **Zoom +/-** regenerate the whole grid at a "
    "bigger/smaller figsize in place; the browser's own page scroll handles "
    "anything that overflows. The grid is now a static image (see the code "
    "comment on why) -- no more drag-to-zoom-rectangle toolbar, but the "
    "Zoom +/- levels size correctly.",
    window,
    sizing_mode="stretch_width",
)
page.servable(title="HI-Jass Panel prototype 2")
