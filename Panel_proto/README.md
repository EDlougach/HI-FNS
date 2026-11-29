# Panel prototypes: validating the HOT-Jass web port before committing

None of these are wired into the main app. Three, in order tried:

- **`app.py`** -- click a panel (or its Expand button) to pop it up bigger
  in a `pn.Modal` dialog. First attempt at "make a tiny multi-panel plot
  readable and zoomable"; unresolved clipping bug, superseded.
- **`app_summary.py`** -- no popup at all: a self-contained "window" card
  with **Zoom +/-** buttons that regenerate the whole grid bigger/smaller
  in place, same paradigm as HI-Jass's existing "Aa 100%" zoom button.
  **This is the one that actually works** after live browser testing --
  see below.

- **`app_dashboard.py`** -- the real structural test: a simplified HI-Jass
  *window*, input rail on the left (real widget types: numeric fields,
  checkbox, radio group, dropdown, Run button) and, on the right, a
  **Mode** radio that switches between (Operating point) a scrollable text
  **Dashboard** with hover tooltips side by side with a **geometry**
  column (tokamak+NBI top view, plasma shape), and (Scan) the
  Summary-style plot grid -- actually re-solving `HotJassModel` on every
  Run click. The page has a gray Tkinter-like background and raised,
  turquoise/magenta 3D buttons, and every vertical border (rail/Dashboard,
  Dashboard/geometry, rail/Scan grid) is a thick, mouse-draggable splitter.
  Scan mode is 3 sub-tabs, not one 6-panel grid. A **Preset** dropdown
  (real DANTE/JET numbers, 2 NBIs each) reconfigures the whole plasma +
  beam list at once. **Save Config As...** lets the user pick the
  destination folder via the browser's File System Access API (falls back
  to a plain download otherwise); **Choose File** reloads one. The rail
  itself is now the real app's own 2-column label+field layout, in
  titled/collapsible Cards ("Presets"/"Plasma"/"Losses"), not a flat
  widget stack. Multiple browser tabs against the same server get
  independent, non-leaking state.
  **Confirmed working**, including in a real (headless, screenshotted)
  browser -- see "How this was actually verified" and the sections below
  for the tooling that made each of these checkable this session.

- **`app_dialog.py`** -- a different shape of test: not a full app page but
  a single Windows-style **modal dialog** (defaults to near-fullscreen, 90vw
  x 93vh, and is resizable by dragging its bottom-right corner like a real
  window; `background_close=False`, a hand-built title bar with its own
  close button), holding a handful of standard controls (dropdown, 2x radio
  button group, 2x slider, checkbox) that reactively redraw a real DANTE
  NBI-targeting-geometry Matplotlib figure in the dialog's centre, plus
  OK/Cancel/Exit. The centre pane is itself a 3-way **View** switch --
  Geometry (the single reactive plot) / Multi-plot (a taller-than-the-box
  stack of 3 plots) / Text (a References-tab-style panel with real
  clickable citation links and GitHub/feedback buttons) -- inside a fixed-
  height container that scrollbars only when content actually overflows it.
  It can also launch a SECOND, independent `pn.Modal` from a button inside
  itself (stacked visually on top), and a genuinely non-modal
  `pn.layout.FloatPanel` (draggable, no dimmed backdrop, doesn't block the
  dialog behind it) from another button; a third button runs a real
  background `HotJassModel` scan on a thread, driving a determinate
  progress bar and a busy spinner via `pn.state.execute()`. Later extended
  (per `GUI_design_next_steps.txt`) with a validated typed input + error
  dialog, an Accordion replacing the flat controls Card, toast
  notifications, minimize/maximize on the title bar, a second FloatPanel,
  a File menu, cancellable scan, Save/Load settings from inside the modal,
  and Enter/Escape keyboard shortcuts.
  **Confirmed working** after several real bugs found and fixed by actually
  clicking it (CDP-driven) and screenshotting/DOM-inspecting the result --
  see "`app_dialog.py` -- dialog-specific findings" below.

## Run any of them

```bash
cd HI-Jass
.venv/bin/pip install -r Panel_proto/requirements.txt
.venv/bin/python -m panel serve Panel_proto/app.py --show             # variant 1
.venv/bin/python -m panel serve Panel_proto/app_summary.py --show     # variant 2
.venv/bin/python -m panel serve Panel_proto/app_dashboard.py --show   # variant 3
.venv/bin/python -m panel serve Panel_proto/app_dialog.py --show      # dialog test
```

`--show` opens a browser automatically (needs a local display). On a
headless box, drop `--show` and add `--address 0.0.0.0 --port 5006`, then
open `http://<server>:5006/app` (or `/app_summary`, `/app_dashboard`) from
your own machine. Run several at once with `--port` set differently on
each. Panel does not hot-reload -- restart the process after pulling a
code change.

All three use the same real `HotJassModel` -- `hotjass_core.py`/`hotjass/`
are imported unmodified from the parent repo.

## Styling: gray page + turquoise/magenta buttons (`app_dashboard.py`)

Confirmed working via a real screenshot (see "How this was actually
verified" below) -- a "more vivid", Tkinter-like look:

- Page background is `#d9d9d9`, the literal classic Tk widget-background
  gray, via a global stylesheet on `body` (not inside any shadow root, so
  a plain `pn.extension(raw_css=[...])` rule reaches it directly) plus the
  same color set as `styles=` on the root `page` Column, belt-and-suspenders.
- Every button-like widget (Zoom -, Zoom +, Run, and the Operating
  point/Scan mode toggle) is turquoise; the toggle's *currently selected*
  option is magenta instead.

**Why this needed real DOM inspection, not just CSS by inspection**: Panel
renders each Button/RadioButtonGroup inside its OWN shadow root (`<button
class="bk-btn bk-btn-default">`, `bk-btn-primary` for Run, plus `bk-active`
on the selected radio option) -- confirmed by walking `document` and every
nested `shadowRoot` via Chrome DevTools Protocol (`Runtime.evaluate`),
since global CSS cannot cross a shadow boundary. The fix is Panel's
`stylesheets=[...]` widget parameter, which Panel injects directly into
that widget's own shadow root.

First attempt used plain `.bk-btn { background-color: turquoise; }` with
no visible effect -- dumping the shadow root's `<style>` tags via CDP
confirmed the rule WAS injected (last `<style>` in the root) but simply
lost the cascade: Bokeh's own built-in rule targets the more specific
`button.bk-btn.bk-btn-default` (element + 2 classes), which outranks a
plain single-class selector regardless of source order, since CSS
specificity beats "later wins" ties. Fixed by adding `!important` to the
three properties that matter (`background-color`, `border-color`,
`color`) -- cheaper than chasing every state/variant selector Bokeh's own
stylesheet uses.

### How this was actually verified (no prior browser access in this
environment -- this is new capability worth reusing for later prototypes)

This sandbox has `google-chrome` and Node but no Playwright/Selenium.
Built a minimal screenshot pipeline instead:
1. `google-chrome --headless --remote-debugging-port=9222
   --remote-allow-origins=*` as a persistent daemon (`setsid ... &
   disown`, survives across separate tool calls).
2. `curl -X PUT "http://127.0.0.1:9222/json/new?<url>"` opens a real tab
   at the running `panel serve` URL and returns its
   `webSocketDebuggerUrl`.
3. A tiny Python script (`websocket-client` + the Chrome DevTools
   Protocol) connects to that URL, waits a few seconds for the actual
   Bokeh websocket session to finish rendering, then calls
   `Page.captureScreenshot` and decodes the base64 PNG.
4. For DOM/CSS questions specifically (not just "does it look right"),
   `Runtime.evaluate` ran JS in the live page to recursively walk every
   shadow root and dump real class names / computed styles / injected
   `<style>` tag contents -- this is what caught the CSS-specificity bug
   above instead of guessing at another fix blind.
`--dump-dom` (Chrome's simpler CLI flag) does NOT work for this -- it
serializes the page before BokehJS finishes its async render and does not
traverse shadow roots at all; it produced an essentially-empty document
both times it was tried.

## 3D/raised buttons -- the gradient + box-shadow already covered above

The button styling above (turquoise/magenta, raised) already reads as "3D"
-- a top-lit gradient plus a solid-color drop "lip" shadow underneath, with
an `:active` state that shrinks the shadow and nudges the button down 2px
to fake a press-in. Confirmed via a zoomed-in CDP screenshot crop (not just
the full-page one) -- at full-page scale a subtle box-shadow can be easy to
mistake for "no effect".

## Draggable vertical splitters (`VSplitter`, `app_dashboard.py`)

Thick (12px), mouse-draggable dividers between rail/Dashboard/geometry (or
rail/Scan grid) -- confirmed working via simulated drags through Chrome
DevTools Protocol (`Input.dispatchMouseEvent`: mousePressed, several
mouseMoved steps, mouseReleased), each followed by a screenshot to confirm
the pane actually resized, not just that the JS ran without error.

**Why a custom component was needed at all**: Panel 1.9.4 has no built-in
split-pane/resizable-divider widget (checked `panel.layout`'s public names
and grepped the installed package for "splitter"/"resizable" first, to
avoid reinventing something that already existed). The closest relative,
`pn.layout.Swipe` (an image-comparison slider), uses the same underlying
mechanism this borrows: **`pn.reactive.ReactiveHTML`**, Panel's supported
way to bind real, executing JS to a custom template. A plain `pn.pane.HTML`
with an inline `<script>` tag CANNOT do this -- script tags inserted via
`innerHTML` never execute, a browser security behaviour with no
Panel-side workaround.

**API pitfall caught by reading Swipe's own source, not guessed**: inside
a ReactiveHTML `_scripts` block, the component's own root DOM node is
`view.el`, not `self.el` (`self` is for calling one of the component's
*other* named scripts, e.g. Swipe's `self.adjustSlider()`). An early draft
here used `self.el` by analogy with plain-JS `this`; copying
`panel/layout/swipe.py`'s actual `_scripts['drag']` implementation instead
of guessing caught this before it was ever run.

**Two real bugs caught only by simulating a drag and reading the DOM back
afterward, not by "the code looks right"**:
1. First version set `target.style.width = w + 'px'` directly. The Zoom
   buttons' sibling (a plain `pn.Column`, the rail) resized correctly; the
   Dashboard/geometry splitter's sibling (a `pn.pane.HTML`/`Matplotlib`)
   visibly did NOT move at all. Reading the dragged element's `style` and
   its shadow root's `<style>` tags back via CDP showed why: our width WAS
   applied as an inline style, but Panel's own generated stylesheet
   declares `:host { width: ...px !important }` for that widget type,
   and a stylesheet's `!important` rule beats a plain (non-important)
   inline style regardless of specificity. Fixed with
   `target.style.setProperty('width', w + 'px', 'important')` --
   inline-`!important` is the one thing that outranks it.
2. Even after that fix, the same pane still didn't shrink below its
   original width. Reading `element.style.cssText` back showed why:
   `min-width` was ALSO set (both inline and in the widget's own
   stylesheet) to the original width, and CSS always honours `min-width`
   over a smaller `width`, independent of `!important`. Fixed by keeping
   `min-width` in lock-step with `width` on every drag step, also via
   `setProperty(..., 'important')`.

Net effect: `VSplitter`'s drag handler sets `width`, `min-width` and `flex`
together, all with `!important`, on `view.el.previousElementSibling`. The
pane to the RIGHT of a splitter doesn't need any special handling -- it
just keeps its own width, and the containing Row already scrolls
horizontally (`overflow-x: auto`, same mechanism as the Scan grid's Zoom
+/- at high zoom) if the total no longer fits.

## `app.py` -- known issue, not resolved, not pursued further

The enlarged view (either tab) clips the bottom of the figure inside the
`pn.Modal`. Matching the pane's declared width/height to its exact
`figsize * dpi` made it *worse*, not better -- `pn.Modal`'s effective
viewport does not simply follow the width/height Panel is told for it, and
there's no browser/dev-tools in this environment to find out what does
control it. Superseded by `app_summary.py`.

## `app_summary.py` -- confirmed working, in a real browser, after 2 fix rounds

- Click **Zoom +** / **Zoom -**: the whole grid regenerates bigger/smaller
  in place. Works correctly.
- The combined grid is a **static image**, not an interactive canvas -- see
  "the ipympl dead end" below for why. No drag-to-zoom-rectangle toolbar on
  it; the Zoom +/- discrete levels are the validated capability.

### The ipympl dead end (useful if revisiting interactive matplotlib in Panel)

The original design made the combined grid `interactive=True` (ipympl), for
a real matplotlib toolbar (pan/zoom/save) on top of the discrete zoom
levels. **Four consecutive fixes, each tested live in a real browser, all
failed**:

1. Pane `width=`/`height=` set to exactly match `figsize * dpi` -> bottom of
   the figure clipped.
2. Same idea applied to the Modal in `app.py` -> clipped *worse*.
3. Removed the explicit width/height, let ipympl size itself from the
   Figure alone -> only ~1.5 of 6 panels visible, tiny hard-to-see
   horizontal scrollbar.
4. Added `sizing_mode="stretch_width"` on the Card and the root Column, to
   rule out the page just not using the full window -> **no change at
   all**, same ~500px-wide content area regardless of window size or zoom
   level.

That last result is the tell: an explicit size, no size, and "please use
all available width" all produced the same fixed narrow width. That's not
a parameter we were getting wrong -- it's `pn.pane.Matplotlib(...,
interactive=True)`'s route through the `ipywidgets_bokeh` bridge (confirmed
via traceback earlier: it imports `ipykernel` and `ipywidgets_bokeh`
specifically for this path) not laying out the way Panel's own docs
describe, at least at panel==1.9.4 / ipympl==0.10.0 / ipywidgets==8.1.9.
Switched the combined grid to `interactive=False` (a plain PNG, an ordinary
CSS-sized `<img>`, no bridge involved) and the same width/height-from-
figsize*dpi approach that failed for the interactive pane worked
immediately.

**If real per-subplot drag-to-zoom is wanted later**, don't retry it on a
6-panel combined figure inside a Card/Column stack like this one -- test
`interactive=True` in complete isolation first (a bare `pn.pane.Matplotlib`
with nothing else on the page) to separate "does ipympl work in Panel at
all here" from "does it work inside our specific layout", and check for a
newer ipympl/panel release, since this may just be a version-specific bug.

## `app_dashboard.py` -- what to check

Left rail, real HI-Jass widget types mapped to Panel equivalents (see the
module docstring for the full CTk-widget -> Panel-widget table): a
**functional** Operating point/Scan Mode radio, 4 numeric fields (R0, a,
B0, Ip) pre-filled with DANTE's real defaults, an equipartition checkbox, a
Confinement dropdown with the same 4 v1 labels as the real app, and a Run
button. Right side switches with the Mode radio:

- **"Operating point"** (default): TWO columns side by side.
  1. A text **Dashboard**, one row per quantity (feasibility,
     tau_E,e/tau_E,i, T_e, T_i, n_e0, the beam-power loss breakdown,
     P_alpha, P_fusion, neutron rate, Q, <E_fast>, beta_t -- a
     representative subset of the real app's `DASH_ROWS`). Each row label
     has a plain HTML `title="..."` attribute, so **hovering it shows a
     short beginner-facing tooltip** using the browser's own native
     tooltip -- no JS or extra Panel widget, deliberately, to avoid a
     repeat of the ipympl sizing surprise (see below). It has a **fixed
     width (420px)** and its own `max-height`/`overflow-y: auto` box, so
     a long list scrolls inside itself instead of stretching across the
     whole results area (it used to take the entire width via
     `stretch_width` -- that's the "too wide" issue this fixed) or
     pushing the rail out of view.
  2. A **geometry** column: one wide static-image figure with two panels
     **side by side** (tried stacked/tall first -- a `pn.Row` clipped the
     lower panel instead of giving it the height its own declared size
     asked for; side by side sidesteps that entirely), re-using
     `hi_jass_app.py`'s own drawing code: tokamak + NBI top-view
     targeting geometry (left -- torus outline, centrepost, each beam's
     tangency point and co-/counter-injection arrow) and the Miller
     D-shape plasma poloidal cross-section (right -- R0/a/kappa/delta),
     both always reflecting whatever `model.plasma`/`model.beams` last
     had after Run. Simplified vs. the real app's Deposition tab: no
     chord attenuation/blocked-beam overlay, since that needs the full
     deposition machinery this spike doesn't carry. **Zoom +/- also
     scales this figure** (same `ZOOM_LEVELS`/`state["zoom_idx"]` the Scan
     grid uses) -- confirmed via screenshots at 70%/100%/160%, figure and
     font sizes both scale together. The Dashboard column itself does NOT
     zoom (it's plain scrollable text, not a figure -- zooming text wasn't
     asked for and CTk's own "Aa 100%" button already covers that need in
     the real app).
- **"Scan"**: the same 6-panel Summary-style static-image grid as
  `app_summary.py`, plus its Zoom +/- buttons.

Switching the Mode radio re-renders immediately, no Run needed (it just
redraws from whatever was last solved). Clicking **Run** recomputes both
the Dashboard's operating point AND the Scan's density scan together, so
whichever view you're on is up to date.

- Change a numeric field (e.g. R0) or the Confinement dropdown, click
  **Run** -- both the Dashboard values and the Scan plots should refresh,
  actually re-solved from `HotJassModel` with the new values (not just
  redrawn from cached data).
- Zoom +/- affects whichever figure is showing -- the geometry panels in
  Operating-point mode, or the 6-panel grid in Scan mode; it has no effect
  on the Dashboard's own text/scroll box.
- Tried an edge case here already: setting `a` (minor radius) to 0 and
  clicking Run shows `status = "Error: float division by zero"` rather than
  crashing the session -- errors in the physics solve are caught and
  surfaced, not fatal.

Confirmed via direct callback testing AND in a real (headless, CDP-driven)
browser -- see "How this was actually verified" above and the sections
below for Preset/Config/multi-session testing specifically.

## Preset dropdown -- DANTE/JET, 2 NBIs each

`PRESETS_UI` holds real DANTE/JET numbers copied straight from
`hi_jass_app.py`'s own `PLASMA_PRESETS`/`MACHINE_HEATING_PRESETS` (R0, a,
kappa, delta, B0, Ip, n_e0, Z_eff, D/T mix, confinement mode, and the
2-beam NBI list) -- not re-derived, so switching presets here should match
the real app's own numbers. `apply_preset(name)` sets all of it on
`model.plasma`/`model.beams` at once, mirrors the 4 numeric fields back
onto the rail widgets, and re-solves.

Confirmed in a real browser: picked "JET" from the dropdown via a genuine
`<select>` value+change event, waited for the round trip, and screenshotted
-- R0/a/B0/Ip fields, the Confinement dropdown, the Dashboard values
(P_NB = 26.5 MW = 13.25 x 2, n_e0 = 6.0e19), and BOTH the tokamak-scale
top-view geometry and the plasma-shape panel all updated correctly to
JET's real numbers, including both beams correctly labelled "co" (JET's
two real beams are both co-current, unlike DANTE's co+counter pair).

## Config file Save/Load

`config_upload` (`pn.widgets.FileInput`) reads an uploaded JSON file and
calls `apply_config()`, which applies the named preset first (so the beam
list matches), then overlays the saved individual field values on top (in
case the user tweaked something away from the preset before saving).
Neither this nor the Save side is a server-side settings file like
`hi_jass_app.py`'s own `~/.hi_jass/settings.json` -- a shared server file
would leak between concurrent users, the opposite of what multi-session
isolation (below) checks for.

**"Save Config As..." picks the destination folder** -- a follow-up ask
after the first version (a plain `pn.widgets.FileDownload`) only ever
landed in the browser's fixed default Downloads folder with no choice of
where. `SaveAsButton` is a custom `ReactiveHTML` component that calls the
browser's **File System Access API** (`window.showSaveFilePicker()`),
which opens a REAL native "Save As" dialog letting the user choose any
folder + filename, then writes the JSON there directly. Falls back to an
ordinary Blob-download (no folder choice, but works everywhere) for
browsers without that API -- it's Chromium-only as of this writing, not in
Firefox/Safari. `content`/`filename` are plain `param.String`s that Python
keeps current (refreshed at the end of `solve_and_refresh()`, i.e. after
every Run/preset/config-load) rather than being recomputed at click time,
because `showSaveFilePicker()` must be called SYNCHRONOUSLY within the
click handler's own call stack to count as a user gesture -- a value that
only arrived later over the websocket would be rejected outright.

**Confirmed with real download-then-upload round trips**, not just by
calling the Python functions directly -- though the exercise surfaced more
dead ends than any other feature this session, each one real and each one
resolved by testing rather than assuming:
- First (with the original plain `FileDownload`): `Page.setDownloadBehavior`
  (a first attempt with `Browser.setDownloadBehavior` silently did
  nothing -- no error, no file, because it's the wrong CDP domain for a
  page-scoped download) plus a plain `.click()` on the rendered `<a>` --
  produced a real `hi_jass_config.json` on disk with the exact current
  (JET) state.
- Upload: switched the live session to "DANTE", then used CDP's
  `DOM.setFileInputFiles` (which sets a REAL file on the actual `<input
  type=file>` element and fires a real `change` event -- this is the
  correct way to simulate a file chooser; `.click()`/JS assignment cannot
  set `.files` on a file input for security reasons) with the
  just-downloaded JSON. The app reloaded to JET -- correct R0/a/B0/Ip,
  confinement, geometry and Dashboard values, plus
  `status = "Config loaded (JET)"`.
- A dead end that briefly looked like a click-blocking overlay bug:
  `document.elementFromPoint()` at the Save button's coordinates returned
  a DIFFERENT (ancestor) element. It wasn't a bug -- `elementFromPoint`
  simply doesn't pierce shadow DOM boundaries from the top-level document,
  and the button lives inside several nested shadow roots (same reason
  plain global CSS can't reach a button's own style, see above).
- After switching to the new `SaveAsButton`/`showSaveFilePicker`, a
  synthetic JS `.click()` on the button produced a real, caught error:
  `SecurityError: ... Must be handling a user gesture to show a file
  picker.` -- confirming the click really does need to be a genuine,
  CDP-`Input.dispatchMouseEvent`-driven click (as used successfully
  earlier for the plain FileDownload's anchor), not a scripted one.
- With a real trusted click and `showSaveFilePicker` actually available,
  no error and no file ever appeared, even after several seconds --
  confirmed (by temporarily deleting `window.showSaveFilePicker` to force
  the fallback branch, which then downloaded correctly) that the code
  path itself is fine; the native OS "Save As" dialog the API opens simply
  cannot be driven any further in this headless, display-less sandbox
  (no window manager to render it, no human to click "Save" in it). This
  is an environment limit, not a bug -- **the actual folder-picker
  behaviour needs a real desktop browser to confirm visually.**

### Follow-up: "it still just downloads, no folder picker" in real use

Reported after live testing. Root cause: `showSaveFilePicker` only exists
in a **secure context** -- `https://`, or the special-cased
`http://localhost`/`http://127.0.0.1` -- and is simply `undefined`
anywhere else, including a plain `http://` LAN IP or hostname (exactly how
`panel serve --address 0.0.0.0` gets opened from another machine, or even
from the same machine if the URL used isn't literally `localhost`). With
no secure context, the code was already doing the documented, correct
thing (falling back to a plain download) -- it just did so silently, with
no way to tell that apart from "the feature is broken."

**Reproduced, not just inferred**: served the app on `0.0.0.0` and opened
it via the machine's real LAN IP (`http://192.168.x.x:5099`) instead of
`localhost` in the same headless Chrome -- confirmed via
`window.isSecureContext` (`false`) and `typeof window.showSaveFilePicker`
(`"undefined"`) that this reproduces the exact symptom.

**Fix**: there's no workaround for the secure-context requirement itself
(it's a hard browser security rule, not a bug to route around) -- so the
fix is making the silent case visible instead. The button now has a
small status line under it that says e.g. *"No folder picker: this page
isn't a secure context (needs https://, or http://localhost) -- saved to
the default Downloads folder instead"* or *"...this browser doesn't
support it..."*, confirmed rendering correctly via the same
0.0.0.0/LAN-IP reproduction above (screenshot showed the message exactly
under the button after clicking).

**What this means for real use**: the folder-picker only works when
either (a) accessed as `http://localhost:...` on the same machine the
server runs on, or (b) the eventual HOT-Jass deployment is served over
HTTPS (a reverse proxy with a TLS cert, even a self-signed one for
internal/LAN use, would be enough) -- accessing an ARM server's plain
`http://<hostname>:port` from another machine will always fall back to a
plain download, in every browser, permanently, not just in this
prototype.

**Correction after the actual live report**: the user WAS already on
`http://localhost:5006/...` (a real secure context) and still only got a
plain download -- so the cause above, while real and worth documenting,
wasn't the one that hit in practice. The actual browser was Firefox,
which doesn't implement the File System Access API **at all**, regardless
of secure context -- Mozilla has declined to add `showSaveFilePicker` over
API-design disagreements, and there's no flag or workaround; this is a
permanent browser limitation, not a bug or a missing check. The inline
status message (which line 401-409 above added) correctly reported this
as "this browser doesn't support it." One practical mitigation entirely on
Firefox's own side: `about:preferences` -> General -> Files and
Applications -> Downloads -> "Always ask you where to save files" -- with
that on, Firefox's OWN download prompt asks for a folder on every
download, including this fallback, which gets the user the same practical
outcome even though the page itself has no way to trigger it there.

## 2-column rail + titled/collapsible sections

A follow-up ask: the real app's input rail (label LEFT of a width=120
entry, `_add_entries` in `hi_jass_app.py`) reads much better for a long
field list than Panel's own `FloatInput` default of drawing its name
ABOVE the field, and its sections (NBI-1/NBI-2/Losses/"Aux heating
(ECRH/ICRH)") are titled, collapsible frames (`CollapsibleSection`), not
one flat stack of widgets.

Both port cleanly:
- `labeled_row(label, widget, field_width=120)` sets `widget.name = ""`
  (suppresses Panel's own above-field label) and wraps it in a
  `pn.Row(pn.pane.Markdown(label), widget)` -- a label column + a field
  column, exactly `hi_jass_app.py`'s own 2-column grid, including the same
  120px field width it uses.
- `pn.Card(..., title=..., collapsed=...)` is the direct equivalent of
  `CollapsibleSection` -- same names, same default-expanded state
  ("Presets"/"Plasma" start open, "Losses" starts collapsed) as the real
  rail. A future NBI-1/NBI-2/"Aux heating" section is just another Card
  with `labeled_row()` entries inside -- this doesn't need a new pattern,
  it already scales.

**One real width-fighting bug, caught by screenshot, not assumed away**:
the Confinement dropdown (inside "Losses") first got a plain 120px field
width like the numeric entries, and its longest option
("IPB98(y,2) ELMy H-mode") rendered clipped behind its own chevron.
Switching to `sizing_mode="stretch_width"` (so the field would grow to
fill the row) had NO visible effect -- confirmed via a second screenshot,
still clipped identically -- because Panel's `Select` widget apparently
enforces its own width the same stubborn way the Matplotlib/HTML panes did
during the splitter work (see above). Gave up on stretch and just used a
wider fixed width (175px, with a narrower 70px label) instead -- confirmed
correct with the longest confinement option fully visible, no clipping.

Confirmed visually: both "Plasma" (expanded by default) and "Losses"
(collapsed by default, then expanded by clicking its header) render
correctly, R0/a/B0/Ip show label-left with no clipping, and the
Confinement dropdown shows every option's full text.

## Multi-user session isolation

`panel serve` re-runs the ENTIRE script once per browser session (each new
tab/connection gets a fresh Bokeh document), so `model = HotJassModel()`
and `state = {...}` -- both plain module-level globals -- are actually
fresh PER SESSION, not shared across every visitor. This was flagged
after the previous round of feature-checking as an assumption that had
never actually been tested with two simultaneous users, since it's the
kind of thing that's invisible until it breaks.

**Confirmed, not just assumed**: opened two independent CDP tabs against
the SAME running `panel serve` process. Tab A was switched to the JET
preset; tab B, opened fresh afterward, loaded at the DANTE defaults (its
own independent script execution) and was then set to a distinct R0
(5.55, not used by any preset) and Run. Re-screenshotting tab A afterward
showed it still at JET/R0=2.96, completely unaffected by tab B's change --
confirmed cross-session isolation holds in both directions. Good for the
"never more than ~5 users, but at least 2 concurrently" scale this is
meant for -- each session is an independent Python process's worth of
state (a full HotJassModel plus a small dict), not a database row or
anything requiring its own concurrency handling.

## Findings so far (confirmed by actually running the server, not just
reading docs)

- `pn.pane.Matplotlib(..., interactive=True)` needs three packages beyond
  `panel` itself, or it fails with `ModuleNotFoundError` -- but only at
  first *request* time, not at import time: `ipympl`, `ipykernel`, and
  `ipywidgets_bokeh` (all in `requirements.txt` here, though only needed at
  all if something re-enables an interactive pane).
- `pn.Modal` wants `pn.extension("modal")` declared explicitly (a warning,
  not a hard error, if you forget).
- A static (`interactive=False`) `pn.pane.Matplotlib`'s width/height,
  derived from the exact `figsize * dpi` used to build the figure, work
  reliably. The same approach does not work for `interactive=True` panes in
  this environment -- see above.

## `app_dialog.py` -- dialog-specific findings

A different question from the other three prototypes: not "can Panel build
this app page" but "does Panel give a real Windows-dialog *feel* -- modal,
blocking, sized smaller than the screen, with its own OK/Cancel/Exit". Yes,
confirmed live (CDP click + screenshot + DOM/computed-style inspection, same
method as everything else in this file), after finding and fixing 3 real
bugs:

- **`pn.Modal` sized smaller than the viewport, `background_close=False`,
  `show_close_button=False` with a hand-rolled title bar instead**: all
  work as documented. Clicking the dimmed backdrop leaves the dialog open
  (confirmed: a real CDP click at the viewport corner, then a screenshot,
  still shows the dialog). Reactive widgets (dropdown, 2x
  `RadioButtonGroup`, 2x `FloatSlider`, `Checkbox`) inside it correctly
  redraw a static (`interactive=False`) Matplotlib pane in the centre on
  every change -- confirmed by clicking a radio button and diffing the
  before/after screenshot (the beam direction, arrow, and label all flip).
- **Bug 1 -- `RadioButtonGroup(button_type="primary")` has ZERO visual
  contrast between selected and unselected options.** Not a rendering
  fluke: `getComputedStyle()` on both buttons returned the exact same
  `background-color: rgb(0, 114, 181)` for active and inactive alike --
  Bokeh's default theme just doesn't differentiate them at this
  `button_type`. The underlying selection state itself was always correct
  (`bk-active` was on the right element throughout). Fixed with a small
  CSS override passed via `stylesheets=[...]` on the widget (this is the
  `Layoutable.stylesheets` param -- a list of raw CSS strings injected into
  that *specific component's own shadow root*, which is the right tool
  here: `pn.extension(raw_css=...)` only reaches the main document, not a
  shadow root, per the `VSplitter` width-fighting bug found earlier in
  `app_dashboard.py` work).
- **Bug 2 -- a status/confirmation readout placed inside the modal's own
  footer never becomes visible.** The natural first instinct (`OK`'s
  callback both writes a summary string AND sets `modal.open = False`)
  fails because both happen in the same Python callback -- the readout is
  destroyed along with the rest of the modal's contents before the browser
  ever paints it. Fix: put the status pane on the **backdrop page**, behind
  the modal, not inside it -- then closing the modal *reveals* the already-
  updated text instead of destroying it. Confirmed working for both OK and
  Cancel (each screenshot shows the correct summary/"Cancelled" text with
  the dialog gone).
- **Bug 3 -- closing a `pn.Modal` (`.open = False`) does not collapse the
  page-flow space Panel reserves for it.** Its own CSS zeroes the shadow
  *host*'s box (`:host(...){width:0;height:0;}`), but Panel's outer wrapper
  around it still reserves the full declared `width=`/`height=` (880x680
  here) in the surrounding layout regardless of open/closed state. Any
  content placed AFTER the modal in the page `Column` gets pushed below the
  fold once the modal supposedly "goes away" -- confirmed by walking
  `getComputedStyle` up from the (correctly populated, `display: visible`)
  exit message's text node after a real Exit click and finding it laid out
  ~1100px down the page while the viewport is ~900px tall. Fix: put the
  modal LAST in the page `Column`, after everything that should stay
  reachable once it closes (its own `position: fixed` overlay/content, at
  z-index 100001+, still renders on top of everything when open --
  DOM order only matters for the reserved-space side effect, not stacking).
- **`window.close()` from an Exit button's `js_on_click`: real, but
  narrower than expected, and actively harmful when paired with a Python
  callback on the same click.** Tested two scenarios via CDP, not assumed:
  a tab with exactly ONE navigation-history entry (created fresh via CDP's
  `/json/new?url=...`, which is what every screenshot in this file's
  pipeline actually is) really does get closed by `window.close()` --
  confirmed by the tab vanishing from `/json/list` afterward. A tab with
  real history (two navigations, standing in for any ordinary
  desktop-browser tab) has the call silently refused by Chrome, per spec --
  but the attempt still left the page's own Python-driven UI broken (the
  Exit button's Python callback's effects were never observed, even though
  the same callback logic was independently confirmed reliable via
  OK/Cancel). Conclusion: don't fire `window.close()` blindly from a button
  that also has a Python `on_click` doing real work -- dropped from
  `app_dialog.py`; Exit is Python-only now (hide the modal, show a "you may
  close this browser tab" message on the backdrop), which is the one
  confirmed reliable in every tested scenario.
- Environment note for next time: this sandbox's `google-chrome
  --headless --remote-debugging-port=9222` now additionally needs
  `--remote-allow-origins=*`, or the CDP websocket handshake itself is
  rejected (`403`, "Rejected an incoming WebSocket connection from the
  http://localhost:9222 origin") -- a newer Chrome default not mentioned
  earlier in this file. Also: Chrome refuses to navigate to a handful of
  "unsafe" ports outright (`ERR_UNSAFE_PORT`) -- port 5061 is one (SIP-TLS);
  5006/8000 are not.

### View switcher (Geometry / Multi-plot / Text) added to the dialog's centre

Requested as a follow-up: can the centre pane switch between a plot and a
scrollable References-style text/button panel, and get real scrollbars.
Yes to all three, confirmed live -- one more real bug found along the way:

- **A `pn.Column(..., scroll="y-auto")` is the right, native tool** -- no
  raw CSS `overflow` hack needed. `scroll="y-auto"` shows a scrollbar only
  when content actually overflows the container's fixed `height=`; it
  stayed invisible for the single-plot Geometry view and appeared for both
  Multi-plot (3 stacked figures, deliberately taller than the box) and, had
  it needed to, Text. Confirmed both states via screenshot, not assumed
  from the parameter's docstring.
- **Bug -- a spurious scrollbar appeared even for the single-plot Geometry
  view**, which should have fit with room to spare. Cause: `pn.pane.
  Matplotlib`'s default `margin` adds a few extra pixels on top of the
  figure's own declared `height=`, and that was enough to push the total
  past the container's fixed height -- triggering a vertical scrollbar,
  which then narrowed the usable width enough to *also* trigger a
  horizontal one. Fixed by setting `margin=0` on every plot pane placed
  inside `content_area` and giving the container itself a little headroom
  over the tallest single-view content (500px box for a 470px pane).
  General lesson: a fixed-height scrollable container needs headroom for
  each child's own margin, not just the sum of their declared heights.
- **Multi-plot mode stays reactive**: its first panel is rebuilt from the
  same `render_geometry(...)` call as the Geometry view, using the beam
  controls' current values, and a control change while Multi-plot is active
  rebuilds it immediately (confirmed: toggled Beam 1's direction while on
  Multi-plot, the top panel's arrow/label flipped in the same screenshot
  pass as the single-view case did).
- **Text mode's links are real anchors, not styled lookalikes** -- confirmed
  by querying the live DOM for `a[href]` after switching to Text and getting
  back the actual `https://doi.org/...` / `https://www.nrl.navy.mil/...`
  URLs (the same citations `hi_jass_app.py`'s own References tab uses, not
  fabricated for this test). A `Button.js_on_click(code="window.open(...)")`
  with **no accompanying Python `on_click`** is the safe pattern for a
  link/button here -- confirmed by scripting an actual `.click()` on the
  "HI-Jass on GitHub" button and watching a real new tab appear in
  `/json/list` navigated to the repo URL. This is narrower than, and does
  not contradict, the Exit finding above: that one failed because a
  `window.close()` attempt was paired with a Python callback mutating the
  *same* page; a link button that only ever calls `window.open` and touches
  nothing else has no such conflict.

### Nested dialog, non-modal floating window, and a real progress bar

Requested as a further follow-up, thinking ahead to a whole GUI built on
dialogs: can a dialog open ANOTHER dialog (modal or not) from a button, and
can a longer calculation show a progress bar / busy indicator. Yes to all
three, confirmed live:

- **A second, independent `pn.Modal` opened from a button inside the
  first** stacks correctly on top of it -- confirmed by screenshot: the
  parent dialog is visibly dimmed by the CHILD's own `.dialog-overlay` (a
  second dark scrim stacks on the first), and the child's content is fully
  lit on top. Declared both dialogs at the PAGE level (siblings, not one
  nested inside the other's object list) and put the child AFTER the parent
  in `page`'s children -- same reasoning as the Bug-3 finding above: since
  both use `position:fixed` at the same z-index, paint order for the tie is
  decided by DOM order, not by which button triggered which. Closing the
  child (its own Close button) cleanly reveals the parent again, still
  fully interactive -- confirmed by screenshot.
- **`pn.layout.FloatPanel`** (needs `pn.extension("floatpanel")`) is a real
  jsPanel-backed floating, draggable, non-modal window -- confirmed to add
  NO dimmed backdrop (screenshot: the rest of the page is exactly as dim as
  before opening it) and to NOT block the dialog behind it -- confirmed by
  clicking a `RadioButtonGroup` option in the still-open parent dialog
  while the FloatPanel was showing on top, and seeing it actually change
  (plus the geometry plot redraw) in the same screenshot. **Toggle it by
  adding/removing it from an empty placeholder container's `.objects`, not
  via its own `status="closed"`** -- reading `panel/layout/float.py`'s
  `_scripts` shows that once `status` is set to `"closed"` once, a JS-side
  `state.closed` flag latches true, and every later status change just
  re-closes it instead of reopening (`else if (state.closed) { ...close();
  return }`) -- only a fresh mount reliably reopens it. Not (yet) confirmed
  live: does closing it via its own window-chrome "X" (rather than the
  Python toggle button) leave the Python-side placeholder in sync -- not
  exercised by this test, since only the Python button was clicked.
- **A real background calculation with a progress bar and busy spinner**:
  a `threading.Thread` runs `HotJassModel.operating_point()` over the same
  11-point D:T scan as `docs/dante_dt_split_neutron_yield.py`, with
  **`pn.state.execute(callback)`** used for every widget update issued FROM
  that thread -- documented by Panel as the thread-safe way to touch Bokeh
  models outside the server's own event-loop thread; a direct `.value = `
  assignment from the worker would be a race. Confirmed working across 3
  screenshots of the same run: idle (button enabled, bar empty, "Idle."),
  mid-run (button disabled, spinner visible, bar ~4/11 full, status reading
  "Step 4/11: D=3.0 MW, T=7.0 MW"), and done (bar full, spinner gone,
  button re-enabled, status reading the actual computed neutron-yield range
  across all 11 points -- 1.88e+17 to 9.06e+17 n/s, matching the earlier
  standalone script's own orbit-loss-ON numbers exactly, confirming this
  wasn't a fake/decorative progress bar but a real solve). The 0.25s sleep
  per step is a SYNTHETIC delay purely so the bar's animation is observable
  across screenshots -- the real solve is too fast (<10ms/point) to need
  one; documented in the code so it's never mistaken for a real timing
  measurement.

### Fullscreen-by-default AND resizable-by-drag, at the same time

Requested as a further follow-up: make the main dialog default to filling
the screen, or let the user resize it by dragging. Turned out to want both
together, which surfaced a genuine CSS cascade conflict before landing on
the fix -- confirmed at each step via `getComputedStyle`/inline-style
inspection, not by eyeballing the screenshot alone:

- **First attempt (failed): `Modal(sizing_mode="stretch_both")` alone.**
  Expected it to fill the viewport; it didn't -- `.dialog-content` sizes to
  its CHILDREN's natural width/height instead, because its parent
  (`.dialog-container`) is a flex box and `.dialog-content` has
  `margin: auto` (Modal's own built-in centering rule) -- a flex item with
  `margin: auto` shrink-wraps its content rather than stretching, even when
  told to. Confirmed via `getComputedStyle`: the box came out at 878x849px
  on a 1400x1000 viewport, essentially unchanged from its previous
  fixed-pixel size.
- **What `sizing_mode="stretch_both"` DOES do, confirmed useful**: it stops
  Bokeh from writing its own inline pixel `width`/`height` onto
  `.dialog-content` (it only sets small inline `min-width`/`min-height`
  instead). That turned out to be the missing piece for the next step.
- **The fix: explicit `width: 90vw; height: 93vh` in the injected
  stylesheet, WITHOUT `!important`, combined with `sizing_mode=
  "stretch_both"` on the Python side.** With no competing inline
  width/height left (per the point above), a plain external rule is free
  to apply -- confirmed: the box actually rendered at ~1243x847px on the
  1400x1000 test viewport, i.e. genuinely near-fullscreen.
- **Why NOT `!important` on that size rule -- this is the part that would
  have silently broken resize**: the browser's native `resize: both` drag
  works by writing a FRESH inline `width`/`height` directly onto the
  element on every drag step. An inline style beats a plain external rule,
  which is exactly what lets the drag stick -- but an `!important` external
  rule beats ANY inline style, important or not, so it would have snapped
  the box back to 90vw/93vh on every single frame of the drag, making the
  handle appear completely unresponsive. Confirmed both ways: with
  `!important` (not shipped, caught in reasoning before writing it) it
  would have fought the drag; without it, a real corner-drag (`Input.
  dispatchMouseEvent` mousePressed -> a dozen mouseMoved steps -> mouse
  Released, from (1327,877) to (900,600)) produced a box that actually
  shrank to the dragged size AND stayed there -- confirmed by reading the
  post-drag inline style back: `width: 833px; height: 572px` written by
  the browser itself, now correctly outranking the vw/vh rule.
  A small first-pass overflow (46px short vertically, needing an
  internal scroll to reach the footer at 88vh) was found by comparing
  `scrollHeight` to `clientHeight` and fixed by bumping to 93vh -- a
  reminder that a vh/vw guess still needs the same "check scrollHeight vs
  clientHeight" verification as any other fixed-size container in this
  file.
- **Known limitation, not fixed (yet)**: the dialog's own children
  (`controls` at a fixed 260px, `content_area` at a fixed 560px, etc.)
  don't reflow to use the extra width the fullscreen default provides --
  confirmed by screenshot, there's a large blank area to the right at the
  default size. Shrinking the window via drag correctly reveals horizontal
  +vertical scrollbars for that same fixed-size content instead of
  clipping it. Making the inner layout actually responsive (e.g.
  `sizing_mode="stretch_width"` on `right_col`/`content_area` and letting
  the Matplotlib panes resize) is a follow-up, not attempted here.
- The **child `sub_modal` deliberately keeps its old fixed-size CSS**
  (`MODAL_CSS`, not `MAIN_MODAL_CSS`) -- a resize handle on a small
  "Advanced settings" popup would be pointless, and this also demonstrates
  the two dialogs can validly use different sizing strategies side by side.

### Two regressions from the fullscreen/resize change, both fixed

Making the main dialog resizable (previous section) introduced two real
problems, both reported after actually shrinking the window and opening
the FloatPanel again -- fixed as follows:

- **Buttons were the first thing clipped when the dialog was dragged
  smaller.** OK/Cancel/Exit lived in a `footer` Row at the very bottom of
  the dialog's content, which is exactly what a bottom-right corner-drag
  shrinks away first -- confirmed by dragging the handle and watching them
  scroll out of reach before anything else did. Fix: moved EVERY clickable
  action (OK/Cancel/Exit, Open sub-dialog, Show live notes, Run D:T scan)
  into one `action_bar` directly under the title bar, ahead of the
  Beam-controls Card and the View content area. Confirmed by shrinking the
  dialog to roughly a third of its default size: every button stayed
  visible and clickable; only the controls/plot area (which already had
  its own internal scrollbar) got visually squeezed.
- **The non-modal FloatPanel appeared dimmed/almost invisible whenever the
  Modal was open**, even though it was supposed to render on top of it.
  Root cause, confirmed by inspecting the live DOM rather than guessing:
  jsPanel (FloatPanel's backing library) self-assigns every panel's
  z-index from its own global auto-incrementing counter starting at 100
  (`jsPanel.ziBase`, in `jspanel4@4.12.0/dist/jspanel.js`) -- a
  per-instance `config={"zIndex": ...}` passed to `pn.layout.FloatPanel`
  is silently ignored (confirmed: the live `.jsPanel` element's inline
  style still read `100` after passing that config). That leaves it far
  below `pn.Modal`'s own `.dialog-overlay`/`.dialog-content`
  (z-index 100001/100002), so an open Modal's dark scrim painted on top of
  it. Fix: `pn.extension(..., raw_css=[".jsPanel { z-index: 100100
  !important; }"])`. This works specifically because jsPanel's
  `.jsPanel` div is a plain element in the MAIN document (confirmed: a
  direct child of `<body>`, not inside any shadow root) -- unlike Modal's
  own internals, `raw_css` (which only reaches the main document, per the
  comment already in this file from the earlier CSS-shadow-root findings)
  can actually reach it. `!important` is deliberately used here, unlike
  `MAIN_MODAL_CSS`'s width/height rule -- there's no later legitimate
  native resize/drag on the live-notes FloatPanel to fight, so nothing is
  lost by permanently pinning it above the modal. Confirmed fixed by
  reading `getComputedStyle(...).zIndex` (100 inline, 100100 computed) and
  by screenshot: the notes panel's text and background are now fully
  bright on top of the dimmed modal, and clicking a radio button in the
  still-open parent dialog while the notes panel is showing still works
  (both the radio's own highlight and the geometry plot updated).

## GUI_design_next_steps.txt, implemented and verified

Every item from that file's priority list, in order, each confirmed by
actually clicking it (CDP) and checking the result (screenshot and/or
`getComputedStyle`/DOM query) -- not assumed from reading the code back.

- **Typed, validated input.** A plain `TextInput` (central density), not a
  `FloatInput`/spinner -- a spinner auto-clamps to its bounds, which never
  lets an invalid value exist to show an error for. Validated by hand on
  every value-commit: non-numeric or out-of-[1,20] input gets a red border
  + red background (`stylesheets=[ERROR_INPUT_CSS]`, injected into the
  widget's own shadow root the same way `RADIO_CSS` already does) and an
  inline red message. Confirmed via screenshot after backspacing the
  default out and typing "abc". Has a REAL consequence, not just cosmetic:
  clicking "Run D:T scan..." with the field invalid opens the error dialog
  instead of running anything (confirmed: screenshot shows the exact typed
  value quoted back in the error text).
- **Keyboard shortcuts, and the bug that made them look completely dead at
  first.** Enter -> the topmost dialog's default action, Escape -> its
  dismiss action, via one `document`-level `keydown` listener (keyboard
  events are "composed" -- they cross shadow-DOM boundaries by spec).
  First attempt did nothing at all, for either key, dispatched via CDP
  Input events OR a raw `document.dispatchEvent(new KeyboardEvent(...))`
  from Runtime.evaluate (ruling out "CDP's synthetic input isn't a real
  event" as the cause). Root cause, found by manually dumping container/
  button counts over CDP rather than guessing: `container.
  querySelectorAll('button')` never finds anything, because each Button
  widget inside the dialog is its OWN custom element with its OWN shadow
  root, and plain `querySelectorAll` never crosses a shadow boundary --
  confirmed by re-running the exact same lookup with a second, nested
  shadow-root walk starting from the container, which immediately found
  the buttons. (Separately confirmed, so this bug wasn't from suspecting
  the wrong thing: a `pn.pane.HTML`'s embedded `<script>` DOES execute --
  built an isolated one-widget test app, checked `window.__marker_ran` was
  set. Plain-`innerHTML`-scripts-don't-run was the first, wrong, suspect.)
  "Topmost" is decided by checking each `.dialog-container`'s own
  `getComputedStyle(...).display` (`"flex"` open, `"none"` closed) --
  Modal hides via a CSS class, never removes the DOM (same finding as the
  FloatPanel `status="closed"` latch earlier in this file), so DOM
  presence alone can't tell open from closed. Confirmed working end to
  end: Enter on a fresh dialog applied the settings and closed it (toast
  + backdrop status both updated); Escape dismissed an open error dialog
  and correctly left the invalid field's red state intact underneath.
- **`pn.Accordion`** replacing the flat Beam-controls `Card`, three
  sections grouped by purpose (direction / geometry / plasma & display).
  Confirmed it renders and expands/collapses correctly inside a resizable
  `pn.Modal` body, including with more than one section open at once (the
  default `pn.Accordion` behaviour, not something disabled here).
- **Toast notifications + a dedicated error dialog.** `pn.state.
  notifications` (needs `pn.extension(..., notifications=True)`) fires a
  green "Applied."/blue "Cancelled." toast alongside the existing backdrop
  status line on OK/Cancel -- confirmed by screenshot showing both the
  toast (bottom-right corner) and the updated backdrop text in the same
  frame. The error dialog reuses the exact `pn.Modal` machinery as
  `sub_modal`, just with a red title bar and content set fresh per call
  (`_show_error(message)`) -- named its button "Dismiss", not "OK": with
  the error dialog and the main dialog's own OK both potentially "visible"
  (open) at once, the keyboard-shortcut lookup by button TEXT needs the
  two to be distinguishable, which "OK"/"OK" isn't.
- **Window chrome: minimize/maximize.** Three CSS variants of
  `MAIN_MODAL_CSS`'s own approach (plain, not `!important`, rules; Modal
  `sizing_mode="stretch_both"` so Bokeh doesn't emit a competing inline
  width/height), swapped by reassigning `modal.stylesheets` -- confirmed
  each state's actual `getComputedStyle` (maximized: `100vw`/`100vh`,
  `resize: none`; minimized: a title-bar-only strip, `resize: none`;
  normal: back to `90vw`/`93vh`, `resize: both`), and confirmed the toggle
  survives clicking the SAME logical button twice (the one apparent
  "toggle doesn't work" case during testing was the test script clicking a
  STALE pixel coordinate -- the button visibly moves when the dialog's own
  width changes, confirmed by reading `getBoundingClientRect()` before
  fixing the test). Minimized width needed one real correction: 320px
  looked plausible but squeezed the maximize/close buttons off the visible
  strip (confirmed by screenshot) -- 460px was the first width that
  actually kept Menu + title + all 3 icon buttons on screen.
- **A second, independent `FloatPanel`** ("Show help", position
  "left-top") alongside the existing "Live notes" -- confirmed both can be
  open at once (screenshot, no overlap since they're in opposite corners)
  and that jsPanel's native click-to-front actually re-orders them:
  read each panel's own inline `zIndex` before and after clicking the
  lower one, and it jumped from below the other panel's to above it
  (100->101 while the other dropped 101->100), no extra code needed beyond
  the existing z-index-over-Modal `raw_css` fix.
- **`FloatPanel`'s own native window-chrome icons** (the ^/_/[]/X row
  jsPanel draws in its own title bar) -- present in screenshots since the
  very first FloatPanel test but never actually clicked until now. Mixed
  result, found by testing each one rather than assuming they're all fine
  together:
    - "^" ("smallify") works: collapses the panel to just its title bar,
      the icon flips to a "v", clicking again expands it back.
    - "[]" (maximize/restore) works: fills the entire viewport (confirmed
      by screenshot), and a second click restores the original floating
      size and position (confirmed via `getBoundingClientRect`, not just
      the screenshot).
    - "X" (close) works: `document.querySelectorAll(".jsPanel").length`
      went from 1 to 0 after the click.
    - "_" (minimize) is the one real bug: the panel itself moves off-screen
      correctly and jsPanel renders a small taskbar-like `.jsPanel-
      replacement` strip in its place (visually correct -- confirmed by
      screenshot), but that strip's own restore/maximize/close buttons
      **don't receive the click** -- `document.elementFromPoint()` at the
      restore button's own coordinates returns an unrelated full-page
      background `Column` div instead of the button, meaning something
      else in this page's stacking order is winning the hit-test at that
      screen position even though the strip paints on top. Confirmed this
      is specifically a click-delivery problem, not a broken API: calling
      `panel.normalize()` directly via `Runtime.evaluate` (bypassing the
      click entirely) restores it correctly, moving it from `x:-9999` back
      to its real position. Not chased further (would need real
      stacking-context/pointer-events debugging, and this app's OWN
      custom minimize on the MAIN dialog's title bar -- a plain Python
      `.visible=False` toggle, not jsPanel's built-in one -- already works
      correctly and doesn't share this bug); worth knowing before relying
      on `FloatPanel`'s built-in minimize in a real design.
- **Cancellable scan.** A plain `threading.Event`, checked once per loop
  iteration in the worker (Python threads can't be force-killed, so
  cooperative self-stopping is the only correct approach) -- confirmed by
  starting the scan, clicking "Cancel scan" partway through, and reading
  back "Cancelled at step 3/11." with the Run button re-enabled and the
  progress bar left at its partial position, not reset.
- **Multi-session isolation, re-verified for the threading pattern
  specifically** (not just assumed to carry over from `app_dashboard.py`'s
  page-level finding): opened two independent CDP tabs against the same
  server, started the scan in tab A only, screenshotted both -- tab A
  mid-scan (spinner on, "Step 3/11"), tab B still reading "Idle." with an
  empty bar. Each session really does get its own copies of every
  module-level widget/thread, confirming Panel's per-session script
  re-run model holds even with a background thread involved.
- **Save/Load settings from inside the open modal.** `FileDownload`
  (ordinary browser download) for save, `FileInput` (opens the browser's
  native file-picker) for load -- confirmed both for real, not just
  wired: intercepted the actual download via CDP
  (`Browser.setDownloadBehavior`) and read back the exact JSON written;
  supplied a file to the native picker via CDP's file-chooser interception
  (`Page.setInterceptFileChooserDialog` + `DOM.setFileInputFiles`) with a
  DIFFERENT settings file than the current state, and watched the
  dialog's own widgets (species, both directions, both tangent radii) and
  the geometry plot all update to match -- the specific thing worth
  checking here (a native OS file-picker's behaviour with a `pn.Modal`'s
  dark overlay on screen) works with no special handling needed.

## Post-ship bug: Minimize/Maximize reported broken by an actual user, found working in every automated test

Real report after handing this off: "All is working, only Minimize and
Maximize... are not." Every one of this file's own earlier CDP tests of
those two buttons had passed. Worth recording exactly why the tests missed
it and what actually was two separate, compounding bugs:

- **Bug 1, the real root cause: a Button whose entire `name=` is a single
  special Unicode glyph doesn't fire ITS OWN click at all** -- not the
  Python callback, not `js_on_click`, nothing. `min_button`/`max_button`/
  `close_x` were originally named `"–"`/`"□"`/`"✕"` (en
  dash, white square, multiplication x). Confirmed real, not a click-
  delivery artifact, by escalating through every available layer:
  `elementFromPoint` reported the same (misleading) result for both a
  working button (OK) and a broken one (Maximize), so that check was
  abandoned as unreliable here; CDP's own `DOM.getNodeForLocation` (the
  actual hit-testing API, not a JS proxy for it) correctly identified a
  genuine `<button class="bk-btn bk-btn-default">□</button>` at the
  click coordinates; and calling `.click()` directly on that exact
  resolved DOM node, bypassing synthetic mouse coordinates entirely,
  STILL did nothing -- no server log activity, no JS marker firing.
  Renaming the same three buttons to plain ASCII ("Min"/"Max"/"X") with
  NO other change made every one of them work immediately, confirmed the
  same way (`getComputedStyle` before/after). Not fully root-caused
  beyond that correlation -- `"☰ Menu"` on the File `MenuButton`,
  which pairs a special character WITH other text, worked fine throughout,
  consistent with the bug being specific to a label that is ONLY a special
  character. **Practical lesson: verify a real click on any icon-only
  button, in a real browser, before trusting it -- a visually-correct
  Unicode glyph is not evidence of a functionally-correct button.**
- **Why this file's own earlier tests never caught it**: every earlier
  click used coordinates freshly computed via `getBoundingClientRect()`
  in a brand-new CDP session each time -- which happened to land
  correctly on the (silently broken) buttons regardless, so the tests
  measured "did the size change" and got a true-looking answer from
  whatever ELSE was going on, or were run before this specific regression
  was introduced. This bug needed an outside report to surface precisely
  because the automated tests were checking outcomes, not confirming the
  click delivery mechanism ITSELF was sound for each individual button --
  a gap worth remembering for future dialog work: a passing outcome-based
  test is not proof a specific control's click handler is wired at all.
- **Bug 2, found and partly fixed while chasing Bug 1, then confirmed
  still necessary on its own**: dragging the resize handle first (a
  legitimate, independently-working feature) leaves a real inline
  `width`/`height` on `.dialog-content` that outranks even an
  `!important` Maximize/Minimize CSS rule -- confirmed by reproducing it
  (drag-resize, then click Maximize with the ASCII-label fix already in
  place, and reading `getComputedStyle` show no change at all), then
  confirmed the fix (a small `js_on_click` on both buttons that clears
  `style.removeProperty('width'/'height')` on the MAIN dialog's
  `.dialog-content` specifically -- identified by its own title text via
  the same nested-shadow-root walk used elsewhere in this file, so it
  doesn't also strip `sub_modal`'s or `error_modal`'s intentionally fixed
  inline sizing if either happens to be open at the same time). The
  `!important` version alone, tried first, was NOT sufficient -- this
  browser's CSS-`resize`-driven manual size apparently isn't beaten by
  `!important` the way an ordinary inline style would be, confirmed by
  testing it in isolation before adding the JS-based fix.

## Another real user report: the Accordion visibly overlapping "View:"

Reported with a screenshot: the Beam-controls Accordion's right edge (and
its drop shadow) visibly encroached into the "View:" label of the column
next to it. Took TWO fixes, layered on top of each other, to actually
close -- worth recording as a pair, including the first one that looked
right in a crop but turned out to only be half the story once actually
measured against a second screenshot report of the SAME symptom still
there.

- **Fix 1 (necessary, not sufficient): `CARD_STYLE`'s own box-sizing.**
  `CARD_STYLE` (used for the Accordion) sets `padding: 6px` and
  `border: 1px solid ...`, and the Accordion is given an explicit
  `width=260`. Under the CSS default (`box-sizing: content-box`), padding
  and border are added ON TOP OF a declared width -- so the Accordion's
  own OUTER wrapper actually rendered at ~274px, 14px wider than the
  260px the body `Row`'s flex layout allocated for it. Fixed by adding
  `"box-sizing": "border-box"` to `CARD_STYLE`. Confirmed via
  `getBoundingClientRect` that the outer wrapper (a `bk-Column` matching
  CARD_STYLE's white background/border) now measures exactly 260px --
  but the user's follow-up screenshot showed the SAME overlap still
  there, which is what caught fix 1 being incomplete rather than wrong.
- **Fix 2 (the actual remaining cause): `pn.Accordion` auto-wraps EACH
  section in its own separate inner Card that fix 1 never touched.**
  `pn.Accordion(("title", content), ...)` doesn't just apply `styles=`
  to one outer box -- each `(title, content)` tuple gets wrapped in its
  OWN internal Card (class `"accordion"`), and THAT inner Card had its
  own copy of the same content-box bug, independently of the outer
  wrapper fix 1 already fixed. Confirmed by walking up from the "Beam
  direction" text node: the outer wrapper measured exactly 260px/right
  edge at x=345 (fix 1 working as intended), but the INNER per-section
  Card measured right edge at x=357 -- 12px further right, landing
  exactly on "View:"'s own left edge (also x=357), a dead touch with zero
  clearance. There is no Python-level handle for this inner Card (it
  isn't one of the tuples passed to `pn.Accordion`), so it needed its own
  `stylesheets=` on the Accordion itself (confirmed the header buttons
  and inner per-section cards share one shadow root, so a rule added
  there reaches both). box-sizing alone wasn't enough here either, for a
  second reason: the inner Card also carries its own `min-width: 260px`
  (confirmed via `getComputedStyle` -- `flexShrink:0` combined with that
  min-width was clamping it back to 260px even after `width: 100%
  !important` was added), so the working rule needed THREE properties
  together: `box-sizing: border-box`, `width: 100%`, AND `min-width: 0`,
  all `!important`. With all three, the inner card measures 246px, right
  edge at x=343 -- inside the outer wrapper's own 345px edge, with a
  real ~14px gap before "View:" starts. Confirmed by screenshot AND by
  the coordinate math, not just one or the other, given fix 1 alone had
  already looked "confirmed by screenshot" once and been wrong.
- General lesson for this file, sharpened by getting it wrong once:
  (a) any element combining an explicit `width=`/`height=` with
  `padding`/`border` in its own `styles=` needs `box-sizing: border-box`,
  same as before; but (b) a composite widget like `pn.Accordion` that
  auto-generates internal wrapper elements per section may need the SAME
  fix applied AGAIN via `stylesheets=`, since `styles=` on the outer
  widget only reaches the outer box, not children Panel builds internally
  and gives no Python handle for; and (c) when overriding a flex child's
  size, check `min-width`/`min-max` and `flex-shrink` too, not just
  `width` -- a `!important` width can still be clamped by a competing
  min-width. And, procedurally: re-verify a fix against a fresh screenshot
  from the same angle the bug was reported at, rather than trusting a
  plausible-looking crop -- that's specifically what caught fix 1 being
  incomplete here.

## Direct user request: I_p arrow on the magnetic axis, animated during a scan

Requested verbatim: "show the plasma current arrow along the plasma axis
(now it is at the plasma edge). And, if that possible, make it run along
this axis, like a real plasma current, during the time the progress bar
is running." Two parts, both implemented in `render_geometry()` and the
D:T-scan machinery in `app_dialog.py`.

- **Part 1 -- move the arrow.** The arrow previously sat on the plasma
  EDGE circle (`R0 + a`) at two fixed angles. Moved it onto the magnetic
  AXIS circle (`R0`, the dashed one) and parameterized its angular
  position as `ip_phase` (rad), defaulting to `0.4` -- the same resting
  angle used everywhere the arrow is static. The `$I_p$` label stays at a
  fixed spot near the axis (`R0 * 1.12`, y=0) rather than chasing the
  arrow around, since a moving label would be harder to read and real
  machine diagrams label `I_p` once, not per-instant. Confirmed with a
  zoomed screenshot crop: the arrow sits directly on the dashed circle,
  not the outer solid one.
- **Part 2 -- animate it while a scan runs.** A dedicated
  `pn.state.add_periodic_callback` (120 ms tick, `IP_ANIMATION_STEP_RAD =
  0.35` per tick) advances `ip_state["angle"]` and redraws
  `geometry_pane` (and `content_area` too, if Multi-plot happens to be
  the active view). Deliberately a separate ticker from the scan's own
  11 per-step updates -- 11 discrete jumps every ~1s would look like a
  slow strobe, not a flowing current. Started in `_on_run_scan` right
  before the worker thread launches, stopped in `_done()` (which runs
  for both a normal finish and a cancellation, so one stop call covers
  both without duplicating it in `_on_stop_scan`). `_stop_ip_animation()`
  also resets `ip_state["angle"]` back to `0.4` and redraws, so the arrow
  visibly returns to its resting position rather than freezing wherever
  it happened to be.
- **Verification.** Static idle screenshot confirmed the arrow on the
  dashed axis circle. Clicked "Run D:T scan..." via CDP and polled the
  status text ("Step N/11: ...") once per second, capturing a screenshot
  at each poll: the arrow visibly advanced counter-clockwise around the
  axis circle between frames (confirmed by comparing zoomed crops at
  steps 2/11, 3/11, 5/11, 7/11, 9/11), i.e. it moves continuously with
  the scan in progress rather than jumping once and stopping. After the
  status text read "Done", a follow-up screenshot showed the arrow back
  at the exact same resting position as the pre-scan idle screenshot --
  confirming `_stop_ip_animation()`'s reset runs correctly on the normal
  completion path (the cancellation path shares the same `_done()` call
  and was not separately re-tested here, since both routes call the
  identical stop function).
