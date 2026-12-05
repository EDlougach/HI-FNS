#!/usr/bin/env bash
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENV_DIR="$SCRIPT_DIR/.venv"

if [ -z "${DISPLAY:-}" ] && [ -z "${WAYLAND_DISPLAY:-}" ]; then
  echo "HI-FNS requires a graphical desktop session."
  echo "Please run this from a local desktop environment or a GUI-enabled SSH session."
  exit 1
fi

if [ ! -d "$VENV_DIR" ]; then
  python3 -m venv "$VENV_DIR"
fi

source "$VENV_DIR/bin/activate"

python -m pip install --upgrade pip >/dev/null 2>&1 || true
python -m pip install -r "$SCRIPT_DIR/requirements.txt"

# Use the sibling development checkout while Track is ahead of the published pin.
BEAMPLASMA_CHECKOUT="$SCRIPT_DIR/../BeamPlasma"
if [ -f "$BEAMPLASMA_CHECKOUT/beamplasma/tracking.py" ] &&
    ! python -c 'from importlib.util import find_spec; raise SystemExit(find_spec("beamplasma.tracking") is None)'; then
    export PYTHONPATH="$BEAMPLASMA_CHECKOUT${PYTHONPATH:+:$PYTHONPATH}"
fi

python "$SCRIPT_DIR/hi_fns_app.py"
