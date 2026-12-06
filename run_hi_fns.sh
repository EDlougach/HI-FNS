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
  python3 -E -s -m venv "$VENV_DIR"
fi

# Resolve a user-supplied relative checkout before changing directories.
if [ -z "${BEAMPLASMA_DIR:-}" ] && [ -f "$SCRIPT_DIR/../BeamPlasma/pyproject.toml" ] \
  && [ -f "$SCRIPT_DIR/../BeamPlasma/beamplasma/__init__.py" ]; then
  BEAMPLASMA_DIR="$SCRIPT_DIR/../BeamPlasma"
fi
if [ -n "${BEAMPLASMA_DIR:-}" ]; then
  if [ ! -f "$BEAMPLASMA_DIR/pyproject.toml" ] || [ ! -f "$BEAMPLASMA_DIR/beamplasma/__init__.py" ]; then
    printf 'BeamPlasma checkout not found at %s\n' "$BEAMPLASMA_DIR" >&2
    exit 1
  fi
  BEAMPLASMA_DIR="$(cd -- "$BEAMPLASMA_DIR" && pwd)"
fi

cd "$SCRIPT_DIR"
PYTHON="$VENV_DIR/bin/python"
"$PYTHON" -E -s -m pip install --upgrade pip >/dev/null 2>&1 || true
if [ -n "${BEAMPLASMA_DIR:-}" ]; then
  "$PYTHON" -E -s -m pip install -r requirements-common.txt -e "$BEAMPLASMA_DIR"
else
  "$PYTHON" -E -s -m pip install -r requirements.txt
fi

exec "$PYTHON" -E -s hi_fns_app.py
