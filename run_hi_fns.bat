@echo off
setlocal
if defined BEAMPLASMA_DIR for %%I in ("%BEAMPLASMA_DIR%") do set "BEAMPLASMA_DIR=%%~fI"
cd /d "%~dp0"

if not exist ".venv\Scripts\python.exe" (
    echo Creating Windows virtual environment...
    py -E -s -m venv .venv
    if errorlevel 1 (
        echo Could not create the virtual environment. Install Python 3 and ensure the py launcher is available.
        exit /b 1
    )
)

if not defined BEAMPLASMA_DIR (
    if exist "..\BeamPlasma\pyproject.toml" if exist "..\BeamPlasma\beamplasma\__init__.py" (
        set "BEAMPLASMA_DIR=%~dp0..\BeamPlasma"
    )
)
if defined BEAMPLASMA_DIR (
    if not exist "%BEAMPLASMA_DIR%\pyproject.toml" goto invalid_beamplasma
    if not exist "%BEAMPLASMA_DIR%\beamplasma\__init__.py" goto invalid_beamplasma
)

set "PYTHON=.venv\Scripts\python.exe"
"%PYTHON%" -E -s -m pip install --upgrade pip
if defined BEAMPLASMA_DIR (
    "%PYTHON%" -E -s -m pip install -r requirements-common.txt -e "%BEAMPLASMA_DIR%"
) else (
    "%PYTHON%" -E -s -m pip install -r requirements.txt
)
if errorlevel 1 exit /b 1
"%PYTHON%" -E -s hi_fns_app.py
exit /b %errorlevel%

:invalid_beamplasma
echo BeamPlasma checkout not found at "%BEAMPLASMA_DIR%" 1>&2
exit /b 1
