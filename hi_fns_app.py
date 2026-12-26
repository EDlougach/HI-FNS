"""HI-FNS desktop GUI -- v1 layout (sidebar inputs + tabbed results + run modes).

Same 0-D physics as before (hotjass_core / hotjass.solve); the interface is
reorganised per docs/HI-Jass-GUI.pdf section 8: a collapsible input rail on the
left, a run-mode toggle (Operating point / Scan), and a tabbed results area on
the right that surfaces quantities the solver already computes (power balance,
fast-ion f(E), assumptions/validity) alongside the legacy density scans.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import dataclasses
import json
import math
import os
import queue
import subprocess
import threading
import textwrap
import traceback
import webbrowser
from datetime import datetime
from functools import cached_property
from pathlib import Path
from tkinter import filedialog, messagebox
from types import SimpleNamespace

import customtkinter as ctk
import matplotlib
import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure
from matplotlib.patches import Polygon
from matplotlib.sankey import Sankey
from PIL import Image

from beamplasma import MillerBoundary, MillerEquilibrium
from operating_point_model import operating_point_model
from rotation_extensions import BalanceExtensions
from rotation_kinetic import KineticRotationSettings
from kinetic_distribution import distribution_slice
from kinetic_balance import radial_force_balance
from operating_point_rotation import (MomentumBalanceSettings, rotation_radius, rotation_velocity,
                                      NativeRotationSettings, cumulative_torque, manual_rotation_profile, project_velocity,
                                      solve_combined_rotation,
                                      solve_operating_point_rotation, solve_parra_rotation,
                                      toroidal_mach)
from ion_track_view import IonTrackView
from beam_feedback import fit_request, solve_feedback_model
from beam_feedback_view import BeamFeedbackView
from hotjass import physics
from hotjass_core import HotJassModel
from hotjass_results import from_hotjass, thermal_fit_applicability
from nbi_out_export import export_nbi_out
from first_wall import FW_GAP_OVER_A, wall_neutron_profile
from fast_ion_moments import FastIonMomentSettings, bin_fast_ion_spectrum, calculate_fast_ion_moments
from particle_balance import ParticleBalanceSettings, calculate_particle_balance
from scientific_results_export import export_scientific_result
from scientific_results_view import ScientificResultsView
from hot_jass_config import (SCAN_BOUNDS, convert_hot_jass_config,
                             export_hot_jass_config, is_hot_jass_config)

matplotlib.use("TkAgg")

FAST_ION_ANGLES = {
    "Birth pitch + scattering (approximate)": "birth_pitch_scattering",
    "Isotropic": "isotropic",
    "Parallel only": "parallel_only",
}
FAST_ION_DEFAULTS = FastIonMomentSettings("birth_pitch_scattering")
PARTICLE_DEFAULTS = ParticleBalanceSettings()
PARTICLE_FIELDS = (
    ("Particle confinement multiplier", "confinement_multiplier", PARTICLE_DEFAULTS.confinement_multiplier),
    ("Gas-equivalent temperature [K]", "gas_temperature_K", PARTICLE_DEFAULTS.gas_temperature_K),
)

SETTINGS_PATH = Path.home() / ".hi_jass" / "settings.json"

CONFINEMENT_MODES = {
    # v1 scope: 4 choices only. Fixed allows tau_Ee != tau_Ei (manual per-
    # channel input); every scaling below is "natural" and always sets
    # tau_Ee = tau_Ei to that scaling's single computed value -- the
    # "X e / neoclassical i" hybrids and the arbitrary-A neoclassical
    # variants are deliberately not offered here for now (memory note
    # "confinement-scaling-p-loss-definition" territory: the neoclassical
    # ion channel is a separate, still-open piece of the picture).
    "Fixed tauE (input)": ("fixed", "fixed"),
    "Kaye NSTX L-mode": ("kaye_nstx_lmode", "kaye_nstx_lmode"),
    "Kaye NSTX H-mode": ("kaye_nstx_hmode", "kaye_nstx_hmode"),
    "IPB98(y,2) ELMy H-mode": ("iter98y2", "iter98y2"),
}

DEFAULT_EQUILIBRIUM = "Reduced 0.5D"
EQUILIBRIUM_MODELS = {
    DEFAULT_EQUILIBRIUM: "reduced_0.5D",
    "Analytical Miller": "analytical_miller",
    "Calculated 2D": "calculated_2d",
}

ORBIT_MODELS = {
    "Large-aspect (q* rho_Li)": "large_aspect",
    "ST orbits - mean-shift (arbitrary A)": "st_meanshift",
    "ST orbits - pitch-resolved": "st_pitch",
    "ST orbits - P_phi orbit boundary": "st_pphi",
}
CX_MODELS = {
    "Manual fraction": "manual_fraction",
    "Manual n0/ne": "manual_n0",
    "Penetration (n0_LCFS/ne)": "penetration",
}
CX_MODELS_INV = {v: k for k, v in CX_MODELS.items()}
ROTATION_MODELS = {
    "Off": "off",
    "Manual v_phi": "manual",
    "1D Momentum balance (τφ)": "balance_1d_tau",
    "1D Momentum balance (χφ)": "balance_1d_chi",
    "Kinetic (Sorokina)": "kinetic",
    "Momentum balance": "momentum_balance",
    "Native 1D": "native_1d",
    "Parra intrinsic": "parra_intrinsic",
    "Native 1D + Parra": "native_1d_parra",
}
KINETIC_GEOMETRIES = {"Circular reference": "circular", "Shaped · fixed q": "fixed_q",
                      "Shaped · fixed Ip": "fixed_current", "Mapped · q₀ + Ip": "mapped_current"}


def _interior_field(text):
    if not text.strip():
        return ()
    try:
        values = tuple(float(v) for v in text.split(","))
        return KineticRotationSettings(0., er_interior_V_m=values).er_interior_V_m
    except ValueError as exc:
        raise ValueError("Enter finite interior Eᵣ values in V/m separated by commas.") from exc


GEOMETRY_LABELS = {code: label for label, code in KINETIC_GEOMETRIES.items()}
KINETIC_SOURCES = {
    "Analytic (Section 5)": "analytic",
    "Uniform at axis values": "uniform",
    "Fuel density only": "density",
    "Ion temperature only": "temperature",
    "Fuel density + Ti": "profiles",
}
KINETIC_LABELS = {code: label for label, code in KINETIC_SOURCES.items()}
BALANCE_MODES = ("balance_1d_tau", "balance_1d_chi")
ROTATION_DEFAULTS = NativeRotationSettings()
ROTATION_FIELDS = (
    ("Momentum diffusivity [m²/s]", "diffusivity_m2_s", ROTATION_DEFAULTS.diffusivity_m2_s),
    ("Momentum pinch [m/s]", "pinch_m_s", ROTATION_DEFAULTS.pinch_m_s),
    ("Edge rotation [rad/s]", "edge_omega_rad_s", ROTATION_DEFAULTS.edge_omega_rad_s),
    ("Edge Eᵣ [V/m] (+ outward)", "edge_er_V_m", ""),
    ("Poloidal velocity [m/s]", "poloidal_velocity_m_s", ROTATION_DEFAULTS.poloidal_velocity_m_s),
)
MOMENTUM_FIELDS = (
    ("Edge / core χφ", "chi_edge_over_core"),
    ("Inward pinch λ", "pinch_multiplier"),
    ("Pinch peak ρ", "pinch_peak_rho"),
    ("Slip length [m]", "slip_length_m"),
    ("Thermal CX torque [N·m]", "cx_braking_Nm"),
    ("CX edge drag [1/s]", "cx_edge_rate_s"),
    ("CX depth [m]", "cx_depth_m"),
    ("Gas depth [m]", "gas_depth_m"),
    ("Pellet share [0–1]", "pellet_fraction"),
    ("Recycling [0–1)", "recycling"),
    ("Return depth [m]", "return_depth_m"),
    ("Layer share [0–1]", "layer_fraction"),
    ("Exit depth [m]", "layer_depth_m"),
)
MOMENTUM_DEFAULTS = {key: getattr(BalanceExtensions(), key) for _, key in MOMENTUM_FIELDS}


def _active_transport(entries, convection):
    def nonzero(key):
        try:
            return float(entries["momentum." + key].get()) != 0
        except ValueError:
            return False

    active = {"chi_edge_over_core", "pinch_multiplier", "slip_length_m", "cx_braking_Nm", "cx_edge_rate_s"}
    if nonzero("pinch_multiplier"):
        active.add("pinch_peak_rho")
    if nonzero("cx_braking_Nm") or nonzero("cx_edge_rate_s"):
        active.add("cx_depth_m")
    if convection:
        active.update(("gas_depth_m", "pellet_fraction", "recycling", "layer_fraction"))
        if nonzero("recycling"):
            active.add("return_depth_m")
        if nonzero("layer_fraction"):
            active.add("layer_depth_m")
    return active


def _transport_settings(entries, convection, *, allow_unset=False):
    active = _active_transport(entries, convection)
    values = {}
    for label, key in MOMENTUM_FIELDS:
        if key in active:
            raw = entries["momentum." + key].get().strip()
            if not raw and allow_unset:
                continue
            try:
                values[key] = float(raw)
            except ValueError as exc:
                raise ValueError(f"{label} requires a number.") from exc
    return BalanceExtensions(particle_convection=convection, **values)


SHINE_LABEL_TO_MODEL = {
    "Riviere": "riviere", "Janev": "janev_suzuki", "Suzuki": "suzuki", "Manual": "manual",
}
SHINE_MODEL_TO_LABEL = {v: k for k, v in SHINE_LABEL_TO_MODEL.items()}
BEAM_SHARE_FIELDS = (("E power [%]", "frac_full"), ("E/2 power [%]", "frac_half"),
                     ("E/3 power [%]", "frac_third"))
DEFAULT_BEAM_ENERGY_FRACTIONS = (1.0, 0.0, 0.0)

# Accessibility: an "Aa" button cycles through these UI-scale presets,
# rescaling both CustomTkinter widgets (labels/entries/buttons -- the
# built-in ctk.set_widget_scaling mechanism) and matplotlib plot text
# (which doesn't follow ctk scaling on its own, so font.size is scaled by
# the same factor and the visible tabs are re-rendered on each change).
UI_SCALES = [1.0, 1.15, 1.3, 1.5]
_BASE_MPL_FONT_SIZE = matplotlib.rcParams["font.size"]


def _scholar(query: str) -> str:
    """A Google Scholar search URL for a citation string -- used instead of
    hand-typed DOIs so every link resolves to the real paper (top hit) and
    nothing here is a fabricated identifier."""
    import urllib.parse
    return "https://scholar.google.com/scholar?q=" + urllib.parse.quote(query)


# key -> (citation, url).  Grouped/filtered by active model in _render_references.
REFERENCES = {
    "rotation_sorokina": ("Sorokina & Ilgisonis, Plasma Phys. Rep. 38 (2012) 279–289 · collisionless relaxation",
                          "https://doi.org/10.1134/S1063780X12040071"),
    "rotation_parra": ("Parra et al., Phys. Rev. Lett. 108 (2012) 095001 · hollow intrinsic rotation scaling",
                       "https://arxiv.org/abs/1108.6106"),
    "rotation_native": ("HI-FNS Native 1D rotation solver and numerical verification",
                        (Path(__file__).resolve().parent / "docs/rotation/README.md").as_uri()),
    "rotation_desktop": ("HI-FNS operating-point rotation models and source assumptions",
                         (Path(__file__).resolve().parent / "docs/USER_GUIDE.md").as_uri()),
    # --- beam stopping / deposition ---
    "riviere": ("Rivière, Nucl. Fusion 11 (1971) 363 - attenuation of fast neutral hydrogen beams",
                _scholar("Riviere 1971 Nuclear Fusion 11 363 penetration neutral beam")),
    "janev_suzuki": ("Janev, Boley & Post, Nucl. Fusion 29 (1989) 2125 - beam stopping cross-sections",
                     _scholar("Janev Boley Post 1989 Nuclear Fusion 29 2125 beam stopping")),
    "suzuki": ("Suzuki et al., Plasma Phys. Control. Fusion 40 (1998) 2097 - beam-stopping fit incl. excited states",
               _scholar("Suzuki 1998 Plasma Physics Controlled Fusion beam stopping")),
    # --- confinement scalings ---
    "iter98y2": ("ITER Physics Basis, Ch. 2, Nucl. Fusion 39 (1999) 2175 - IPB98(y,2) ELMy H-mode scaling",
                 _scholar("ITER Physics Basis 1999 Nuclear Fusion 39 2175 confinement IPB98(y,2)")),
    "kaye_nstx": ("Kaye et al., Nucl. Fusion 46 (2006) 848 - NSTX energy confinement scaling (H- and L-mode)",
                  _scholar("Kaye 2006 Nuclear Fusion 46 848 NSTX confinement scaling")),
    "neoclassical_ch": ("Chang & Hinton, Phys. Fluids 25 (1982) 1493 - neoclassical ion thermal transport",
                        _scholar("Chang Hinton 1982 Physics of Fluids 25 1493 neoclassical")),
    "helander_arbA": ("Helander, Phys. Plasmas 7 (2000) 3999 - neoclassical transport, arbitrary aspect ratio & collisionality",
                      _scholar("Helander 2000 Physics of Plasmas 3999 neoclassical arbitrary aspect ratio")),
    "helander_sigmar": ("Helander & Sigmar, Collisional Transport in Magnetized Plasmas (CUP, 2002)",
                        _scholar("Helander Sigmar Collisional Transport in Magnetized Plasmas")),
    "linliu_miller": ("Lin-Liu & Miller, Phys. Plasmas 2 (1995) 1666 - trapped-particle fraction at arbitrary A",
                      _scholar("Lin-Liu Miller 1995 Physics of Plasmas 2 1666 trapped particle fraction")),
    "hinton_wiley": ("Hinton, Wiley, Düchs, Furth & Rutherford, Phys. Rev. Lett. 29 (1972) 698 - finite-orbit neoclassical ion transport",
                     "https://doi.org/10.1103/PhysRevLett.29.698"),
    "satake_fow": ("Satake et al., Phys. Plasmas 9 (2002) 3946 - finite-orbit-width neoclassical transport",
                   _scholar("Satake 2002 Physics of Plasmas finite orbit width neoclassical")),
    # --- first-orbit / fast-ion losses ---
    "akers_start": ("Akers et al., Nucl. Fusion 42 (2002) 122 - NBI heating & fast-ion losses in the START spherical tokamak",
                    _scholar("Akers 2002 Nuclear Fusion 42 122 START neutral beam spherical tokamak")),
    "gwb1981": ("Goldston, White & Boozer, Phys. Rev. Lett. 47 (1981) 1004 - confinement of high-energy trapped particles",
                "https://doi.org/10.1103/PhysRevLett.47.1004"),
    "goldston_rutherford": ("Goldston & Rutherford, Introduction to Plasma Physics (IOP, 1995) - Ch. 12, guiding-centre orbits",
                            _scholar("Goldston Rutherford Introduction to Plasma Physics 1995")),
    "wesson": ("Wesson, Tokamaks (4th ed., Oxford, 2011) - Sect. 3.10 particle orbits; neoclassical estimates",
               _scholar("Wesson Tokamaks 4th edition Oxford")),
    "uckan": ("Uckan & ITER Physics Group, ITER-TN-PH-8-6 (1988) / Uckan Fusion Technol. 14 (1988) 299 - q95 engineering formula",
              _scholar("Uckan 1988 ITER q95 engineering safety factor formula")),
    # --- fusion / plasma primitives ---
    "bosch_hale": ("Bosch & Hale, Nucl. Fusion 32 (1992) 611 - improved D-T fusion reactivity & cross-section",
                   "https://doi.org/10.1088/0029-5515/32/4/I07"),
    "nrl": ("NRL Plasma Formulary (2019 rev.) - collision rates, thermal equilibration",
            "https://www.nrl.navy.mil/News-Media/Publications/nrl-plasma-formulary/"),
    "stix": ("Stix, Plasma Phys. 14 (1972) 367 - heating of toroidal plasmas by neutral injection (L_e/L_i split)",
             _scholar("Stix 1972 Plasma Physics 14 367 heating toroidal plasmas neutral injection")),
    # --- charge-exchange loss (docs/CX_model.tex) ---
    "janev_smith_1993": ("Janev & Smith, Nucl. Fusion Suppl. 4 (1993) - CX cross-section analytic form (Sec. 2.3.1)",
                         _scholar("Janev Smith 1993 Nuclear Fusion Suppl 4 atomic plasma-material interaction data")),
    "swaczyna_2024": ("Swaczyna, Bzowski & Kubiak, arXiv:2411.13174 (2024) - refit CX cross-section (Eq. A1) used here",
                      "https://arxiv.org/abs/2411.13174"),
    "freeman_jones_1974": ("Freeman & Jones, Culham CLM-R137 (1974) - analytic atomic cross-section fits",
                          _scholar("Freeman Jones 1974 CLM-R137 analytic cross sections rate coefficients")),
    "pppl1280_cx": ("PPPL-1280, Sect. 6.2.2-6.2.3 - CX loss quoted as up to 10% of injected power (Zeff=1)",
                    _scholar("PPPL-1280 neutral beam injection heating tokamak")),
}

# Active-machine geometry references (keyed by preset name). Each device
# maps to a *list* of (citation, url) rows, so a device can carry more than
# one reference (e.g. TCV: the device paper plus its NBI upgrade paper).
MACHINE_REFERENCES = {
    "PONTE": [("PONTE - internal low-aspect design point; no external publication.", "")],
    "ITER": [("ITER Physics Basis, Ch. 1, Nucl. Fusion 39 (1999) 2137 - device description & parameters",
              _scholar("ITER Physics Basis 1999 Nuclear Fusion 39 2137 overview"))],
    "JET": [("Rebut, Bickerton & Keen, Nucl. Fusion 25 (1985) 1011 - the JET project & its prospects",
             _scholar("Rebut Bickerton Keen 1985 Nuclear Fusion 25 1011 JET project")),
            ("Ciric et al., Fusion Eng. Des. 82 (2007) 610 - JET neutral beam enhancement "
             "(2 injector boxes, up to 8 PINIs each, >34 MW design)",
             _scholar("Ciric 2007 Fusion Engineering Design 82 610 JET neutral beam enhancement")),
            ("Maggi et al., Nucl. Fusion 64 (2024) 112012 - JET DTE2 T/D-T overview; "
             "independently confirms pulse #99971's 26.5 MW NBI / 4 MW ICRH (N=1 D minority, "
             "29 MHz) / 15:85 D:T / 59 MJ record used by this preset",
             _scholar("Maggi 2024 Nuclear Fusion 64 112012 JET tritium deuterium-tritium overview")),
            ("Villari et al., Fusion Eng. Des. 217 (2025) 115133 - JET D-T nuclear operations "
             "overview (DTE2/DTE3 neutron yields, 14 MeV calibration to +/-6%)",
             _scholar("Villari 2025 Fusion Engineering Design 217 115133 JET deuterium tritium nuclear operations"))],
    "ST40": [("Gryaznevich et al., Nucl. Fusion 62 (2022) 042008 - ST40 compact high-field spherical tokamak",
              _scholar("Gryaznevich 2022 Nuclear Fusion ST40 spherical tokamak"))],
    "T-15MD": [("Khvostenko et al., Fusion Eng. Des. 146 (2019) 1108 - T-15MD tokamak construction",
                _scholar("Khvostenko 2019 Fusion Engineering Design T-15MD tokamak"))],
    "TCV": [("Hofmann et al., Plasma Phys. Control. Fusion 36 (1994) B277 - the TCV tokamak",
             _scholar("Hofmann 1994 Plasma Physics Controlled Fusion TCV tokamak")),
            ("Karpushov et al., Fusion Eng. Des. 187 (2023) 113384 - TCV second high-energy "
             "NBI (NBI-2, 1.0 MW/55 keV, counter-injected vs. NBI-1's 1.3 MW/28 keV, co) upgrade",
             _scholar("Karpushov 2023 Fusion Engineering Design 187 113384 TCV second neutral beam"))],
}

REPO_URL = "https://github.com/EDlougach/HI-FNS"
_FEEDBACK_USER = "eugenia.dlougach"
_FEEDBACK_HOST = "real-nbi.com"
_LOGO_PATH = Path(__file__).resolve().parent / "assets" / "NBR_logo_color.png"


@dataclasses.dataclass
class Result:
    ok: bool
    error: str = ""
    op: object = None
    scan: dict = None
    summary: dict = None
    volume_m3: float = 0.0
    model: HotJassModel | None = None
    device: str = ""
    mode: str = "Operating point"
    original_preset: str | None = None
    particle_settings: ParticleBalanceSettings = PARTICLE_DEFAULTS
    fast_ion_settings: FastIonMomentSettings = FAST_ION_DEFAULTS
    equilibrium: str = DEFAULT_EQUILIBRIUM
    beam_feedback_fit: dict | None = None
    input_plasma: object = None
    rotation_settings: NativeRotationSettings | MomentumBalanceSettings | KineticRotationSettings | None = None
    rotation_profile: dict | None = None
    rotation_error: str = ""
    parra_rotation: bool = False

    @property
    def equilibrium_name(self):
        return "Beam feedback fit" if self.beam_feedback_fit is not None else self.equilibrium

    @cached_property
    def first_wall_profile(self):
        if self.equilibrium == DEFAULT_EQUILIBRIUM:
            return wall_neutron_profile(self.model.plasma, self.op)
        return wall_neutron_profile(self.model.plasma, self.op, equilibrium=self.model.equilibrium,
                                    volume_radius=self.model.volume_radius)

    @cached_property
    def poloidal_flux_grid(self):
        equilibrium = self.model.equilibrium
        r_min, r_max, z_min, z_max = equilibrium.boundary.bounds
        r = np.linspace(r_min, r_max, 151)
        z = np.linspace(z_min, z_max, 151)
        return r, z, np.ma.masked_invalid(equilibrium.psi(r[None, :], z[:, None]))


class ScrollFrame(ctk.CTkScrollableFrame):
    def _check_if_valid_scroll(self, widget):
        # Tk can report a Tcl widget path instead of a Python widget.
        if isinstance(widget, str):
            try:
                widget = self.nametowidget(widget)
            except KeyError:
                return False
        return super()._check_if_valid_scroll(widget)


class CollapsibleSection(ctk.CTkFrame):
    """A titled frame whose body can be folded away by clicking the header."""

    def __init__(self, master, title: str, expanded: bool = True):
        super().__init__(master, fg_color=("gray92", "gray17"))
        self.grid_columnconfigure(0, weight=1)
        self._expanded = expanded
        self._title = title
        self.header = ctk.CTkButton(
            self, text=self._label(), anchor="w", fg_color="transparent",
            text_color=("gray10", "gray90"), hover_color=("gray85", "gray25"),
            command=self.toggle,
        )
        self.header.grid(row=0, column=0, sticky="ew", padx=2, pady=(2, 0))
        self.body = ctk.CTkFrame(self, fg_color="transparent")
        self.body.grid_columnconfigure(1, weight=1)
        if self._expanded:
            self.body.grid(row=1, column=0, sticky="ew", padx=6, pady=6)

    def _label(self) -> str:
        return ("▾  " if self._expanded else "▸  ") + self._title

    def toggle(self):
        # grid_forget() (not grid_remove()) -- see the matching comment in
        # HIJassApp._set_mode: CTkBaseClass replays a widget's last grid()
        # call on every UI-scale change, and grid_remove() (unlike
        # grid_forget()) doesn't clear that memory, so a collapsed section
        # would silently re-expand the next time the zoom button is pressed.
        self._expanded = not self._expanded
        self.header.configure(text=self._label())
        if self._expanded:
            self.body.grid(row=1, column=0, sticky="ew", padx=6, pady=6)
        else:
            self.body.grid_forget()


class HIJassApp(ctk.CTk):
    # Per-device Plasma-field overrides applied by _apply_preset(). Two
    # optional keys aren't Plasma text-entry fields and are special-cased in
    # _apply_preset(): "profile_averaging" (bool) sets the profile-corrected
    # 0-D checkbox, and "confinement_mode" (a CONFINEMENT_MODES label) sets
    # the Confinement dropdown to whichever scaling actually fits the
    # device's aspect ratio -- so switching devices doesn't leave e.g. an
    # ST-fit Kaye scaling active on a conventional-aspect machine.
    #
    # All 6 devices share the same peaking defaults (density_peaking=0.1,
    # temp_peaking(_i)=1.0) -- chosen after direct comparison across presets.
    # profile_averaging itself is per-device (user-tested, not aspect-ratio
    # derived): ON for ITER/JET/T-15MD, OFF for PONTE/ST40/TCV.
    PRESET_ALIASES = {"DANTE": "PONTE"}
    PLASMA_PRESETS = {
        "PONTE": {
            "major_radius": 0.65, "minor_radius": 0.35, "elongation": 2.2,
            "triangularity": -0.40, "effective_charge": 1.5, "toroidal_field": 1.5,
            "plasma_current_MA": 1.5, "central_density": 1.33e20,
            "n_e_min": 1.0e19, "n_e_max": 1.5e20, "density_peaking": 0.28, "temp_peaking": 0.5,
            "temp_peaking_i": 1.4, "profile_averaging": True,
            "hydrogen_fraction": 0.0,
            "deuterium_fraction": 0.2, "tritium_fraction": 0.8, "tauE_e": 0.03, "tauE_i": 0.03,
            "confinement_mode": "Kaye NSTX H-mode",
        },
        "ITER": {
            "major_radius": 6.2, "minor_radius": 2.0, "elongation": 1.85,
            "triangularity": 0.33, "effective_charge": 1.7, "toroidal_field": 5.3,
            "plasma_current_MA": 15.0, "central_density": 1.0e20,
            "n_e_min": 5.0e19, "n_e_max": 1.5e20, "density_peaking": 0.1, "temp_peaking": 0.75,
            "temp_peaking_i": 0.75, "profile_averaging": True,
            "hydrogen_fraction": 0.0,
            "deuterium_fraction": 0.5, "tritium_fraction": 0.5, "tauE_e": 3.7, "tauE_i": 3.7,
            "confinement_mode": "IPB98(y,2) ELMy H-mode",
        },
        "JET": {
            "major_radius": 2.96, "minor_radius": 1.25, "elongation": 1.7,
            "triangularity": 0.32, "effective_charge": 1.5, "toroidal_field": 3.45,
            "plasma_current_MA": 4.0, "central_density": 6.0e19,
            "n_e_min": 2.0e19, "n_e_max": 1.0e20, "density_peaking": 0.1, "temp_peaking": 0.75,
            "temp_peaking_i": 0.75, "profile_averaging": True,
            "hydrogen_fraction": 0.0,
            "deuterium_fraction": 0.5, "tritium_fraction": 0.5, "tauE_e": 1.5, "tauE_i": 1.5,
            "confinement_mode": "IPB98(y,2) ELMy H-mode",
        },
        "ST40": {
            "major_radius": 0.50, "minor_radius": 0.29, "elongation": 1.7,
            "triangularity": 0.50, "effective_charge": 2.3, "toroidal_field": 1.7,
            "plasma_current_MA": 0.75, "central_density": 1.0e20,
            "n_e_min": 1.0e19, "n_e_max": 1.0e20, "density_peaking": 0.1, "temp_peaking": 0.75,
            "temp_peaking_i": 0.75, "profile_averaging": True,
            "hydrogen_fraction": 0.0,
            "deuterium_fraction": 1.0, "tritium_fraction": 0.0, "tauE_e": 0.03, "tauE_i": 0.03,
            "confinement_mode": "IPB98(y,2) ELMy H-mode",
        },
        "T-15MD": {
            "major_radius": 1.5, "minor_radius": 0.67, "elongation": 1.8,
            "triangularity": 0.3, "effective_charge": 1.5, "toroidal_field": 2.0,
            "plasma_current_MA": 2.0, "central_density": 4.8e19,
            "n_e_min": 1.0e19, "n_e_max": 1.0e20, "density_peaking": 0.1, "temp_peaking": 0.25,
            "temp_peaking_i": 0.25, "profile_averaging": True,
            "hydrogen_fraction": 1.0,
            "deuterium_fraction": 0.0, "tritium_fraction": 0.0, "tauE_e": 0.1, "tauE_i": 0.1,
            "confinement_mode": "IPB98(y,2) ELMy H-mode",
        },
        "TCV": {
            "major_radius": 0.88, "minor_radius": 0.25, "elongation": 1.8,
            "triangularity": 0.5, "effective_charge": 2.0, "toroidal_field": 1.43,
            "plasma_current_MA": 0.4, "central_density": 7.5e19,
            "n_e_min": 5.0e18, "n_e_max": 1.0e20, "density_peaking": 0.25, "temp_peaking": 0.75,
            "temp_peaking_i": 1.0, "profile_averaging": True,
            "hydrogen_fraction": 0.0,
            "deuterium_fraction": 1.0, "tritium_fraction": 0.0, "tauE_e": 0.005, "tauE_i": 0.005,
            "confinement_mode": "IPB98(y,2) ELMy H-mode",
        },
    }

    # Typical/representative heating mix for each device (approximate,
    # rounded design or common-operating-point figures, not exact specs).
    # "beams" gives (species, power_MW, energy_keV, co_current) explicitly
    # for NBI-1 and NBI-2 -- explicit rather than inferred, because how a
    # device's real injected power is split across two beamlines (species,
    # energy, and direction alike) is itself a device fact (e.g. JET and
    # ITER each split one species across two real co-current injector
    # boxes; PONTE deliberately uses two different species; TCV's two real
    # beams are deliberately counter-injected relative to each other, sec.
    # E2). T-15MD uses two hydrogen beams with three energy components each.
    # "tangency_m" maps each zero-based beam index to its HOT-JASS (R, Z)
    # in metres.
    # JET/TCV/PONTE are cross-checked against the sourced shots in
    # docs/Validation/HI-Jass_validation.md (sec. E); ITER/ST40/T-15MD are
    # not validated anywhere in this repo -- see that section's caveats.
    MACHINE_HEATING_PRESETS = {
        "PONTE": {"beams": [("D", 10.0, 120.0, True), ("T", 0.0, 180.0, False)],
                  "ecrh_MW": 2.0, "icrh_MW": 2.5,
                  "tangency_m": {0: (0.65, 0.0), 1: (0.65, 0.0)}},
        "ITER": {"beams": [("D", 16.5, 1000.0, True), ("D", 16.5, 1000.0, True)],
                 "ecrh_MW": 10.0, "icrh_MW": 10.0,
                 "tangency_m": {0: (5.3, 0.6), 1: (5.3, -0.6)}},
        "JET": {"beams": [("D", 13.25, 108.0, True), ("D", 13.25, 108.0, True)],
                "ecrh_MW": 0.0, "icrh_MW": 4.0,
                "tangency_m": {0: (2.96, 0.0), 1: (2.96, 0.0)}},
        "ST40": {"beams": [("D", 1.0, 55.0, True), ("D", 0.8, 24.0, True)],
                 "ecrh_MW": 0.0, "icrh_MW": 0.0,
                 "tangency_m": {0: (0.5, 0.0), 1: (0.5, 0.0)}},
        "T-15MD": {"beams": [("H", 4.0, 80.0, True), ("H", 4.0, 80.0, True)],
                   "energy_fractions": {0: (0.6, 0.2, 0.2), 1: (0.6, 0.2, 0.2)},
                   "ecrh_MW": 5.0, "icrh_MW": 3.0,
                   "tangency_m": {0: (1.2, 0.1), 1: (1.2, -0.1)}},
        # NBI-1: original 2015 beam (Karpushov et al. 2017), co-current.
        # NBI-2: second, high-energy beam, counter-current -- TCV's two real
        # beams are deliberately tangentially opposed for low/no net torque.
        # Power/energy/tangent radius per Karpushov et al., Fusion Eng. Des.
        # 187 (2023) 113384 (both beams share the same 0.736 m tangent
        # radius, off-axis relative to R0=0.88 m).
        "TCV": {"beams": [("D", 1.3, 28.0, True), ("D", 1.0, 55.0, False)],
                "ecrh_MW": 4.5, "icrh_MW": 0.0,
                "tangency_m": {0: (0.736, 0.0), 1: (0.736, 0.0)}},
    }

    MODEL_PRESETS = {
        # Shared physical settings without rail controls. Apply to both preset
        # runs and restored inputs, independently of any previous result.
        "defaults": {
            "plasma": {
                "tauE_enhancement": 0.0, "q0": 1.0, "delayed_loss_factor": 0.0,
                "cm_energy_correction": False, "ip_sign": 1.0, "bt_sign": 1.0,
                "orbit_loss_deposition": "consistent",
            },
            "beam": {"beam_width_m": 0.0, "beam_height_m": 0.0, "vertical_angle_deg": 0.0},
        },
        "PONTE": {"orbit_model": "ST orbits - P_phi orbit boundary", "shine_through_model": "Suzuki",
                  "cx_loss_fraction": 0.0},
        "ITER": {"orbit_model": "Large-aspect (q* rho_Li)", "shine_through_model": "Janev"},
        "JET": {"orbit_model": "ST orbits - pitch-resolved", "shine_through_model": "Janev"},
        "ST40": {"orbit_model": "ST orbits - P_phi orbit boundary", "shine_through_model": "Suzuki"},
        "T-15MD": {"orbit_model": "Large-aspect (q* rho_Li)", "shine_through_model": "Suzuki",
                   "f_alpha": 0.01},
        "TCV": {"orbit_model": "ST orbits - pitch-resolved", "shine_through_model": "Suzuki"},
    }

    PLASMA_FIELDS = [
        ("R0 [m]", "major_radius", 0.65),
        ("a [m]", "minor_radius", 0.35),
        ("Elongation kappa", "elongation", 2.2),
        ("Triangularity delta", "triangularity", -0.35),
        ("Z_eff", "effective_charge", 2.0),
        ("B0 [T] (+CCW)", "toroidal_field", 1.5),
        ("Ip [MA] (+CCW)", "plasma_current_MA", 1.5),
        ("Density peaking", "density_peaking", 0.1),
        ("Temp peaking (electron)", "temp_peaking", 1.0),
        ("Ion T peaking (<0 = electron)", "temp_peaking_i", -1.0),
        ("Centre-post R [m] (≤0 = R0−a)", "centrepost_radius", -1.0),
        ("Central n_e [m^-3]", "central_density", 1.0e20),
        ("Scan n_e min [m^-3]", "n_e_min", 1.0e19),
        ("Scan n_e max [m^-3]", "n_e_max", 1.5e20),
        ("H fraction", "hydrogen_fraction", 0.0),
        ("D fraction", "deuterium_fraction", 0.2),
        ("T fraction", "tritium_fraction", 0.8),
    ]

    OBSERVABLES = {
        "Te, Ti": ["Te", "Ti"],
        "P_e, P_i, Pi_e, Q": ["P_e", "P_i", "Pi_e", "Q"],
        "n_D, n_T, n_b": ["n_D", "n_T", "n_b"],
        "Pf_tot, Pf_th, Pf_b, Pf_bb": ["Pf_tot", "Pf_th", "Pf_b", "Pf_bb"],
        "NBI loss channels": ["P_shine-through", "P_orbit", "P_cx", "P_delayed"],
        "Total NBI loss": ["P_lost_total"],
        "Y_beam, Y_thermal, Y_bb, Y_full": ["Y_neutron_b", "Y_neutron_th", "Y_neutron_bb", "Y_neutron"],
        "<E_fast>": ["E_fast"],
        "tau_S, tauE_e, tauE_i, tau_IE": ["tau_S", "tauE_e", "tauE_i", "tau_IE"],
        "R = U_fast / U_th": ["R"],
        "Pr_th, Pr_fast (isotropic)": ["Pr_th", "Pr_fast"],
        "beta_T": ["beta_T"],
    }
    EQUIP_SENSITIVE = {"Tₑ, Tᵢ", "Pₑ, Pᵢ, Pᵢₑ, Q", "τS, τE,e, τE,i, τIE"}
    ALPHA_SENSITIVE = EQUIP_SENSITIVE | {
        "Pƒ,tot, Pƒ,th, Pƒ,b, Pƒ,bb", "Y_beam, Y_thermal, Y_bb, Y_full", "pₜₕ, pfast", "βt", "R = ufast / Uₜₕ"}
    DISPLAY_GROUPS = {
        "Tₑ, Tᵢ": "Te, Ti",
        "Pₑ, Pᵢ, Pᵢₑ, Q": "P_e, P_i, Pi_e, Q",
        "nᴅ, nₜ, nᵦ": "n_D, n_T, n_b",
        "Pƒ,tot, Pƒ,th, Pƒ,b, Pƒ,bb": "Pf_tot, Pf_th, Pf_b, Pf_bb",
        "NBI loss channels": "NBI loss channels",
        "Total NBI loss": "Total NBI loss",
        "Y_beam, Y_thermal, Y_bb, Y_full": "Y_beam, Y_thermal, Y_bb, Y_full",
        "⟨Efast⟩": "<E_fast>",
        "τS, τE,e, τE,i, τIE": "tau_S, tauE_e, tauE_i, tau_IE",
        "R = ufast / Uₜₕ": "R = U_fast / U_th",
        "pₜₕ, pfast": "Pr_th, Pr_fast (isotropic)",
        "βt": "beta_T",
    }
    UNITS = {
        "Te": "keV", "Ti": "keV", "P_e": "MW", "P_i": "MW", "Pi_e": "MW",
        "P_shine-through": "MW", "n_D": "m^-3", "n_T": "m^-3", "n_b": "m^-3",
        "Pf_tot": "MW", "Pf_th": "MW", "Pf_b": "MW", "Pf_bb": "MW", "P_useful": "MW", "Q": "1",
        "P_orbit": "MW", "P_cx": "MW", "P_delayed": "MW", "P_lost_total": "MW",
        "Y_neutron_b": "1/s", "Y_neutron_th": "1/s", "Y_neutron_bb": "1/s", "Y_neutron": "1/s",
        "E_fast": "keV",
        "tau_S": "s", "tauE_e": "s", "tauE_i": "s", "tau_IE": "s", "R": "1",
        "Pr_th": "Pa", "Pr_fast": "Pa", "beta_T": "%",
    }
    LATEX_UNITS = {
        "keV": r"\mathrm{keV}", "MW": r"\mathrm{MW}", "m^-3": r"\mathrm{m}^{-3}",
        "s": r"\mathrm{s}", "1/s": r"\mathrm{s}^{-1}", "Pa": r"\mathrm{Pa}", "%": r"\%", "1": "1",
    }
    LATEX_NAMES = {
        "Te": r"$T_e$", "Ti": r"$T_i$", "P_e": r"$P_e$", "P_i": r"$P_i$",
        "Pi_e": r"$P_{ie}$", "P_shine-through": r"$P_{shine}$",
        "n_D": r"$n_D$", "n_T": r"$n_T$", "n_b": r"$n_{b0}$",
        "Pf_tot": r"$P_{f,tot}$", "Pf_th": r"$P_{f,th}$", "Pf_b": r"$P_{f,b}$", "Pf_bb": r"$P_{f,bb}$",
        "P_useful": r"$P_{useful}$", "Q": r"$Q$",
        "P_orbit": r"$P_{prompt}$", "P_cx": r"$P_{cx}$",
        "P_delayed": r"$P_{delayed}$", "P_lost_total": r"$P_{lost,total}$",
        "Y_neutron_b": r"$Y_{n,beam}$", "Y_neutron_th": r"$Y_{n,th}$",
        "Y_neutron_bb": r"$Y_{n,bb}$", "Y_neutron": r"$Y_{n,full}$",
        "E_fast": r"$\langle E_{fast}\rangle$", "tau_S": r"$\tau_S$",
        "tauE_e": r"$\tau_{E,e}$", "tauE_i": r"$\tau_{E,i}$", "tau_IE": r"$\tau_{IE}$",
        "R": r"$R = u_{fast}/U_t$", "Pr_th": r"$p_{th}$", "Pr_fast": r"$p_{fast}$",
        "beta_T": r"$\beta_t$",
    }

    DASH_ROWS = [
        ("Operating-point equilibrium", "equilibrium"),
        ("Numerical feasibility", "feasibility"),
        ("Physical applicability", "applicability"),
        ("B0 [T] / Ip [MA] (+CCW)", "field_current"),
        ("tau_E,e / tau_E,i [s]", "tauE"),
        ("Confinement enhancement", "tauE_enhancement"),
        ("T_e [keV]", "Te"), ("T_i [keV]", "Ti"),
        ("  on-axis T_e0 / T_i0 [keV]", "T0"),
        ("n_e0 [m^-3]", "ne0"), ("n_b0 [m^-3]", "nb0"),
        ("P_NB injected [MW]", "P_NB"), ("P shine-through [MW]", "P_shine"),
        ("P captured [MW]", "P_capt"), ("P first-orbit loss [MW]", "P_orbit"),
        ("  NBI-1  orbit widths / f_orbit", "orb1"),
        ("  NBI-2  orbit widths / f_orbit", "orb2"),
        ("P charge-exchange loss [MW]", "P_cx"),
        ("  NBI-1  CX: f_cx,P / f_cx,N / gamma_cx", "cx1"),
        ("  NBI-2  CX: f_cx,P / f_cx,N / gamma_cx", "cx2"),
        ("P useful at fast-ion birth [MW]", "P_useful"),
        ("P delayed orbit loss [MW]", "P_delayed"),
        ("  NBI-1 birth / delayed / e+i [MW]", "nbi_balance1"),
        ("  NBI-2 birth / delayed / e+i [MW]", "nbi_balance2"),
        ("  -> electrons P_e [MW]", "P_e"), ("  -> ions P_i [MW]", "P_i"),
        ("P_ei equipartition (e->i) [MW]", "P_ei"),
        ("P_alpha self-heating [MW]", "P_alpha"),
        ("P_ECRH -> e / i [MW]", "p_ecrh"),
        ("P_ICRH -> e / i [MW]", "p_icrh"),
        ("P_heat total (NBI + aux + alpha) [MW]", "P_heat"),
        ("P_fusion total [MW]", "Pf_tot"),
        ("  D-T (thermal / beam-target / beam-beam) [MW]", "Pf_dt"),
        ("  D-D (thermal / beam-target / beam-beam) [MW]", "Pf_dd"),
        ("neutron rate [n/s]", "Y_n"), ("Q = P_fus / P_NB", "Q"),
        ("<E_fast> [keV]", "E_fast"), ("beta_t [%]", "beta_t"),
        ("q* (edge safety factor)", "q_star"),
        ("q0 (assumed, dimensionless)", "q0"),
        ("Toroidal rotation [km/s] (+co)", "v_phi"),
        ("<n_e>/n_GW  (Greenwald, at ne_c)", "f_gw"),
        ("Dominant loss", "dominant"),
    ]

    def __init__(self):
        super().__init__()
        self.title("HI-FNS")
        self.geometry("1360x880")
        self.minsize(1100, 720)

        self.model = HotJassModel()
        self.mode = "Operating point"
        self.last_result: Result | None = None
        self._current_cache = None
        self._scientific_cache = None
        self._particle_cache = None
        self._fast_ion_cache = None
        self._result_queue: queue.Queue[Result] = queue.Queue()
        self._running = False
        self._last_infeasible_key: str | None = None
        self._applied_snapshot: dict[str, str] = {}
        self._saved = self._load_settings()
        name = self._saved.get("_active_device", "NEW MACHINE")
        self.active_device, self._original_preset = self._restore_machine_identity(
            name, self._saved.get("_original_preset", name))
        self._config_revision = 0
        self._running_input_state = None
        self._solved_input_state = None
        self._initial_input_state = None

        saved_scale = self._saved.get("_ui_scale", 1.0)
        self._ui_scale_idx = min(
            range(len(UI_SCALES)), key=lambda i: abs(UI_SCALES[i] - saved_scale))
        self._apply_ui_scale(rerender=False)

        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(0, weight=1)

        self._build_rail()
        self._build_results()
        self.machine_name_var.trace_add("write", self._on_machine_name)
        for attr, _ in self._config_controls().values():
            getattr(self, attr).trace_add("write", lambda *_: self._update_dirty_hint())
        self._entry_text_color = self.entries["plasma.major_radius"].cget("text_color")
        for var in (self.confinement_var, self.profile_var, self.cx_model_var, self.rotation_model_var, self.kinetic_source_var, self.kinetic_geometry_var,
                    self.alpha_var, self.shine_var_0, self.shine_var_1, self.particle_convection_var):
            var.trace_add("write", self._sync_inactive_inputs)
        for var in (self.shine_var_0, self.shine_var_1):
            var.trace_add("write", self._sync_stopping_selector)
        self._sync_stopping_selector()
        for key in ("beam0.power_MW", "beam1.power_MW", "aux.p_ecrh_MW", "aux.p_icrh_MW",
                    "rotation.edge_er_V_m", "momentum.slip_length_m", "momentum.recycling",
                    "momentum.pinch_multiplier", "momentum.layer_fraction", "momentum.cx_braking_Nm", "momentum.cx_edge_rate_s"):
            self.entries[key].cget("textvariable").trace_add("write", self._sync_inactive_inputs)
        self._sync_inactive_inputs()

        self.tv_op.set("Beam")
        self._set_mode(self.mode_toggle.get())
        self.protocol("WM_DELETE_WINDOW", self._on_close)
        if self._saved:
            self._snapshot_inputs()
            self._highlight_active_preset()
            if self._saved.get("_resume_run", True):
                self.after(150, self._run_restored_session)
            else:
                self.status.configure(text="Restored inputs awaiting Run", text_color="#d98b00")
        else:
            self._new_machine()
        self._initial_input_state = self._input_state()
        self._refresh_result_input_notice()

    def _run_restored_session(self):
        # Loading a config or starting a new draft supersedes the startup inputs.
        if self._config_revision == 0 and self.last_result is None:
            self._run()

    # ------------------------------------------------------------------ rail
    def _build_rail(self):
        rail = ScrollFrame(self, width=350, label_text="Inputs")
        rail.grid(row=0, column=0, sticky="nsw", padx=(10, 6), pady=10)
        rail.grid_columnconfigure(0, weight=1)
        self.rail = rail
        self.entries: dict[str, ctk.CTkEntry] = {}

        run_bar = ctk.CTkFrame(rail, fg_color="transparent")
        run_bar.grid(row=0, column=0, sticky="ew", pady=(0, 8))
        run_bar.grid_columnconfigure(0, weight=1)
        self.mode_toggle = ctk.CTkSegmentedButton(
            run_bar, values=["Operating point", "Scan"], command=self._set_mode,
        )
        self.mode_toggle.set(self.mode)
        self.mode_toggle.grid(row=0, column=0, sticky="ew")
        self.zoom_btn = ctk.CTkButton(
            run_bar, text=self._zoom_btn_text(), width=64,
            command=self._cycle_ui_scale)
        self.zoom_btn.grid(row=0, column=1, sticky="ns", padx=(6, 0))
        self.run_btn = ctk.CTkButton(run_bar, text="▶  Run", command=self._run)
        self.run_btn.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(6, 0))
        self._run_btn_fg = self.run_btn.cget("fg_color")
        self._run_btn_hover = self.run_btn.cget("hover_color")
        self.status = ctk.CTkLabel(run_bar, text="Ready", anchor="w", justify="left", text_color="gray", wraplength=334)
        self.status.grid(row=2, column=0, columnspan=2, sticky="ew", pady=(4, 0))

        row = 1
        presets = CollapsibleSection(rail, "Presets", expanded=True)
        presets.grid(row=row, column=0, sticky="ew", pady=4)
        for column in range(4):
            presets.body.grid_columnconfigure(column, weight=1, uniform="presets")
        self.new_machine_btn = ctk.CTkButton(presets.body, text="NEW MACHINE", command=self._new_machine)
        self.new_machine_btn.grid(row=0, column=0, columnspan=4, padx=3, pady=3, sticky="ew")
        self.preset_buttons: dict[str, ctk.CTkButton] = {}
        positions = (("PONTE", 1, 0, 2), ("JET", 1, 2, 2), ("ST40", 2, 0, 1),
                     ("ITER", 2, 1, 1), ("T-15MD", 2, 2, 1), ("TCV", 2, 3, 1))
        for name, line, column, span in positions:
            btn = ctk.CTkButton(presets.body, text=name, width=62, command=lambda n=name: self._apply_preset(n))
            btn.grid(row=line, column=column, columnspan=span, padx=3, pady=3, sticky="ew")
            self.preset_buttons[name] = btn
        self._preset_fg_default = self.new_machine_btn.cget("fg_color")
        self._preset_hover_default = self.new_machine_btn.cget("hover_color")
        self.machine_name_var = ctk.StringVar(value=self.active_device)
        ctk.CTkLabel(presets.body, text="Machine name", anchor="w").grid(
            row=3, column=0, columnspan=2, padx=3, sticky="w")
        ctk.CTkEntry(presets.body, textvariable=self.machine_name_var, width=100).grid(
            row=3, column=2, columnspan=2, padx=3, pady=3, sticky="ew")
        ctk.CTkButton(presets.body, text="Load input config", command=self._load_config).grid(
            row=4, column=0, columnspan=2, padx=3, pady=3, sticky="ew")
        ctk.CTkButton(presets.body, text="Save input config", command=self._save_config).grid(
            row=4, column=2, columnspan=2, padx=3, pady=3, sticky="ew")
        row += 1

        plasma = CollapsibleSection(rail, "Plasma", expanded=True)
        plasma.grid(row=row, column=0, sticky="ew", pady=4)
        self._add_entries(plasma.body, "plasma", self._plasma_defaults())
        n_plasma_fields = len(self.PLASMA_FIELDS)
        self._add_entries(plasma.body, "plasma", [
            ("q0 (assumed, dimensionless)", "q0", self.MODEL_PRESETS["defaults"]["plasma"]["q0"]),
        ], start_row=n_plasma_fields)
        ctk.CTkLabel(plasma.body, text="Assumed input to orbit and current models", anchor="w").grid(
            row=n_plasma_fields + 1, column=0, columnspan=2, padx=8, sticky="w")
        self.profile_var = ctk.BooleanVar(value=self._saved.get("_profile_averaging", False))
        ctk.CTkCheckBox(
            plasma.body, text="profile-corrected 0-D (central n_e in; <T> + T0 out)",
            variable=self.profile_var,
        ).grid(row=n_plasma_fields + 2, column=0, columnspan=2, padx=8, pady=4, sticky="w")
        ctk.CTkLabel(plasma.body, text="Peaking entries apply with profile corrections on.",
                     anchor="w", wraplength=296, justify="left").grid(
            row=n_plasma_fields + 3, column=0, columnspan=2, padx=8, sticky="w")
        row += 1

        self.beam_input_notes = []
        beam_defaults = self.MODEL_PRESETS["defaults"]["beam"]
        for beam_index in (0, 1):
            beam = self.model.beams[beam_index]
            section = CollapsibleSection(rail, f"NBI-{beam_index + 1}", expanded=beam_index == 0)
            section.grid(row=row, column=0, sticky="ew", pady=4)
            self._add_entries(section.body, f"beam{beam_index}", [
                ("Species (H/D/T)", "species", beam.species),
                ("P_NB [MW]", "power_MW", beam.power_MW),
                ("E_b [keV]", "beam_energy_keV", beam.beam_energy_keV),
                *((label, field, 100.0 * fraction)
                  for (label, field), fraction in zip(BEAM_SHARE_FIELDS, beam.energy_fractions)),
                ("Tangent R_t [m]", "tangent_R_m",
                 beam.tangent_R_m if beam.tangent_R_m is not None else self.model.plasma.major_radius),
                ("Tangent Z_t [m]", "tangent_Z_m", beam.tangent_Z_m),
                ("Aperture width W [m]", "beam_width_m", beam_defaults["beam_width_m"]),
                ("Aperture height H [m]", "beam_height_m", beam_defaults["beam_height_m"]),
                ("Vertical tilt [deg]", "vertical_angle_deg", beam_defaults["vertical_angle_deg"]),
                ("Manual shine-through frac", "manual_shine_through_fraction",
                 beam.manual_shine_through_fraction),
            ])
            var = ctk.StringVar(value=self._saved.get(f"beam{beam_index}._shine",
                                                      SHINE_MODEL_TO_LABEL.get(beam.shine_through_model, "Riviere")))
            setattr(self, f"shine_var_{beam_index}", var)
            r = len(section.body.grid_slaves()) // 2
            dir_var = ctk.StringVar(value=self._saved.get(
                f"beam{beam_index}._dir", "co" if beam.co_current else "counter"))
            setattr(self, f"beam_dir_var_{beam_index}", dir_var)
            ctk.CTkLabel(section.body, text="Injection vs Ip", anchor="w").grid(
                row=r, column=0, padx=8, pady=(6, 2), sticky="w")
            ctk.CTkSegmentedButton(
                section.body, values=["co", "counter"], variable=dir_var,
            ).grid(row=r, column=1, padx=8, pady=(6, 2), sticky="ew")
            ctk.CTkLabel(section.body, text="Full aperture W × H. W = H = 0 selects a pencil beam. "
                         "Positive tilt rises along the beam.", wraplength=296,
                         justify="left", anchor="w").grid(
                row=r + 1, column=0, columnspan=2, padx=8, pady=(2, 0), sticky="w")
            note = ctk.CTkLabel(section.body, text="", anchor="w", wraplength=296, justify="left")
            note.grid(row=r + 2, column=0, columnspan=2, padx=8, sticky="w")
            self.beam_input_notes.append(note)
            row += 1

        models = CollapsibleSection(rail, "Models", expanded=False)
        models.grid(row=row, column=0, sticky="ew", pady=4)
        ctk.CTkLabel(models.body, text="Equilibrium", anchor="w").grid(
            row=0, column=0, padx=8, pady=4, sticky="w")
        self.equilibrium_var = ctk.StringVar(value=DEFAULT_EQUILIBRIUM)
        ctk.CTkOptionMenu(models.body, values=list(EQUILIBRIUM_MODELS), variable=self.equilibrium_var).grid(
            row=0, column=1, padx=8, pady=4, sticky="ew")
        ctk.CTkLabel(models.body, text="Operating point only. Scan uses Reduced 0.5D.",
                     anchor="w", wraplength=296, justify="left").grid(
            row=1, column=0, columnspan=2, padx=8, sticky="w")
        ctk.CTkLabel(models.body, text="NBI stopping model", anchor="w").grid(
            row=2, column=0, padx=8, pady=4, sticky="w")
        self.stopping_model_var = ctk.StringVar()
        self.stopping_selector = ctk.CTkOptionMenu(
            models.body, values=list(SHINE_LABEL_TO_MODEL), variable=self.stopping_model_var,
            command=self._select_stopping_model,
        )
        self.stopping_selector.grid(row=2, column=1, padx=8, pady=4, sticky="ew")
        self.mixed_stopping_note = ctk.CTkLabel(models.body, text="", anchor="w", justify="left",
                                                wraplength=296)
        ctk.CTkLabel(models.body, text="Confinement", anchor="w").grid(
            row=4, column=0, padx=8, pady=4, sticky="w")
        saved_confinement = self._saved.get("_confinement", "Fixed tauE (input)")
        if saved_confinement not in CONFINEMENT_MODES:
            # A settings.json (or an imported run record) from before a mode
            # was retired -- fall back rather than KeyError on first _run().
            saved_confinement = "Fixed tauE (input)"
        self.confinement_var = ctk.StringVar(value=saved_confinement)
        ctk.CTkOptionMenu(
            models.body, values=list(CONFINEMENT_MODES), variable=self.confinement_var,
        ).grid(row=5, column=0, columnspan=2, padx=8, pady=(0, 4), sticky="ew")
        self._add_entries(models.body, "plasma", [
            ("tauE,e [s]", "tauE_e", self._saved.get("plasma.tauE_e", 0.15)),
            ("tauE,i [s]", "tauE_i", self._saved.get("plasma.tauE_i", 0.15)),
        ], start_row=6)
        self._add_entries(models.body, "plasma", [
            ("Confinement enhancement h", "tauE_enhancement",
             self.MODEL_PRESETS["defaults"]["plasma"]["tauE_enhancement"]),
        ], start_row=8)
        self.confinement_multiplier = ctk.CTkLabel(models.body, anchor="w", text="")
        self.confinement_multiplier.grid(row=9, column=0, columnspan=2, padx=8, sticky="w")
        enhancement_entry = self.entries["plasma.tauE_enhancement"]
        self._enhancement_text_color = enhancement_entry.cget("text_color")
        enhancement_entry.cget("textvariable").trace_add("write", self._sync_confinement_enhancement)
        self.confinement_var.trace_add("write", self._sync_confinement_enhancement)
        self._sync_confinement_enhancement()
        self.orbit_var = ctk.BooleanVar(value=self._saved.get("_orbit_loss", True))
        ctk.CTkCheckBox(
            models.body, text="First-orbit loss (direction set per NBI)", variable=self.orbit_var,
        ).grid(row=10, column=0, columnspan=2, padx=8, pady=4, sticky="w")
        ctk.CTkLabel(models.body, text="Orbit model", anchor="w").grid(
            row=11, column=0, padx=8, pady=4, sticky="w")
        self.orbit_model_var = ctk.StringVar(
            value=self._saved.get("_orbit_model", "ST orbits - pitch-resolved"))
        ctk.CTkOptionMenu(
            models.body, values=list(ORBIT_MODELS), variable=self.orbit_model_var,
        ).grid(row=12, column=0, columnspan=2, padx=8, pady=(0, 4), sticky="ew")
        defaults = self.MODEL_PRESETS["defaults"]["plasma"]
        self._add_entries(models.body, "plasma", [
            ("Delayed orbit loss k", "delayed_loss_factor", defaults["delayed_loss_factor"]),
        ], start_row=13)
        self.delayed_loss_note = ctk.CTkLabel(models.body, anchor="w", text="")
        self.delayed_loss_note.grid(row=14, column=0, columnspan=2, padx=8, sticky="w")
        self._delayed_loss_text_color = self.entries["plasma.delayed_loss_factor"].cget("text_color")
        self.orbit_var.trace_add("write", self._sync_delayed_loss)
        self._sync_delayed_loss()
        ctk.CTkLabel(models.body, text="CX-loss model", anchor="w").grid(
            row=15, column=0, padx=8, pady=4, sticky="w")
        self.cx_model_var = ctk.StringVar(
            value=self._saved.get("_cx_model", "Manual fraction"))
        ctk.CTkOptionMenu(
            models.body, values=list(CX_MODELS), variable=self.cx_model_var,
        ).grid(row=16, column=0, columnspan=2, padx=8, pady=(0, 4), sticky="ew")
        self._add_entries(models.body, "models", [
            ("CX loss fraction (0-1)", "cx_loss_fraction",
             self._saved.get("models.cx_loss_fraction", 0.1)),
            ("CX: n0/ne (manual n0)", "cx_n0_over_ne",
             self._saved.get("models.cx_n0_over_ne", 1.0e-5)),
            ("CX: n0_LCFS/ne (penetration)", "cx_n0_lcfs_over_ne",
             self._saved.get("models.cx_n0_lcfs_over_ne", 0.02)),
        ], start_row=17)
        self.beam_beam_var = ctk.BooleanVar(value=self._saved.get("_beam_beam", False))
        ctk.CTkCheckBox(
            models.body, text="Beam-beam fusion (reduced, NBI-1 x NBI-2)", variable=self.beam_beam_var,
        ).grid(row=24, column=0, columnspan=2, padx=8, pady=4, sticky="w")
        self.cm_energy_var = ctk.BooleanVar(
            value=self._saved.get("_cm_energy_correction", defaults["cm_energy_correction"]))
        ctk.CTkCheckBox(
            models.body, text="Centre-of-mass beam cross-sections", variable=self.cm_energy_var,
        ).grid(row=25, column=0, columnspan=2, padx=8, pady=4, sticky="w")
        ctk.CTkLabel(models.body, text="D–T / D–D beam-target and enabled beam–beam fusion",
                     wraplength=306, justify="left", anchor="w").grid(
            row=26, column=0, columnspan=2, padx=8, sticky="w")
        self.equip_var = ctk.BooleanVar(value=self._saved.get("_equipartition", True))
        ctk.CTkCheckBox(
            models.body, text="e-i equipartition (couple Te, Ti)", variable=self.equip_var,
        ).grid(row=27, column=0, columnspan=2, padx=8, pady=4, sticky="w")
        self.alpha_var = ctk.BooleanVar(value=self._saved.get("_alpha_heating", False))
        ctk.CTkCheckBox(
            models.body, text="alpha self-heating (P_a into Te, Ti)", variable=self.alpha_var,
        ).grid(row=28, column=0, columnspan=2, padx=8, pady=4, sticky="w")
        self._add_entries(models.body, "models", [
            ("Alpha fraction (0–1, when on)", "f_alpha", self._saved.get("models.f_alpha", 1.0)),
        ], start_row=29)
        row += 1

        rotation = CollapsibleSection(rail, "Rotation", expanded=False)
        rotation.grid(row=row, column=0, sticky="ew", pady=4)
        self.rotation_section = rotation
        ctk.CTkLabel(rotation.body, text="Rotation model", anchor="w").grid(
            row=0, column=0, padx=8, pady=4, sticky="w")
        selection = self._saved.get("_rotation_model", "Off")
        self.rotation_model_var = ctk.StringVar(value=selection if selection in ROTATION_MODELS else "Off")
        ctk.CTkOptionMenu(rotation.body, values=list(ROTATION_MODELS), variable=self.rotation_model_var).grid(
            row=1, column=0, columnspan=2, padx=8, pady=(0, 4), sticky="ew")
        self._add_entries(rotation.body, "models", [
            ("Mean ⟨vφ⟩ [m/s] (+co)", "manual_v_phi_m_s", 0.0),
            ("Momentum confinement τφ / τE,i", "tau_phi_over_tauEi", 1.0),
        ], start_row=2)
        self._add_entries(rotation.body, "rotation", ROTATION_FIELDS, start_row=4)
        self._add_entries(rotation.body, "rotation", [
            ("Peaked source share [0–1]", "peaked_fraction", 0.0),
        ], start_row=9)
        self.kinetic_er_var = ctk.StringVar(value=self._saved.get("_kinetic_er", ""))
        self.kinetic_er_entry = ctk.CTkEntry(rotation.body, textvariable=self.kinetic_er_var)
        self.kinetic_er_label = ctk.CTkLabel(rotation.body, text="Interior Eᵣ [V/m] (optional)")
        geometry = self._saved.get("_kinetic_geometry", "")
        self.kinetic_geometry_var = ctk.StringVar(
            value=geometry if geometry in KINETIC_GEOMETRIES else GEOMETRY_LABELS["circular"])
        self.kinetic_geometry_menu = ctk.CTkOptionMenu(
            rotation.body, values=list(KINETIC_GEOMETRIES), variable=self.kinetic_geometry_var)
        selection = self._saved.get("_kinetic_source", "")
        self.kinetic_source_var = ctk.StringVar(
            value=selection if selection in KINETIC_SOURCES else KINETIC_LABELS["analytic"])
        self.kinetic_source_menu = ctk.CTkOptionMenu(
            rotation.body, values=list(KINETIC_SOURCES), variable=self.kinetic_source_var)
        self.rotation_input_note = ctk.CTkLabel(rotation.body, text="", anchor="w", justify="left", wraplength=296)
        self.rotation_input_note.grid(row=13, column=0, columnspan=2, padx=8, sticky="w")
        self.transport_section = CollapsibleSection(rotation.body, "Transport extensions", expanded=False)
        body = self.transport_section.body
        self.particle_convection_var = ctk.BooleanVar(value=self._saved.get("_particle_convection", False))
        fields = [(label, key, MOMENTUM_DEFAULTS[key]) for label, key in MOMENTUM_FIELDS]
        self._add_entries(body, "momentum", fields[:4])
        ctk.CTkLabel(body, text="Ratio 1 gives uniform χφ. Zero disables pinch or slip. "
                     "Positive slip solves the edge velocity.", anchor="w", justify="left", wraplength=280).grid(
                         row=4, column=0, columnspan=2, sticky="w", padx=8)
        self._add_entries(body, "momentum", fields[4:7], start_row=5)
        ctk.CTkLabel(body, text="Use one CX law. Positive torque brakes co-rotation. "
                     "Drag opposes local rotation. Both zero switches CX off.",
                     anchor="w", justify="left", wraplength=280).grid(row=8, column=0, columnspan=2, sticky="w", padx=8)
        ctk.CTkCheckBox(body, text="Particle convection", variable=self.particle_convection_var).grid(
            row=9, column=0, columnspan=2, sticky="w", padx=8, pady=(12, 4))
        self._add_entries(body, "momentum", fields[7:], start_row=10)
        ctk.CTkLabel(body, text="Net time uses Particle balance diagnostics. Zero layer share puts all "
                     "exhaust at the edge. Depths and recycling are research inputs.",
                     anchor="w", justify="left", wraplength=280).grid(
                         row=16, column=0, columnspan=2, sticky="w", padx=8, pady=(0, 5))
        row += 1

        aux = CollapsibleSection(rail, "Aux heating (ECRH / ICRH)", expanded=False)
        aux.grid(row=row, column=0, sticky="ew", pady=4)
        self._add_entries(aux.body, "aux", [
            ("P_ECRH [MW]", "p_ecrh_MW", self.model.plasma.p_ecrh_MW),
            ("ECRH f_e (rest to ions)", "ecrh_f_e", self.model.plasma.ecrh_f_e),
            ("P_ICRH [MW]", "p_icrh_MW", self.model.plasma.p_icrh_MW),
            ("ICRH f_e", "icrh_f_e", self.model.plasma.icrh_f_e),
            ("ICRH f_i", "icrh_f_i", self.model.plasma.icrh_f_i),
        ])
        ctk.CTkLabel(aux.body, text="Heating fractions apply when the source has power.",
                     anchor="w", wraplength=296, justify="left").grid(
            row=5, column=0, columnspan=2, padx=8, sticky="w")
        row += 1

        diagnostics = CollapsibleSection(rail, "Particle balance diagnostics", expanded=False)
        diagnostics.grid(row=row, column=0, sticky="ew", pady=4)
        self._add_entries(diagnostics.body, "diagnostics", PARTICLE_FIELDS)
        row += 1

        fast_ions = CollapsibleSection(rail, "Fast-ion diagnostics", expanded=False)
        fast_ions.grid(row=row, column=0, sticky="ew", pady=4)
        self.fast_ion_angle = ctk.StringVar(value=self._fast_ion_label(
            self._saved.get("_fast_ion_angular_model", FAST_ION_DEFAULTS.angular_model)))
        ctk.CTkLabel(fast_ions.body, text="Pressure angular assumption", anchor="w").pack(fill="x", padx=8)
        ctk.CTkOptionMenu(fast_ions.body, values=list(FAST_ION_ANGLES), variable=self.fast_ion_angle).pack(
            fill="x", padx=8, pady=(0, 6))
        self.fast_ion_angle.trace_add("write", lambda *_: self._update_dirty_hint())
        row += 1

        # Second Run button at the foot of the input rail, so the user does not
        # have to scroll back up after changing a model. Kept in lock-step with
        # the top button by _configure_run_buttons().
        self.run_btn_bottom = ctk.CTkButton(rail, text="▶  Run", command=self._run)
        self.run_btn_bottom.grid(row=row, column=0, sticky="ew", pady=(10, 4))
        self._run_btns = [self.run_btn, self.run_btn_bottom]

    def _configure_run_buttons(self, **kwargs):
        for btn in getattr(self, "_run_btns", [self.run_btn]):
            btn.configure(**kwargs)

    def _plasma_defaults(self):
        preset = {**{f: d for _, f, d in self.PLASMA_FIELDS}}
        return [(label, field, preset[field]) for label, field, _ in self.PLASMA_FIELDS]

    def _add_entries(self, parent, prefix, fields, start_row=0):
        for offset, (label, field, default) in enumerate(fields):
            row = start_row + offset
            key = f"{prefix}.{field}"
            ctk.CTkLabel(parent, text=label, anchor="w").grid(
                row=row, column=0, padx=8, pady=3, sticky="w")
            var = ctk.StringVar(value=str(self._saved.get(key, default)))
            entry = ctk.CTkEntry(parent, width=120, textvariable=var)
            entry.grid(row=row, column=1, padx=8, pady=3, sticky="ew")
            self.entries[key] = entry
            if not hasattr(self, "_entry_border_default"):
                self._entry_border_default = entry.cget("border_color")
            var.trace_add("write", lambda *_a, k=key: self._mark_dirty(k))

    def _sync_confinement_enhancement(self, *_):
        entry = self.entries["plasma.tauE_enhancement"]
        fixed = CONFINEMENT_MODES[self.confinement_var.get()] == ("fixed", "fixed")
        entry.configure(text_color=("gray42", "gray58") if fixed else self._enhancement_text_color)
        try:
            h = float(entry.get())
        except ValueError:
            h = float("nan")
        multiplier = f"{1.0 + h:.4g}" if -0.5 <= h <= 1.5 else "—"
        note = (" (scaling only)" if fixed else "\nTime entries apply only to fixed channels.")
        self.confinement_multiplier.configure(text=f"H = 1 + h = {multiplier}{note}", justify="left")

    def _sync_delayed_loss(self, *_):
        entry = self.entries["plasma.delayed_loss_factor"]
        active = self.orbit_var.get()
        entry.configure(text_color=self._delayed_loss_text_color if active else ("gray42", "gray58"))
        self.delayed_loss_note.configure(text=(
            "0 = off, 1 = nominal, above 1 = enhanced" if active else "Inactive while first-orbit losses are off"))

    @staticmethod
    def _stopping_models_text(first, second):
        return first if first == second else f"Mixed (legacy) · NBI-1 {first} · NBI-2 {second}"

    def _sync_stopping_selector(self, *_):
        first, second = self.shine_var_0.get(), self.shine_var_1.get()
        if first == second:
            self.stopping_model_var.set(first)
            self.mixed_stopping_note.grid_forget()
        else:
            self.stopping_model_var.set("Mixed (legacy)")
            self.mixed_stopping_note.configure(text=f"NBI-1: {first}   ·   NBI-2: {second}")
            self.mixed_stopping_note.grid(row=3, column=0, columnspan=2, padx=8, sticky="w")

    def _select_stopping_model(self, label):
        first, second = self.shine_var_0.get(), self.shine_var_1.get()
        if first != second and not messagebox.askyesno(
                "Replace legacy stopping models?",
                f"NBI-1 currently uses {first} and NBI-2 uses {second}. "
                f"Use {label} for both beams on the next run?",
                parent=self):
            self._sync_stopping_selector()
            return
        self.shine_var_0.set(label)
        self.shine_var_1.set(label)

    def _sync_inactive_inputs(self, *_):
        def dim(key, active):
            self.entries[key].configure(text_color=self._entry_text_color if active else ("gray42", "gray58"))

        def powered(key):
            try:
                value = float(self.entries[key].cget("textvariable").get())
            except ValueError:
                return False
            return np.isfinite(value) and value > 0.0

        ee_mode, ei_mode = CONFINEMENT_MODES[self.confinement_var.get()]
        dim("plasma.tauE_e", ee_mode == "fixed")
        dim("plasma.tauE_i", ei_mode == "fixed")
        for field in ("density_peaking", "temp_peaking", "temp_peaking_i"):
            dim(f"plasma.{field}", self.profile_var.get())
        dim("models.f_alpha", self.alpha_var.get())
        cx_mode = CX_MODELS.get(self.cx_model_var.get())
        dim("models.cx_loss_fraction", cx_mode == "manual_fraction")
        dim("models.cx_n0_over_ne", cx_mode == "manual_n0")
        dim("models.cx_n0_lcfs_over_ne", cx_mode == "penetration")
        rotation = ROTATION_MODELS.get(self.rotation_model_var.get())
        dim("models.manual_v_phi_m_s", rotation == "manual")
        analytic = KINETIC_SOURCES[self.kinetic_source_var.get()] == "analytic"
        dim("rotation.peaked_fraction", rotation == "kinetic" and analytic)
        if rotation == "kinetic":
            self.kinetic_er_label.grid(row=12, column=0, padx=8, sticky="w")
            self.kinetic_er_entry.grid(row=12, column=1, padx=8, sticky="ew")
            self.kinetic_geometry_menu.grid(row=11, column=0, columnspan=2, padx=8, pady=4, sticky="ew")
            self.kinetic_source_menu.grid(row=10, column=0, columnspan=2, padx=8, pady=4, sticky="ew")
        else:
            self.kinetic_source_menu.grid_forget()
            self.kinetic_geometry_menu.grid_forget()
            self.kinetic_er_label.grid_forget()
            self.kinetic_er_entry.grid_forget()
        dim("models.tau_phi_over_tauEi", rotation in ("momentum_balance", "balance_1d_tau"))
        native = rotation in ("native_1d", "native_1d_parra")
        use_er = bool(self.entries["rotation.edge_er_V_m"].get().strip())
        if rotation in BALANCE_MODES:
            self.transport_section.grid(row=14, column=0, columnspan=2, sticky="ew", pady=4)
        else:
            self.transport_section.grid_forget()
        active_fields = _active_transport(self.entries, self.particle_convection_var.get())
        for key in MOMENTUM_DEFAULTS:
            dim("momentum." + key, key in active_fields)
        for _, field, _ in ROTATION_FIELDS:
            active = native and (field != "edge_omega_rad_s" or not use_er)
            if rotation in BALANCE_MODES:
                active = ((field == "edge_omega_rad_s" and not powered("momentum.slip_length_m"))
                          or (field == "diffusivity_m2_s" and rotation == "balance_1d_chi"))
            if rotation == "kinetic":
                active = field == "edge_er_V_m"
            dim(f"rotation.{field}", active)
        self.rotation_input_note.configure(text=(
            "Enter Eᵣ (negative inward). Enable profile-corrected 0-D. Fixed quantities use their axis values. "
            "Comma-separated interior Eᵣ at equal r/a intervals, excluding axis and edge. Blank gives linear Eᵣ."
            if rotation == "kinetic" and not analytic else
            "Enter Eᵣ (negative inward). Source share 0 gives uniform density, 1 gives (1 − ρ²)². "
            "Comma-separated interior Eᵣ at equal r/a intervals, excluding axis and edge. Blank gives linear Eᵣ."
            if rotation == "kinetic" else
            "Infer mean χφ from excess momentum and net NBI torque. Native pinch and Eᵣ are inactive."
            if rotation == "balance_1d_tau" else
            "Enter mean χφ. Positive rotation is co-current. Use Transport extensions for pinch and losses."
            if rotation == "balance_1d_chi" else
            "Native 1D uses a resolved equilibrium. Blank edge Eᵣ uses edge rotation. Negative pinch is inward."
            if rotation == "native_1d" else
            "Adds a zero-edge Parra offset to Native 1D. Blank edge Eᵣ uses edge rotation."
            if rotation == "native_1d_parra" else
            "Set both NBI powers to zero. Run uses a resolved equilibrium and a zero edge velocity."
            if rotation == "parra_intrinsic" else
            "Enter the thermal fuel mass mean. vφ follows Ti. Positive values are co-current."
            if rotation == "manual" else "Global rotation estimate." if rotation == "momentum_balance" else ""
        ))

        dim("aux.ecrh_f_e", powered("aux.p_ecrh_MW"))
        for field in ("icrh_f_e", "icrh_f_i"):
            dim(f"aux.{field}", powered("aux.p_icrh_MW"))
        for i in (0, 1):
            prefix = f"beam{i}."
            active = powered(prefix + "power_MW")
            manual = getattr(self, f"shine_var_{i}").get() == "Manual"
            note = ("Beam inputs are inactive at zero power." if not active else
                    "Manual fraction active." if manual else "Manual fraction applies with Manual stopping.")
            self.beam_input_notes[i].configure(text=note)
            for key in self.entries:
                if key.startswith(prefix) and key != prefix + "power_MW":
                    dim(key, active and (manual or key != prefix + "manual_shine_through_fraction"))

    # --------------------------------------------------------------- results
    def _build_results(self):
        container = ctk.CTkFrame(self, fg_color="transparent")
        container.grid(row=0, column=1, sticky="nsew", padx=(6, 10), pady=10)
        container.grid_columnconfigure(0, weight=1)
        container.grid_rowconfigure(1, weight=1)

        self.tv_op = ctk.CTkTabview(container)
        self.tv_scan = ctk.CTkTabview(container)
        for tv in (self.tv_op, self.tv_scan):
            tv.grid(row=1, column=0, sticky="nsew")

        for name in ("Dashboard", "Beam", "Track", "Equilibrium", "Profiles", "Current", "Rotation",
                     "Fusion", "Power", "Results", "Assumptions", "References"):
            self.tv_op.add(name)
        for name in ("Scan", "Summary"):
            self.tv_scan.add(name)

        # Plot-heavy tabs (each a matplotlib Figure + FigureCanvasTkAgg +
        # NavigationToolbar2Tk) are the dominant cost of building this
        # window in CustomTkinter. Build plot tabs on first visit, including
        # Beam when the application opens. The dashboard and text tabs are
        # built here because every solve updates them.
        self._built_tabs: set[str] = set()
        self._zoom_dirty_tabs: set[str] = set()
        self._tab_builders = {
            "Beam": self._build_deposition_tab,
            "Track": self._build_track_tab,
            "Equilibrium": self._build_equilibrium_tab,
            "Power": self._build_powerflow_tab,
            "Profiles": self._build_profiles_tab,
            "Current": self._build_current_tab,
            "Rotation": self._build_rotation_tab,
            "Results": self._build_scientific_tab,
            "Fusion": self._build_fusion_tab,
            "Scan": self._build_scan_tab,
            "Summary": self._build_summary_tab,
        }
        self._tab_renderers = {
            "Beam": lambda r: self._render_deposition(r),
            "Track": lambda _: self._show_track(),
            "Equilibrium": lambda _: self.beam_feedback_view.invalidate(),
            "Power": lambda r: self._render_powerflow(r),
            "Profiles": lambda r: self._render_profiles(r),
            "Current": self._render_current,
            "Rotation": self._render_rotation,
            "Results": self._render_scientific,
            "Fusion": lambda r: self._render_fusion(r),
            "Scan": lambda r: self._render_scan_tab(r),
            "Summary": lambda r: self._render_summary(r),
        }
        self.tv_op.configure(command=lambda: self._on_result_tab_shown(self.tv_op.get()))
        self.tv_scan.configure(command=lambda: self._on_result_tab_shown(self.tv_scan.get()))

        self._build_dashboard(self.tv_op.tab("Dashboard"))
        self._build_assumptions(self.tv_op.tab("Assumptions"))
        self._build_references(self.tv_op.tab("References"))

        # Two visually distinct rows -- "Export" (send results out) and
        # "Import" (bring inputs back in) are opposite directions of data
        # flow, so a beginner shouldn't have to spot "Load" hiding among a
        # row of otherwise-all-export buttons. The Import button also gets
        # its own accent colour (the same blue this app already uses for
        # "incoming"/injected quantities, e.g. the power-flow waterfall's
        # P_inj bar) so it reads as a different kind of action at a glance.
        self.result_input_notice = ctk.CTkLabel(
            container, text="Inputs changed. Press RUN to update the results.",
            fg_color=("#ffe3a3", "#614000"), text_color=("#422800", "#fff1c8"),
            font=ctk.CTkFont(size=14, weight="bold"), height=36, corner_radius=6,
        )
        export = ctk.CTkFrame(container, fg_color="transparent")
        export.grid(row=2, column=0, sticky="ew", pady=(6, 0))
        ctk.CTkLabel(export, text="Solved outputs").pack(side="left", padx=(4, 8))
        self.result_export_buttons = []
        for label, width, command in (("Summary PNG", 110, lambda: self._export_summary("png")),
                                      ("Summary PDF", 110, lambda: self._export_summary("pdf")),
                                      ("Save run record (JSON)", 170, self._export_json)):
            button = ctk.CTkButton(export, text=label, width=width, command=command, state="disabled")
            button.pack(side="left", padx=4)
            self.result_export_buttons.append(button)

        run_import = ctk.CTkFrame(container, fg_color="transparent")
        run_import.grid(row=3, column=0, sticky="ew", pady=(4, 0))
        ctk.CTkButton(run_import, text="Load and rerun record (JSON)…", width=225,
                      fg_color="#3b6fb0", hover_color="#2f5a8f",
                      command=self._import_json).pack(side="left", padx=4)

        self._render_references()

    def _ensure_tab_built(self, name: str):
        """Lazily construct a plot-heavy result tab the first time it is shown."""
        builder = self._tab_builders.get(name)
        if builder is None or name in self._built_tabs:
            return
        self._built_tabs.add(name)
        builder()
        if self.last_result is not None:
            self._tab_renderers[name](self.last_result)

    def _on_result_tab_shown(self, name: str):
        """CTkTabview command= callback: build a tab on first visit, or --
        if a UI-scale change happened while it was hidden -- redraw it now
        instead of at zoom-click time, so a zoom click only ever pays for
        the one tab currently on screen."""
        if name == "Track":
            self._ensure_tab_built(name)
            self._show_track()
            return
        if name not in self._tab_builders:
            return
        if name not in self._built_tabs:
            self._ensure_tab_built(name)
        elif self.last_result is not None and (
            name in self._zoom_dirty_tabs or (name == "Current" and self._current_cache is None)
            or (name == "Results" and self._scientific_cache is None)
        ):
            self._zoom_dirty_tabs.discard(name)
            self._tab_renderers[name](self.last_result)

    def _current_visible_tab(self) -> str:
        return self.tv_scan.get() if self.mode == "Scan" else self.tv_op.get()

    def _build_track_tab(self):
        tab = self.tv_op.tab("Track")
        self.ion_track_view = IonTrackView(tab, self)
        self.ion_track_view.pack(fill="both", expand=True)

    def _show_track(self):
        self.ion_track_view.update_snapshot()
        self.ion_track_view.draw()

    def _build_equilibrium_tab(self):
        self.beam_feedback_view = BeamFeedbackView(self.tv_op.tab("Equilibrium"), self)
        self.beam_feedback_view.pack(fill="both", expand=True)

    def _build_scientific_tab(self):
        self.scientific_view = ScientificResultsView(
            self.tv_op.tab("Results"), export=self._export_scientific,
            particle_balance=lambda: self._particle_balance(*self._scientific_cache),
            fast_ions=lambda: self._fast_ions(self._scientific_cache[0]),
        )
        self.scientific_view.pack(fill="both", expand=True)

    def _scientific_result(self, result):
        if self._scientific_cache is None or self._scientific_cache[0] is not result:
            scientific = from_hotjass(result.model, result.op, current=self._current_drive(result),
                                      scan=result.scan, device=result.device,
                                      rotation_settings=result.rotation_settings,
                                      rotation_profile=result.rotation_profile,
                                      rotation_error=result.rotation_error, parra_rotation=result.parra_rotation,
                                      provenance={"application": "HI-FNS", "mode": result.mode,
                                                  "original_preset": result.original_preset})
            self._scientific_cache = (result, scientific)
        return self._scientific_cache[1]

    def _render_scientific(self, result):
        scientific = self._scientific_result(result)
        if self.scientific_view.result is not scientific:
            self.scientific_view.set_result(scientific)

    def _fast_ions(self, snapshot, scientific=None):
        cached = self._fast_ion_cache
        settings = snapshot.fast_ion_settings
        if cached is not None and cached[0] is snapshot and cached[1] == settings:
            return cached[2]
        moments = calculate_fast_ion_moments(
            scientific if scientific is not None else self._scientific_result(snapshot), settings, retain_residence=True)
        if snapshot is self.last_result:
            self._fast_ion_cache = (snapshot, settings, moments)
        return moments

    def _particle_balance(self, snapshot, scientific):
        settings = snapshot.particle_settings
        cached = self._particle_cache
        if cached is not None and cached[0] is snapshot and cached[1] == settings:
            return cached[2]
        balance = calculate_particle_balance(scientific, settings)
        if snapshot is self.last_result:
            self._particle_cache = (snapshot, settings, balance)
        return balance

    def _export_scientific(self, format_):
        cached = self._scientific_cache
        if cached is None or cached[1] is not self.scientific_view.result:
            return
        snapshot, scientific = cached
        extension, label = {
            "json": (".json", "Scientific JSON"),
            "csv": (".zip", "Scientific CSV (ZIP)"),
            "nbi_out": (".dat", "NBI_OUT v1"),
        }[format_]
        if format_ == "nbi_out":
            current_cache = self._current_cache
            options = self.scientific_view.ask_nbi_out_options(snapshot.device)
            if options is None:
                return
        spectrum_radius = self.scientific_view.spectrum_radius()
        include_residence = bool(self.scientific_view.include_residence.get())
        path = filedialog.asksaveasfilename(parent=self, title=f"Export {label}", defaultextension=extension,
                                            filetypes=[(label, "*" + extension)])
        if not path:
            return
        stale = snapshot is not self.last_result or self._solved_input_state != self._input_state()
        try:
            if format_ == "nbi_out":
                if stale and not messagebox.askokcancel(
                    "Export earlier solved result",
                    "This is an earlier solved result. NBI_OUT v1 has no field "
                    "for this notice. Export the earlier result?",
                    icon="warning", parent=self,
                ):
                    return
                if current_cache is None or current_cache[0] is not snapshot:
                    raise ValueError("The cached current diagnostic belongs to a different solved result.")
                export_nbi_out(snapshot.model, snapshot.op, scientific, path,
                               current=current_cache[1], options=options)
            else:
                export_scientific_result(scientific, path, format=format_, stale=stale,
                                         particle_balance=self._particle_balance(snapshot, scientific),
                                         fast_ions=self._fast_ions(snapshot, scientific),
                                         spectrum_radius=spectrum_radius, include_residence_samples=include_residence)
        except (OSError, ValueError, TypeError) as exc:
            self.scientific_view.feedback.configure(text="Export failed")
            messagebox.showerror("Scientific export failed", str(exc), parent=self)
            return
        self.scientific_view.feedback.configure(text="Exported")

    def _build_deposition_tab(self):
        tab = self.tv_op.tab("Beam")
        views = ctk.CTkFrame(tab, fg_color="transparent")
        views.pack(fill="x", pady=(2, 0))
        ctk.CTkLabel(views, text="View:").pack(side="left", padx=(4, 6))
        self.dep_view_var = ctk.StringVar(value="Geometry")
        ctk.CTkSegmentedButton(
            views, values=["Geometry", "Deposition and spectra"], variable=self.dep_view_var,
            command=lambda _: self._render_deposition(self.last_result) if self.last_result else None,
        ).pack(side="left")
        self.dep_fig, self.dep_canvas, holder = self._plot_area(tab, figsize=(9.5, 7.2))
        holder.pack(fill="both", expand=True)

    def _build_powerflow_tab(self):
        pf_tab = self.tv_op.tab("Power")
        pf_bar = ctk.CTkFrame(pf_tab, fg_color="transparent")
        pf_bar.pack(fill="x", pady=(2, 0))
        ctk.CTkLabel(pf_bar, text="View:").pack(side="left", padx=(4, 6))
        self.pf_view_var = ctk.StringVar(value="all")
        ctk.CTkSegmentedButton(
            pf_bar, values=["all", "waterfall", "sankey", "pie"], variable=self.pf_view_var,
            command=lambda _: self._render_powerflow(self.last_result) if self.last_result else None,
        ).pack(side="left")
        self.pf_fig, self.pf_canvas, holder = self._plot_area(pf_tab, figsize=(9.5, 6.2))
        self.pf_fig.set_layout_engine("constrained")
        holder.pack(fill="both", expand=True)

    def _build_profiles_tab(self):
        tab = self.tv_op.tab("Profiles")
        self.profile_view = ctk.CTkSegmentedButton(tab, values=["Plasma", "Fast Ions"],
                                                  command=self._switch_profile_view)
        self.profile_view.set("Plasma")
        self.profile_view.pack(anchor="w", padx=4, pady=3)
        self.prof_fig, self.prof_canvas, holder = self._plot_area(
            self.tv_op.tab("Profiles"), figsize=(13.5, 6.2))
        self.prof_fig.set_layout_engine("constrained")
        holder.pack(fill="both", expand=True)

    def _build_current_tab(self):
        tab = self.tv_op.tab("Current")
        self.current_readout = ctk.CTkLabel(
            tab, text="Run the operating point to evaluate current.",
            anchor="w", justify="left", wraplength=690,
        )
        self.current_readout.pack(fill="x", padx=8, pady=(4, 6))
        self.current_fig, self.current_canvas, holder = self._plot_area(tab, figsize=(9.5, 5.0))
        self.current_fig.set_layout_engine("constrained")
        holder.pack(fill="both", expand=True)

    def _build_rotation_tab(self):
        tab = self.tv_op.tab("Rotation")
        controls = ctk.CTkFrame(tab, fg_color="transparent")
        controls.pack(fill="x", padx=4, pady=3)
        self.rotation_plot_mode = ctk.StringVar(value="Radial profiles")
        self.rotation_plot_buttons = ctk.CTkSegmentedButton(
            controls, values=["Radial profiles", "R–Z map"], variable=self.rotation_plot_mode, state="disabled",
            command=lambda _: self._render_rotation(self.last_result))
        self.rotation_plot_selector = self.rotation_plot_buttons
        self.rotation_plot_selector.pack(side="left")
        self.kinetic_plot_menu = ctk.CTkOptionMenu(
            controls, variable=self.rotation_plot_mode, width=225,
            command=lambda _: self._render_rotation(self.last_result))
        self.distribution_points = {"Inboard −0.8": -.8, "Axis 0": 0., "Outboard +0.8": .8}
        self.distribution_selector = ctk.CTkSegmentedButton(
            tab, values=list(self.distribution_points),
            command=lambda _: self._render_rotation(self.last_result))
        self.distribution_selector.set("Outboard +0.8")
        self.orbit_worker = ThreadPoolExecutor(max_workers=1)
        self.orbit_result = None
        self.orbit_tasks = {}
        self.orbit_poll = None
        self.rotation_readout = ctk.CTkLabel(tab, text="Run the operating point to evaluate rotation.",
                                             anchor="w", justify="left", wraplength=790)
        self.rotation_readout.pack(fill="x", padx=8, pady=(4, 6))
        self.rotation_fig, self.rotation_canvas, holder = self._plot_area(tab, figsize=(9.5, 6.0))
        self.rotation_fig.set_layout_engine("constrained")
        holder.pack(fill="both", expand=True)

    def _render_manual_rotation(self, result):
        mean = result.op.v_phi_m_s
        try:
            profile = manual_rotation_profile(result.model.plasma, result.op)
        except ValueError as exc:
            self.rotation_readout.configure(text=f"Manual profile unavailable · {exc}")
            self.rotation_plot_selector.configure(state="disabled")
            self.rotation_canvas.draw_idle()
            return
        self.rotation_readout.configure(text=(
            f"Manual · Thermal mass mean ⟨vφ⟩ = {mean / 1e3:+.4g} km/s · "
            f"Axis = {profile.velocity_m_s[0] / 1e3:+.4g} km/s · "
            f"⟨Ti⟩ = {profile.mean_ti_keV:.4g} keV · Positive is co-current."
        ))
        ax = self.rotation_fig.add_subplot(111)
        if self.rotation_plot_mode.get() == "Mach number":
            ax.plot(profile.rho, profile.mach)
            ax.set_ylabel("Local toroidal Mach number")
        else:
            ax.plot(profile.rho, profile.velocity_m_s / 1e3, label="Manual vφ ∝ Ti", linewidth=2)
            ax.axhline(mean / 1e3, color="tab:orange", linestyle="--", label="Thermal mass mean")
            ax.set_ylabel("Toroidal velocity [km/s]")
            ax.legend(loc="best")
        ax.set(xlabel="Normalized volume radius ρ", xlim=(0, 1))
        ax.grid(alpha=.22)
        self.rotation_canvas.draw_idle()

    @staticmethod
    def _balance_readout(solution):
        info = solution["momentum_balance"]
        chi = info["diffusivity_m2_s"]
        tau = info["tau_phi_s"]
        torque = solution["samples"][0]["total_thermal_torque_Nm"]
        mode = f"τφ = {tau:.4g} s" if tau is not None else "Prescribed χφ"
        value = f"χφ = {chi:.4g} m²/s" if chi is not None else "χφ undetermined with zero drive"
        if "max_residual_Nm" in info:
            edge = solution["samples"][0]["edge_omega_rad_s"]
            return (f"1D balance · {mode} · Mean {value} · Edge {edge:+.4g} rad/s · NBI {torque:+.4g} N·m"
                    f" · Max shell residual {info['max_residual_Nm']:.2g} N·m")
        return f"1D Momentum balance · {mode} · {value} · NBI torque {torque:+.4g} N·m · Positive is co-current."

    def _render_transport(self, solution, reduced):
        row = solution["samples"][0]
        edges = solution["psi_n_edges"]
        (flows, losses), (particles, residual) = self.rotation_fig.subplots(2, 2, sharex=True)
        for key, title in (("diffusive", "Diffusion"), ("convective", "Convection"), ("pinch", "Pinch")):
            flows.plot(edges, row[f"outward_face_{key}_momentum_flux_Nm"], label=title)
        losses.plot(edges, cumulative_torque(solution)["net"], label="NBI")
        losses.plot(edges, row["enclosed_cx_braking_Nm"], label="CX")
        losses.plot(edges, row["enclosed_exit_torque_Nm"], label="Layer exits")
        losses.plot(edges, row["outward_face_momentum_flux_Nm"], "--", label="Net flux")
        for ax in (flows, losses):
            ax.legend(fontsize=8, loc="best", ncol=2)
        particles.plot(edges, np.asarray(row["outward_face_particle_rate_s"]) / 1.e21)
        residual.plot(solution["psi_n_centres"], solution["steady_shell_budget_residual_Nm"])
        for ax, title in ((flows, "Outward flux [N·m]"), (losses, "Enclosed torque [N·m]"),
                          (particles, "Net flow [10²¹ ions/s]"), (residual, "Shell residual [N·m]")):
            ax.set(xlim=(0, 1), ylabel=title)
            ax.axhline(0, color="0.5", linewidth=.6)
            ax.grid(alpha=.22)
        for ax in (particles, residual):
            ax.set_xlabel("Volume fraction ρ²" if reduced else "Normalized poloidal flux ψₙ")

    def _render_orbit_plot(self, result, *, balance):
        x = self.distribution_points[self.distribution_selector.get()]
        key = "balance" if balance else x
        if result is not self.orbit_result:
            for task in self.orbit_tasks.values():
                task.cancel()
            self.orbit_tasks.clear()
            self.orbit_result = result
        if key not in self.orbit_tasks:
            args = (result.model.plasma, result.op, result.rotation_settings, result.rotation_profile)
            if balance:
                task = self.orbit_worker.submit(radial_force_balance, *args)
            else:
                task = self.orbit_worker.submit(distribution_slice, *args, x)
            self.orbit_tasks[key] = task
        task = self.orbit_tasks[key]
        if balance:
            title = "Radial force balance · Fig. 3 · 512 velocities per point · Four nominal transits"
        else:
            figure = 1 if result.rotation_settings.source_mode == "analytic" and not result.rotation_settings.peaked_fraction else 7
            title = f"Fig. {figure} · x = {x:+g} · v = vT₀ · vR = 0 · Eight nominal transits"
        self.rotation_readout.configure(text=(
            f"{title} · Prescribed Eᵣ(a) = {result.rotation_settings.edge_er_V_m:+.4g} V/m"))
        ax = self.rotation_fig.add_subplot(111)
        if not task.done():
            ax.set_axis_off()
            ax.text(.5, .5, "Calculating full orbits…", ha="center", va="center")

            def poll():
                if task.done():
                    self._render_rotation(result)
                else:
                    self.orbit_poll = self.after(120, poll)

            self.orbit_poll = self.after(120, poll)
        else:
            try:
                data = task.result()
            except (OSError, subprocess.SubprocessError, ValueError, ArithmeticError) as exc:
                ax.set_axis_off()
                self.rotation_readout.configure(text=f"Orbit calculation unavailable · {exc}")
                del self.orbit_tasks[key]
            else:
                if balance:
                    self._plot_force_balance(ax, *data)
                else:
                    pitch, zero, prescribed = data
                    ax.plot(pitch, prescribed, lw=2, label="Prescribed Eᵣ")
                    ax.plot(pitch, zero, "--", lw=2, label="Zero Eᵣ")
                    ax.set(xlim=(-1, 1), xlabel="Toroidal velocity fraction vφ / v  (+ co-current)",
                           ylabel=r"$\bar f(\pi v_{T0}^2)^{3/2}/n_A$")
                    ax.legend()
                ax.grid(alpha=.22)
        self.rotation_canvas.draw_idle()

    @staticmethod
    def _plot_force_balance(ax, x, terms):
        labels = (r"$E_R$", r"$V_\phi B_Z$", r"$-V_Z B_\phi$",
                  r"$-(\nabla\cdot P)_R/(en)$")
        for values, label, marker in zip(terms, labels, ("s", "o", "^", "D")):
            ax.plot(x, values/1000, marker=marker, ms=4, label=label)
        ax.plot(x, terms.sum(axis=0)/1000, "k--", lw=2, label="Sum")
        ax.set(xlim=(-1, 1), xlabel="Inboard  ←  (R − R₀)/a  →  Outboard",
               ylabel="Radial force per charge [kV/m]")
        ax.legend(ncol=2, fontsize="small")

    def _render_surface_average(self, result):
        surface = result.rotation_profile["surface_average"]
        rho = surface["rho_volume"]
        velocity, field = self.rotation_fig.subplots(1, 2, sharex=True)
        curves = [
            ("zero_field_m_s", "Kinetic · zero field", "#006782", "-"),
            ("pressure_field_m_s", "Kinetic · pressure balance", "#464646", "--"),
            ("parra_m_s", "Parra intrinsic", "#b54233", "-"),
            ("parra_field_m_s", "Kinetic · Parra field", "#9c6c08", ":"),
        ]
        prescribed = np.any(surface["prescribed_V_m"])
        if prescribed:
            curves.append(("prescribed_m_s", "Prescribed field", "#6c52a0", "-."))
        for key, label, color, style in curves:
            if key in surface:
                velocity.plot(rho, np.asarray(surface[key], float)/1000, style,
                              color=color, lw=2, label=label)
        field.axhline(0, color="#006782", lw=1.5, label="Zero field")
        field.plot(rho, np.asarray(surface["pressure_V_m"], float)/1000, "--",
                   color="#464646", label="Pressure balance")
        if "parra_V_m" in surface:
            field.plot(rho, np.asarray(surface["parra_V_m"], float)/1000, ":",
                       color="#9c6c08", lw=2, label="Parra field")
        if prescribed:
            field.plot(rho, np.asarray(surface["prescribed_V_m"])/1000,
                       "-.", color="#6c52a0", label="Prescribed field")
        velocity.set_ylabel("Surface-averaged Vφ [km/s] · + co-current")
        field.set_ylabel("Outboard Eᵣ [kV/m] · + outward")
        for ax in (velocity, field):
            ax.set(xlim=(0, 1), xlabel="Volume radius √(V / Vedge)")
            ax.legend(fontsize="small")
            ax.grid(alpha=.22)
        note = "Parra uses the solved Ti profile and plasma current."
        if "parra_m_s" not in surface:
            note = "Parra requires a nonzero plasma current and a solved Ti profile."
        elif any(beam.power_MW > 0 for beam in result.model.beams):
            note = "Intrinsic reference on the heated background · Beam torque excluded."
        self.rotation_readout.configure(text=(
            "Stage 5 · Flux-surface averages · Pressure balance assumes zero vertical flow.\n"
            f"{note} Gaps indicate zero n or Ti, or a response ≥ 1."))
        self.rotation_canvas.draw_idle()

    def _render_kinetic_rotation(self, result):
        k = result.rotation_profile
        x = k["x"]
        share = result.rotation_settings.peaked_fraction
        mode = result.rotation_settings.source_mode
        source = f"Peaked share = {share:g}" if mode == "analytic" else KINETIC_LABELS[mode]
        gaps = k["velocity_supported"].count(False)
        note = (f" · {gaps} gaps (zero n or Ti, or large response)" if gaps else "")
        local = max((value for key in ("field_parameter", "density_parameter", "temperature_parameter",
                                       "gradient_parameter") for value in k[key] if value is not None), default=0.)
        diagnostic = f" · Max local response = {local:.3g}" if mode != "analytic" or share or result.rotation_settings.er_interior_V_m or k["geometry_mode"] == "mapped_current" else ""
        self.rotation_readout.configure(text=(
            f"Collisionless midplane · Eᵣ(a) = {result.rotation_settings.edge_er_V_m:+.4g} V/m · "
            f"{GEOMETRY_LABELS[k['geometry_mode']]} · κ = {k['elongation']:g}, δ = {k['triangularity']:g} · "
            f"q₀ = {k['q_axis']:.3g}, kinetic Ip = {k['plasma_current_A']/1e6:.3g} MA · {source}\n"
            f"Axis field response = {k['response_parameter']:.3g} · "
            f"Orbit scale q₀ρL/(κa) = {k['orbit_parameter']:.3g}{diagnostic} · Require ≪ 1.{note}"
        ))
        view = self.rotation_plot_mode.get()
        if view == "Surface average":
            self._render_surface_average(result)
            return
        if view in ("Distribution", "Force balance"):
            self._render_orbit_plot(result, balance=view == "Force balance")
            return
        if view == "Eᵣ and mapping":
            axes = self.rotation_fig.subplots(1, 2, sharex=True)
            axes[0].plot(x, np.asarray(k["radial_field_V_m"])/1000)
            axes[0].set_ylabel("Outward Eᵣ (kV/m)")
            axes[1].plot(x, np.abs(x), "--", label="r/a")
            axes[1].plot(x, k["source_radius"], label=k["source_coordinate"])
            axes[1].set_ylabel("Normalized source radius")
            axes[1].legend()
        elif view == "Magnetic geometry":
            axes = self.rotation_fig.subplots(1, 2, sharex=True)
            axes[0].plot(x, k["safety_factor"])
            axes[0].set_ylabel("Field-line safety factor |q|")
            axes[1].plot(x, k["poloidal_field_T"])
            axes[1].set_ylabel("Midplane |Bp| (T)")
        elif view == "Source flux":
            axes = self.rotation_fig.subplots(1, 2, sharex=True)
            flux = k["flux"]
            axes[0].plot(x, flux["phi_plus"], lw=2, label="Positive ions")
            axes[0].plot(x, flux["phi_minus"], "--", lw=2, label="Negative partners")
            axes[0].set_ylabel("Toroidal particle flux / (nA vT₀)")
            axes[1].plot(x, flux["phi_field"], lw=2, label="Field  (F₊ + F₋)/2")
            axes[1].plot(x, flux["phi_gradient"], "--", lw=2, label="Gradient  (F₊ − F₋)/2")
            axes[1].set_ylabel("Positive-ion contributions / (nA vT₀)")
            for ax in axes:
                ax.legend(fontsize="small")
        elif view == "Profiles and gradients":
            axes = self.rotation_fig.subplots(1, 2, sharex=True)
            t = np.asarray(k["source_ti_keV"])
            axes[0].plot(x, k["source_density"], lw=2, label="Fuel density")
            axes[0].plot(x, t/t[len(t)//2], "--", lw=2, label="Ion temperature")
            axes[0].set_ylabel("Initial profiles / axis values")
            for term, name, style in (("density", "Density", "-"), ("temperature", "Temperature", "--"),
                                      ("field", "Electric field", ":")):
                axes[1].plot(x, k["flux"]["phi_" + term], style, lw=2, label=name)
            axes[1].set_ylabel("Toroidal ion flux terms / (nA vT₀)")
            for ax in axes:
                ax.legend(fontsize="small")
        elif view == "Midplane flows":
            axes = self.rotation_fig.subplots(1, 2, sharex=True)
            for ax, key, drift, label in (
                (axes[0], "vphi_m_s", "exb_phi_m_s", "Toroidal, + co-current"),
                (axes[1], "vz_m_s", "exb_z_m_s", "Vertical, + upward"),
            ):
                ax.plot(x, np.asarray(k[key], dtype=float)/1000, lw=2, label="Positive ions")
                ax.plot(x, np.asarray(k[drift])/1000, "--", label="Local E × B")
                ax.set_ylabel(label + " [km/s]")
                ax.legend()
        else:
            axes = [self.rotation_fig.add_subplot(111)]
            if view == "Mach number":
                axes[0].plot(x, np.asarray(k["mach"], dtype=float))
                sound = "bulk" if mode == "analytic" else "source Ti, local Te"
                axes[0].set_ylabel(f"Toroidal Mach number ({sound})")
            else:
                axes[0].plot(x, k["trapped_fraction"])
                axes[0].set(ylabel="Trapped fraction of local isotropic pitches", ylim=(0, 1))
        for ax in axes:
            ax.set(xlim=(-1, 1), xlabel="Inboard  ←  (R − R₀)/a  →  Outboard")
            ax.axvline(0, color="0.5", lw=.7)
            ax.axhline(0, color="0.5", lw=.7)
            ax.grid(alpha=.22)
        self.rotation_canvas.draw_idle()

    def _render_rotation(self, result):
        if self.orbit_poll is not None:
            self.after_cancel(self.orbit_poll)
            self.orbit_poll = None
        self.distribution_selector.pack_forget()
        self.rotation_fig.clear()
        solution = result.rotation_profile if result is not None else None
        manual = (result is not None and result.op.feasible and result.model.plasma.rotation_model == "manual"
                  and result.rotation_settings is None and not result.parra_rotation)
        views = ["Radial profiles", "Mach number"] if manual else ["Radial profiles", "R–Z map"]
        balance = result is not None and isinstance(result.rotation_settings, MomentumBalanceSettings)
        reduced = balance and not hasattr(result.model, "equilibrium")
        if reduced:
            views = ["Radial profiles"]
        kinetic = result is not None and isinstance(result.rotation_settings, KineticRotationSettings)
        if kinetic:
            views = ["Midplane flows", "Surface average", "Mach number", "Trapped fraction", "Source flux",
                     "Distribution", "Force balance", "Magnetic geometry", "Eᵣ and mapping"]
            if result.rotation_settings.peaked_fraction:
                views.insert(0, views.pop(views.index("Source flux")))
            if result.rotation_settings.source_mode != "analytic":
                views.append("Profiles and gradients")
        elif solution is not None:
            if result.rotation_settings is not None and not reduced:
                views.append("Radial electric field")
            views.append("Mach number")
            if balance and result.rotation_settings.extensions.active:
                views.append("Transport")
        # The kinetic list exceeds the width of the tab on smaller displays.
        selector = self.kinetic_plot_menu if kinetic else self.rotation_plot_buttons
        if self.rotation_plot_selector is not selector:
            self.rotation_plot_selector.pack_forget()
            self.rotation_plot_selector = selector
            selector.pack(side="left")
        if list(self.rotation_plot_selector.cget("values")) != views:
            self.rotation_plot_selector.configure(values=views)
            if self.rotation_plot_mode.get() not in views:
                self.rotation_plot_selector.set(views[0])
        self.rotation_plot_selector.configure(state="normal" if manual or solution is not None else "disabled")
        if kinetic and solution is not None:
            if self.rotation_plot_mode.get() == "Distribution":
                self.distribution_selector.pack(before=self.rotation_readout, anchor="w", padx=4, pady=3)
            self._render_kinetic_rotation(result)
            return
        if manual:
            self._render_manual_rotation(result)
            return
        has_parra = result is not None and result.parra_rotation
        parra = has_parra and result.rotation_settings is None
        combined = has_parra and not parra
        label = "Native 1D + Parra" if combined else "Parra intrinsic" if parra else "Native 1D"
        if kinetic:
            label = "Kinetic (Sorokina)"
        if balance:
            label = "1D Momentum balance"
        if solution is None:
            message = "Run the operating point to evaluate rotation."
            if result is not None:
                model = result.model.plasma.rotation_model
                if result.rotation_error:
                    message = f"{label} · {result.rotation_error}"
                elif not result.op.feasible:
                    message = "Rotation is unavailable for this infeasible operating point."
                elif model == "off":
                    message = "Rotation is off. Choose a model in the Rotation section of the input rail."
                else:
                    label = "0D momentum balance"
                    message = f"{label} · vφ = {float(result.op.v_phi_m_s):+.4g} m/s (positive co-current)"
                    mach = toroidal_mach(result.model.plasma, result.op, result.op.v_phi_m_s)
                    if np.isfinite(mach):
                        message += f" · Toroidal Mach = {mach:+.4g}"
                    if model == "momentum_balance":
                        message += f" · Torque = {float(result.op.torque_total_Nm):+.4g} N·m"
            self.rotation_readout.configure(text=message)
            self.rotation_canvas.draw_idle()
            return

        self.rotation_readout.configure(text=(
            "Native 1D + Parra · Fixed-background superposition · Positive velocity is co-current."
            if combined else "Parra intrinsic · Hollow-profile scaling with zero edge velocity · Positive velocity is co-current."
            if parra else "Native 1D · Local torque from confined beam births · Positive rotation is co-current. "
            "Return-current torque and orbit redistribution are outside this source model."
        ))
        if balance:
            self.rotation_readout.configure(text=self._balance_readout(solution))
        row = solution["samples"][0]
        if self.rotation_plot_mode.get() == "Transport":
            self._render_transport(solution, reduced)
        elif self.rotation_plot_mode.get() == "Mach number":
            psi = np.r_[solution["psi_n_centres"], 1.0]
            omega = np.r_[row["omega_rad_s"], row["edge_omega_rad_s"]]
            model = result.model
            velocity = rotation_velocity(model, psi, omega)
            mach = toroidal_mach(model.plasma, result.op, velocity, rotation_radius(model, psi))
            ax = self.rotation_fig.add_subplot(111)
            ax.plot(psi, mach)
            ax.axhline(0, color="0.6", linewidth=0.6)
            ax.set(xlabel="Volume fraction ρ²" if reduced else "Normalized poloidal flux", ylabel="Toroidal Mach number", xlim=(0, 1))
            ax.grid(alpha=0.22)
            finite = mach[np.isfinite(mach)]
            peak = f" · Peak |Mφ| = {np.abs(finite).max():.4g}" if finite.size else ""
            self.rotation_readout.configure(text=f"θ-averaged vφ / ion sound speed · Positive is co-current{peak}")
        elif self.rotation_plot_mode.get() == "Radial electric field":
            ax = self.rotation_fig.add_subplot(111)
            field = solution.get("radial_electric_field")
            if field is None:
                ax.text(0.5, 0.5, solution.get("radial_electric_field_error", "Force balance unavailable"),
                        transform=ax.transAxes, ha="center", wrap=True)
                ax.set_axis_off()
            else:
                for key, title, style in (
                    ("pressure_V_m", "Ion pressure gradient", "--"),
                    ("toroidal_flow_V_m", "Toroidal flow", "-."),
                    ("poloidal_flow_V_m", "Poloidal flow", ":"),
                    ("total_V_m", "Total", "-"),
                ):
                    ax.plot(field["psi_n"], np.asarray(field[key]) / 1000, style, label=title)
                ax.axhline(0, color="0.6", linewidth=0.6)
                ax.set(xlabel="Normalized poloidal flux", ylabel="Eᵣ [kV/m]", xlim=(0, 1),
                       title="Main-ion force balance at the outboard midplane")
                ax.legend()
                ax.grid(alpha=0.22)
                self.rotation_readout.configure(text=(
                    f"Outward Eᵣ is positive · Edge Ωφ = {row['edge_omega_rad_s']:+.4g} rad/s · "
                    f"Beam torque power = {field['beam_torque_power_W']:+.4g} W"
                ))
        elif self.rotation_plot_mode.get() == "R–Z map":
            axes = self.rotation_fig.subplots(1, 1 if parra else 2, sharex=True, sharey=True, squeeze=False)[0]
            r, z, _ = result.poloidal_flux_grid
            equilibrium = result.model.equilibrium
            radius, height = r[None, :], z[:, None]
            velocity = project_velocity(equilibrium, solution, radius, height)
            maps = [(velocity, "Toroidal velocity", "m/s")]
            if not parra:
                psi = equilibrium.rho(radius, height)**2
                torque = np.ma.masked_invalid(np.interp(psi, solution["psi_n_edges"],
                                                         cumulative_torque(solution)["net"]))
                maps.append((torque, "Enclosed net beam torque", "N·m"))
            for ax, (values, title, units) in zip(axes, maps):
                limit = float(np.abs(values.compressed()).max(initial=0.0)) or 1.0
                image = ax.pcolormesh(r, z, values, shading="auto", cmap="RdBu_r", vmin=-limit, vmax=limit)
                self._draw_equilibrium_contours(ax, equilibrium, color="black", linestyle="--")
                self._draw_magnetic_axis(ax, equilibrium.axis)
                ax.plot(*equilibrium.boundary.contour(), color="black", linewidth=1, gid="plasma-boundary")
                ax.set(title=title, xlabel="R [m]", aspect="equal")
                self.rotation_fig.colorbar(image, ax=ax, label=f"[{units}]")
            axes[0].set_ylabel("Z [m]")
        else:
            (omega_ax, velocity_ax), (shear_ax, torque_ax) = self.rotation_fig.subplots(2, 2, sharex=True)
            psi = np.asarray(solution["psi_n_centres"])
            omega = np.asarray(row["omega_rad_s"])
            profile_psi = np.r_[psi, 1]
            profile_omega = np.r_[omega, row["edge_omega_rad_s"]]
            omega_ax.plot(profile_psi, profile_omega)
            mean_radius = rotation_velocity(result.model, profile_psi, np.ones_like(profile_psi))
            velocity_ax.plot(profile_psi, mean_radius * profile_omega, label="Total")
            if combined:
                velocity_ax.plot(profile_psi, mean_radius * row["beam_response_omega_rad_s"],
                                 "--", label="Native 1D response")
                velocity_ax.plot(profile_psi, mean_radius * row["intrinsic_omega_rad_s"],
                                 ":", label="Parra intrinsic")
                velocity_ax.legend(loc="best", fontsize=8)
            shear_ax.plot((psi[1:] + psi[:-1]) / 2, np.diff(omega) / np.diff(psi))
            if parra:
                torque_ax.plot(profile_psi, row["ion_temperature_keV"])
                fourth_label = "Ion temperature [keV]"
            else:
                for direction, values in cumulative_torque(solution).items():
                    style = {"color": "black", "linestyle": "--"} if direction == "net" else {}
                    torque_ax.plot(solution["psi_n_edges"], values, label=direction.capitalize(), **style)
                torque_ax.legend(loc="best")
                fourth_label = "Cumulative torque [N·m]"
            for ax, label in ((omega_ax, "Ωφ [rad/s]"), (velocity_ax, "θ-averaged vφ [m/s]"),
                              (shear_ax, "dΩφ/d(ρ²) [rad/s]" if reduced else "dΩφ/dψₙ [rad/s]"), (torque_ax, fourth_label)):
                ax.set_ylabel(label)
                ax.set_xlim(0, 1)
                ax.axhline(0, color="0.5", linewidth=.6)
                ax.grid(alpha=.22)
            for ax in (shear_ax, torque_ax):
                ax.set_xlabel("Volume fraction ρ²" if reduced else "Normalized poloidal flux ψₙ")
        self.rotation_canvas.draw_idle()

    def _build_fusion_tab(self):
        tab = self.tv_op.tab("Fusion")
        self.fusion_view = ctk.StringVar(value="Fusion power")
        ctk.CTkSegmentedButton(
            tab, values=["Fusion power", "Neutron source and first wall"], variable=self.fusion_view,
            command=lambda _: self._render_fusion(self.last_result) if self.last_result else None,
        ).pack(anchor="w", padx=4, pady=3)
        self.fusion_fig, self.fusion_canvas, holder = self._plot_area(tab, figsize=(7.5, 7.0))
        holder.pack(fill="both", expand=True)

    def _build_scan_tab(self):
        self._build_scan(self.tv_scan.tab("Scan"))

    def _build_summary_tab(self):
        self.sum_fig, self.sum_canvas, holder = self._plot_area(self.tv_scan.tab("Summary"), figsize=(11, 8))
        self.sum_fig.set_layout_engine("constrained")
        holder.pack(fill="both", expand=True)

    def _plot_area(self, parent, figsize=(7.5, 5.5)):
        """Build a figure + canvas + toolbar inside a holder frame.

        The holder is returned unplaced; the caller pack()s or grid()s it.
        """
        holder = ctk.CTkFrame(parent, fg_color="transparent")
        fig = Figure(figsize=figsize, dpi=100)
        canvas = FigureCanvasTkAgg(fig, master=holder)
        toolbar = NavigationToolbar2Tk(canvas, holder, pack_toolbar=False)
        toolbar.update()
        toolbar.pack(side="bottom", fill="x")
        canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        return fig, canvas, holder

    def _build_dashboard(self, parent):
        frame = ScrollFrame(parent)
        frame.pack(fill="both", expand=True)
        frame.grid_columnconfigure(1, weight=1)
        self.dash_values: dict[str, ctk.CTkLabel] = {}
        for row, (label, key) in enumerate(self.DASH_ROWS):
            ctk.CTkLabel(frame, text=label, anchor="w").grid(
                row=row, column=0, padx=10, pady=3, sticky="w")
            value = ctk.CTkLabel(frame, text="—", anchor="w",
                                 font=ctk.CTkFont(size=13, weight="bold"))
            value.grid(row=row, column=1, padx=10, pady=3, sticky="w")
            self.dash_values[key] = value

    def _build_assumptions(self, parent):
        self.assump_rotation_links = ctk.CTkFrame(parent, fg_color="transparent")
        self.assump_box = ctk.CTkTextbox(parent, wrap="word", font=ctk.CTkFont(family="monospace", size=12))
        self.assump_box.pack(fill="both", expand=True, padx=6, pady=6)

    def _render_assumption_rotation_links(self, result):
        frame = self.assump_rotation_links
        for child in frame.winfo_children():
            child.destroy()
        groups = self._rotation_reference_keys(
            result.model, native_rotation=result.rotation_settings is not None,
            parra_rotation=result.parra_rotation,
            kinetic_rotation=isinstance(result.rotation_settings, KineticRotationSettings))
        if not groups:
            frame.pack_forget()
            return

        captions = {"rotation_desktop": "Rotation guide", "rotation_native": "Native 1D solver",
                    "rotation_sorokina": "Sorokina paper", "rotation_parra": "Parra paper", "wesson": "Wesson", "stix": "Stix"}
        for key in dict.fromkeys(key for keys in groups.values() for key in keys):
            url = REFERENCES[key][1]
            ctk.CTkButton(frame, text=captions[key], width=95,
                          command=lambda target=url: webbrowser.open(target)).pack(side="left", padx=(0, 6))
        frame.pack(before=self.assump_box, anchor="w", padx=6, pady=(6, 0))

    def _build_scan(self, parent):
        parent.grid_columnconfigure(1, weight=1)
        parent.grid_rowconfigure(0, weight=1)
        left = ctk.CTkFrame(parent, fg_color="transparent")
        left.grid(row=0, column=0, sticky="ns", padx=6, pady=6)
        ctk.CTkLabel(left, text="n_e scan", font=ctk.CTkFont(size=15, weight="bold")).pack(pady=6)
        self.observable_var = ctk.StringVar(value=list(self.DISPLAY_GROUPS)[0])
        ctk.CTkOptionMenu(left, variable=self.observable_var, values=list(self.DISPLAY_GROUPS),
                          command=lambda _: self._render_scan_plot()).pack(pady=6)
        self.scan_equip_label = ctk.CTkLabel(
            left, text="", anchor="w", justify="left", wraplength=270,
            font=ctk.CTkFont(size=12, weight="bold"))
        self.scan_equip_label.pack(pady=(0, 0), fill="x", padx=6)
        self.scan_alpha_label = ctk.CTkLabel(
            left, text="", anchor="w", justify="left", wraplength=270,
            font=ctk.CTkFont(size=12, weight="bold"))
        self.scan_alpha_label.pack(pady=(0, 4), fill="x", padx=6)
        self.scan_text = ctk.CTkTextbox(left, width=280, height=410, wrap="word")
        self.scan_text.pack(pady=8, fill="y")
        self.scan_fig, self.scan_canvas, holder = self._plot_area(parent, figsize=(8, 6))
        holder.grid(row=0, column=1, sticky="nsew", padx=6, pady=6)

    # ----------------------------------------------------------------- modes
    def _set_mode(self, mode: str):
        # CTkBaseClass remembers each widget's last grid(**kwargs) call and
        # replays it whenever ctk.set_widget_scaling() runs (to rescale
        # padding/size in those kwargs) -- but grid_remove() doesn't clear
        # that memory the way grid_forget() does. So a tabview hidden with
        # grid_remove() silently reappears the next time the zoom button is
        # pressed. grid_forget() (paired with an explicit re-grid() here,
        # since forget -- unlike remove -- doesn't remember placement) keeps
        # a hidden tabview hidden across a scale change.
        self.mode = mode
        if mode == "Scan":
            self.tv_op.grid_forget()
            self.tv_scan.grid(row=1, column=0, sticky="nsew")
            self._on_result_tab_shown(self.tv_scan.get())
        else:
            self.tv_scan.grid_forget()
            self.tv_op.grid(row=1, column=0, sticky="nsew")
            self._on_result_tab_shown(self.tv_op.get())

    # ------------------------------------------------------------ ui scale
    def _zoom_btn_text(self) -> str:
        return f"Aa {int(round(UI_SCALES[self._ui_scale_idx] * 100))}%"

    def _apply_ui_scale(self, rerender: bool = True):
        scale = UI_SCALES[self._ui_scale_idx]
        ctk.set_widget_scaling(scale)
        matplotlib.rcParams["font.size"] = _BASE_MPL_FONT_SIZE * scale
        if hasattr(self, "zoom_btn"):
            self.zoom_btn.configure(text=self._zoom_btn_text())
        if not rerender or self.last_result is None:
            return
        # Redrawing every built plot tab on each zoom click was the cause of
        # the window appearing to "freeze" after zooming (each matplotlib
        # figure's text has to be re-laid-out at the new font size). Redraw
        # only the tab actually on screen right now; the rest are marked
        # dirty and get redrawn lazily, one at a time, the next time each is
        # actually shown (see _on_result_tab_shown).
        self._render_dashboard(self.last_result)
        visible = self._current_visible_tab()
        self._zoom_dirty_tabs |= self._built_tabs
        if visible in self._built_tabs:
            self._zoom_dirty_tabs.discard(visible)
            self._tab_renderers[visible](self.last_result)

    def _cycle_ui_scale(self):
        self._ui_scale_idx = (self._ui_scale_idx + 1) % len(UI_SCALES)
        self._apply_ui_scale()

    # ------------------------------------------------------------- run/solve
    def _apply_inputs(self, model, *, allow_unset=False, inactive_fallbacks=None) -> list[str]:
        """Validate rail values and map them into a fresh solver model."""
        errors: list[str] = []
        plasma = model.plasma
        defaults = self.MODEL_PRESETS["defaults"]
        for field, value in defaults["plasma"].items():
            setattr(plasma, field, value)

        def number(key, label, *, active=True, low=None, high=None, strict_low=False,
                   strict_high=False, magnitude=False, blank=None):
            raw = self.entries[key].get().strip()
            if not raw:
                if active and not allow_unset and blank is None:
                    errors.append(f"{label} is required")
                return blank
            try:
                value = float(raw)
            except ValueError:
                value = float("nan")
            if not np.isfinite(value):
                if active:
                    errors.append(f"{label} must be a finite number")
                return None
            test = abs(value) if magnitude else value
            below = low is not None and (test < low or (strict_low and test == low))
            above = high is not None and (test > high or (strict_high and test == high))
            if below or above:
                if active:
                    if low is not None and high is not None and not (strict_low or strict_high):
                        bounds = f"be between {low:g} and {high:g} inclusive"
                    else:
                        limits = []
                        if low is not None:
                            limits.append(f"{'>' if strict_low else '≥'} {low:g}")
                        if high is not None:
                            limits.append(f"{'<' if strict_high else '≤'} {high:g}")
                        bounds = "be " + " and ".join(limits)
                    errors.append(f"{label} must {bounds}")
                elif inactive_fallbacks is not None:
                    inactive_fallbacks.append(label)
                return None
            return value

        def assign(target, prefix, field, label, **rules):
            value = number(f"{prefix}.{field}", label, **rules)
            if value is not None:
                setattr(target, field, value)
            return value

        def power(target, prefix, field, label):
            # A blank source power means off. Check the conversion to watts too.
            value = number(f"{prefix}.{field}", label, low=0.0, blank=0.0)
            if value is not None and not np.isfinite(value * 1.0e6):
                errors.append(f"{label} is too large to represent in watts")
                return None
            if value is not None:
                setattr(target, field, value)
            return value

        ee_mode, ei_mode = CONFINEMENT_MODES[self.confinement_var.get()]
        plasma.tau_Ee_mode, plasma.tau_Ei_mode = ee_mode, ei_mode
        plasma.enable_orbit_loss = bool(self.orbit_var.get())
        plasma.orbit_model = ORBIT_MODELS[self.orbit_model_var.get()]
        plasma.profile_averaging = bool(self.profile_var.get())
        plasma.enable_equipartition = bool(self.equip_var.get())
        plasma.alpha_heating = bool(self.alpha_var.get())
        plasma.cx_model = CX_MODELS[self.cx_model_var.get()]
        rotation_mode = ROTATION_MODELS[self.rotation_model_var.get()]
        plasma.rotation_model = "off" if rotation_mode in (*BALANCE_MODES, "kinetic", "native_1d", "parra_intrinsic", "native_1d_parra") else rotation_mode
        if rotation_mode in BALANCE_MODES:
            try:
                extensions = _transport_settings(self.entries, self.particle_convection_var.get(), allow_unset=allow_unset)
                number("rotation.edge_omega_rad_s", "Edge rotation", active=not extensions.slip_length_m)
            except ValueError as exc:
                errors.append(str(exc))
            if rotation_mode == "balance_1d_chi":
                number("rotation.diffusivity_m2_s", "Momentum diffusivity", low=0., strict_low=True)
        elif rotation_mode == "kinetic":
            number("rotation.edge_er_V_m", "Kinetic edge Eᵣ (V/m)")
            try:
                _interior_field(self.kinetic_er_var.get())
            except ValueError as exc:
                errors.append(str(exc))
            analytic = KINETIC_SOURCES[self.kinetic_source_var.get()] == "analytic"
            number("rotation.peaked_fraction", "Peaked source share", active=analytic, low=0., high=1.)
            if not analytic and not plasma.profile_averaging and not allow_unset:
                errors.append("Enable profile averaging for the kinetic profile controls")
        elif rotation_mode in ("native_1d", "native_1d_parra"):
            use_er = bool(self.entries["rotation.edge_er_V_m"].get().strip())
            for label, field, _ in ROTATION_FIELDS:
                number(f"rotation.{field}", label,
                       active=field != "edge_omega_rad_s" or not use_er,
                       low=0.0 if field == "diffusivity_m2_s" else None,
                       strict_low=field == "diffusivity_m2_s",
                       blank=0.0 if field == "edge_er_V_m" else None)
        plasma.enable_beam_beam = bool(self.beam_beam_var.get())
        plasma.cm_energy_correction = bool(self.cm_energy_var.get())
        if plasma.enable_equipartition and ei_mode in ("neoclassical", "neoclassical_arbA"):
            errors.append("Equipartition with neoclassical ion confinement is unsupported")

        fuel_fields = ("hydrogen_fraction", "deuterium_fraction", "tritium_fraction")
        geometry_rules = {
            "major_radius": dict(low=0.0, strict_low=True),
            "minor_radius": dict(low=0.0, strict_low=True),
            "elongation": dict(low=0.0, strict_low=True),
            "triangularity": dict(low=-1.0, high=1.0, strict_low=True, strict_high=True),
            "effective_charge": dict(low=1.0),
            "central_density": dict(low=0.0, strict_low=True),
            "n_e_min": dict(low=0.0, strict_low=True),
            "n_e_max": dict(low=0.0, strict_low=True),
            "density_peaking": dict(active=plasma.profile_averaging, low=0.0),
            "temp_peaking": dict(active=plasma.profile_averaging, low=0.0),
            "temp_peaking_i": dict(active=plasma.profile_averaging),
        }
        entered = {}
        for label, field, _ in self.PLASMA_FIELDS:
            if field in fuel_fields:
                entered[field] = number(f"plasma.{field}", label, low=0.0, high=1.0)
            elif field in ("toroidal_field", "plasma_current_MA"):
                bt = field == "toroidal_field"
                value = number(f"plasma.{field}", "B0 magnitude [T]" if bt else "Ip magnitude [MA]",
                               low=0.01 if bt else 0.001, high=25.0 if bt else 50.0, magnitude=True)
                if value is not None:
                    sign = -1.0 if value < 0.0 else 1.0
                    if bt:
                        plasma.toroidal_field, plasma.bt_sign = abs(value), sign
                    else:
                        plasma.plasma_current, plasma.ip_sign = abs(value) * 1.0e6, sign
            else:
                entered[field] = assign(plasma, "plasma", field, label, **geometry_rules.get(field, {}))

        major, minor = entered["major_radius"], entered["minor_radius"]
        if major is not None and minor is not None:
            if minor >= major:
                errors.append("Minor radius a must be smaller than major radius R0")
            post = entered["centrepost_radius"]
            if post is not None and post >= major + minor:
                errors.append("Centre-post radius must be smaller than R0 + a")
        scan_min, scan_max = entered["n_e_min"], entered["n_e_max"]
        if scan_min is not None and scan_max is not None and scan_max <= scan_min:
            errors.append("Scan n_e max must be greater than scan n_e min")

        fuel = tuple(entered[field] for field in fuel_fields)
        if None not in fuel:
            total = sum(fuel)
            if total == 0.0:
                errors.append("H/D/T fractions cannot all be zero")
            elif fuel[0] > 0.0 and abs(total - 1.0) > 1e-4:
                errors.append("H/D/T fractions must sum to 1 within 0.0001 when H is present")
            else:
                for field, fraction in zip(fuel_fields, fuel):
                    setattr(plasma, field, fraction / total)

        assign(plasma, "plasma", "tauE_e", "Fixed tauE,e [s]", active=ee_mode == "fixed", low=1e-6)
        assign(plasma, "plasma", "tauE_i", "Fixed tauE,i [s]", active=ei_mode == "fixed", low=1e-6)
        assign(plasma, "plasma", "tauE_enhancement", "Confinement enhancement h",
               active=(ee_mode, ei_mode) != ("fixed", "fixed"), low=-0.5, high=1.5)
        assign(plasma, "plasma", "q0", "Assumed q0", low=0.3, high=20.0)
        assign(plasma, "plasma", "delayed_loss_factor", "Delayed orbit loss k",
               active=plasma.enable_orbit_loss, low=0.0, high=3.0)
        assign(plasma, "models", "f_alpha", "Confined alpha fraction", active=plasma.alpha_heating,
               low=0.0, high=1.0)
        for field, label, mode, high in (
            ("cx_loss_fraction", "CX loss fraction", "manual_fraction", 1.0),
            ("cx_n0_over_ne", "CX n0/ne (manual)", "manual_n0", None),
            ("cx_n0_lcfs_over_ne", "CX n0_LCFS/ne (penetration)", "penetration", None),
        ):
            assign(plasma, "models", field, label, active=plasma.cx_model == mode, low=0.0, high=high)
        assign(plasma, "models", "manual_v_phi_m_s", "Mean ⟨vφ⟩ [m/s]",
               active=plasma.rotation_model == "manual")
        assign(plasma, "models", "tau_phi_over_tauEi", "Momentum confinement tau_phi/tauE,i",
               active=rotation_mode in ("momentum_balance", "balance_1d_tau"), low=0.0, strict_low=True)

        ecrh = power(plasma, "aux", "p_ecrh_MW", "ECRH power [MW]")
        icrh = power(plasma, "aux", "p_icrh_MW", "ICRH power [MW]")
        assign(plasma, "aux", "ecrh_f_e", "ECRH electron fraction", active=ecrh is not None and ecrh > 0,
               low=0.0, high=1.0)
        icrh_active = icrh is not None and icrh > 0.0
        fe = assign(plasma, "aux", "icrh_f_e", "ICRH electron fraction", active=icrh_active, low=0.0, high=1.0)
        fi = assign(plasma, "aux", "icrh_f_i", "ICRH ion fraction", active=icrh_active, low=0.0, high=1.0)
        if icrh_active and fe is not None and fi is not None and abs(fe + fi - 1.0) > 1e-4:
            errors.append("ICRH electron and ion fractions must sum to 1 within 0.0001")

        for beam_index, beam in enumerate(model.beams):
            prefix, label = f"beam{beam_index}", f"NBI-{beam_index + 1}"
            beam_power = power(beam, prefix, "power_MW", f"{label} power [MW]")
            active = beam_power is not None and beam_power > 0.0
            beam.shine_through_model = SHINE_LABEL_TO_MODEL[getattr(self, f"shine_var_{beam_index}").get()]
            beam.co_current = getattr(self, f"beam_dir_var_{beam_index}").get() == "co"
            species = self.entries[f"{prefix}.species"].get().strip().upper() or "D"
            if species in ("H", "D", "T"):
                beam.species = species
            elif active:
                errors.append(f"{label} species must be H, D or T")
            # The library still includes off beamlines in its component lists.
            # Keep valid stored values and fall back to a safe energy and aim if unset.
            assign(beam, prefix, "beam_energy_keV", f"{label} energy [keV]", active=active,
                   low=0.0, strict_low=True)
            beam.tangent_R_m = plasma.major_radius
            assign(beam, prefix, "tangent_R_m", f"{label} tangent R [m]", active=active, low=0.0)
            assign(beam, prefix, "tangent_Z_m", f"{label} tangent Z [m]", active=active)
            assign(beam, prefix, "manual_shine_through_fraction", f"{label} manual shine-through",
                   active=active and beam.shine_through_model == "manual", low=0.0, high=1.0)
            for field, what, units, low, high in (
                ("beam_width_m", "aperture width", "m", 0.0, 10.0),
                ("beam_height_m", "aperture height", "m", 0.0, 10.0),
                ("vertical_angle_deg", "vertical tilt", "deg", -80.0, 80.0),
            ):
                assign(beam, prefix, field, f"{label} {what} [{units}]", active=active, low=low, high=high)
            shares = tuple(number(f"{prefix}.{field}", f"{label} {what}", active=active, low=0.0, high=100.0)
                           for what, field in BEAM_SHARE_FIELDS)
            if None not in shares:
                if 99.99 <= sum(shares) <= 100.01:
                    beam.energy_fractions = tuple(share / 100.0 for share in shares)
                elif active:
                    errors.append(f"{label} energy shares must sum to 100% within 0.01 percentage points")
                elif inactive_fallbacks is not None:
                    inactive_fallbacks.append(f"{label} energy shares")
        if rotation_mode == "parra_intrinsic" and any(beam.power_MW > 0 for beam in model.beams):
            errors.append("Set both NBI powers to zero for Parra intrinsic rotation")
        return errors

    # -------------------------------------------------------- edit indicators
    def _snapshot_inputs(self):
        self._applied_snapshot = {k: e.get() for k, e in self.entries.items()}
        self._refresh_dirty()

    def _mark_dirty(self, key: str):
        entry = self.entries[key]
        dirty = entry.get() != self._applied_snapshot.get(key)
        entry.configure(border_color="#c0504d" if dirty else self._entry_border_default)
        self._update_dirty_hint()

    def _refresh_dirty(self):
        for key in self.entries:
            self._mark_dirty(key)

    def _dirty_keys(self):
        return [k for k, e in self.entries.items() if e.get() != self._applied_snapshot.get(k)]

    def _update_dirty_hint(self):
        stale = self._refresh_result_input_notice()
        if self._running:
            return
        n = len(self._dirty_keys())
        if stale:
            self.status.configure(text="Inputs changed — press Run", text_color="#d98b00")
        elif n:
            self.status.configure(text=f"{n} edited input(s) — press Run", text_color="#d98b00")
        elif (self.status.cget("text").endswith("press Run")
              or self.status.cget("text").startswith("Invalid: ")):
            self.status.configure(text="Ready", text_color="gray")

    def _highlight_active_preset(self):
        self.machine_name_var.set(self.active_device)
        for name, btn in [(None, self.new_machine_btn), *self.preset_buttons.items()]:
            active = name == self._original_preset
            btn.configure(fg_color="#2f7d32" if active else self._preset_fg_default,
                          hover_color="#276b2a" if active else self._preset_hover_default)

    def _run(self, *, feedback_fit=None):
        if self._running:
            return
        # Build the next solve from the rail and preset defaults. The last
        # solved model remains the snapshot used by result tabs and exports.
        model = HotJassModel()
        errors = self._apply_inputs(model)
        try:
            particle_settings = self._particle_settings()
        except (ValueError, OverflowError) as exc:
            errors.append(str(exc))
        if errors:
            self._refresh_dirty()
            self.status.configure(text="Invalid: " + ", ".join(errors), text_color="#c0504d")
            return False
        rotation_settings = None
        rotation_mode = ROTATION_MODELS[self.rotation_model_var.get()]
        parra_rotation = rotation_mode in ("parra_intrinsic", "native_1d_parra")
        if rotation_mode in BALANCE_MODES:
            infer = rotation_mode == "balance_1d_tau"
            extensions = _transport_settings(self.entries, self.particle_convection_var.get())
            rotation_settings = MomentumBalanceSettings(
                tau_phi_over_tauEi=model.plasma.tau_phi_over_tauEi if infer else None,
                diffusivity_m2_s=None if infer else float(self.entries["rotation.diffusivity_m2_s"].get()),
                edge_omega_rad_s=0. if extensions.slip_length_m else float(self.entries["rotation.edge_omega_rad_s"].get()),
                extensions=extensions,
            )
        elif rotation_mode == "kinetic":
            mode = KINETIC_SOURCES[self.kinetic_source_var.get()]
            rotation_settings = KineticRotationSettings(
                er_interior_V_m=_interior_field(self.kinetic_er_var.get()),
                geometry_mode=KINETIC_GEOMETRIES[self.kinetic_geometry_var.get()],
                edge_er_V_m=float(self.entries["rotation.edge_er_V_m"].get()), source_mode=mode,
                peaked_fraction=float(self.entries["rotation.peaked_fraction"].get()) if mode == "analytic" else 0.)
        elif rotation_mode in ("native_1d", "native_1d_parra"):
            values = {field: self.entries[f"rotation.{field}"].get().strip()
                      for _, field, _ in ROTATION_FIELDS}
            edge_er = values["edge_er_V_m"]
            rotation_settings = NativeRotationSettings(
                diffusivity_m2_s=float(values["diffusivity_m2_s"]),
                pinch_m_s=float(values["pinch_m_s"]),
                edge_omega_rad_s=0.0 if edge_er else float(values["edge_omega_rad_s"]),
                edge_er_V_m=float(edge_er) if edge_er else None,
                poloidal_velocity_m_s=float(values["poloidal_velocity_m_s"]),
            )
        if (parra_rotation or isinstance(rotation_settings, NativeRotationSettings)) and feedback_fit is None:
            if self.equilibrium_var.get() == DEFAULT_EQUILIBRIUM:
                self.equilibrium_var.set("Analytical Miller")
        self._snapshot_inputs()
        self._running_input_state = self._input_state()
        self._running = True
        self._refresh_result_input_notice()
        self.status.configure(text="Running…", text_color="gray")
        self._configure_run_buttons(state="disabled", text="⏳  Running…",
                                    fg_color="#c0504d", hover_color="#c0504d")
        threading.Thread(target=self._worker,
                         args=(model, self.active_device, self.mode, self._original_preset, particle_settings,
                               self._fast_ion_settings(), self.equilibrium_var.get(), feedback_fit, rotation_settings,
                               parra_rotation),
                         daemon=True).start()
        self.after(80, self._poll_result)
        return True

    def _worker(self, model, device, mode, original_preset, particle_settings, fast_ion_settings,
                equilibrium=DEFAULT_EQUILIBRIUM, feedback_fit=None, rotation_settings=None, parra_rotation=False):
        try:
            point_model = (solve_feedback_model(model, feedback_fit) if feedback_fit is not None
                           else operating_point_model(model, EQUILIBRIUM_MODELS[equilibrium]))
            # Extreme temperatures can take the shared Bosch–Hale fit outside
            # its real-valued domain. Keep its NaNs for the applicability
            # diagnostics, without emitting a NumPy warning on every scan point.
            with np.errstate(invalid="ignore"):
                scan = model.density_scan()
                op = point_model.operating_point()
                summary = model.summary() if point_model is model else point_model.point_summary(op)
            # v0.9.0 exports useful birth power and net heating for the scan.
            # Their balance gives the delayed loss without a second solve.
            delayed = scan["P_useful"] - (scan["P_e"] + scan["P_i"])
            scan["P_delayed"] = np.where(np.abs(delayed) < 1e-12, 0.0, delayed)
            scan["P_lost_total"] = scan["P_lost"] + scan["P_delayed"]
            rotation_profile, rotation_error = None, ""
            try:
                if parra_rotation and rotation_settings is not None:
                    rotation_profile = solve_combined_rotation(point_model, op, rotation_settings)
                elif parra_rotation:
                    rotation_profile = solve_parra_rotation(point_model, op)
                elif rotation_settings is not None:
                    rotation_profile = solve_operating_point_rotation(
                        point_model, op, rotation_settings,
                        particle_confinement_multiplier=particle_settings.confinement_multiplier)
            except (ValueError, ArithmeticError, ModuleNotFoundError) as exc:
                rotation_error = str(exc)
            result = Result(
                ok=True, op=op, scan=scan, summary=summary,
                rotation_settings=rotation_settings, rotation_profile=rotation_profile, rotation_error=rotation_error,
                parra_rotation=parra_rotation,
                volume_m3=point_model.plasma_volume(), model=point_model, device=device, mode=mode,
                original_preset=original_preset, particle_settings=particle_settings, fast_ion_settings=fast_ion_settings,
                equilibrium=equilibrium, beam_feedback_fit=feedback_fit, input_plasma=model.plasma,
            )
        except Exception as exc:  # surface, don't crash the UI thread
            result = Result(ok=False, error=f"{type(exc).__name__}: {exc}\n\n{traceback.format_exc()}")
        self._result_queue.put(result)

    def _poll_result(self):
        try:
            result = self._result_queue.get_nowait()
        except queue.Empty:
            self.after(80, self._poll_result)
            return
        self._running = False
        self._render(result)

    def _render(self, result: Result):
        self._configure_run_buttons(state="normal", text="▶  Run",
                                    fg_color=self._run_btn_fg, hover_color=self._run_btn_hover)
        if not result.ok:
            self._running_input_state = None
            self.status.configure(text="Error — see Assumptions tab", text_color="#c0504d")
            self.assump_box.delete("1.0", "end")
            self.assump_box.insert("end", "LATEST RUN FAILED\n\n" + result.error)
            if self.last_result is not None:
                self.assump_box.insert("end", "\n\nPREVIOUS CALCULATION\n\n" + self._assess(self.last_result))
            self._refresh_result_input_notice()
            return
        # Keep inputs and solver rows paired until the next result is ready.
        self.model = result.model
        if result is not self.last_result:
            self._current_cache = None
            self._scientific_cache = None
            self._particle_cache = None
            self._fast_ion_cache = None
            if "Current" in self._built_tabs:
                # Results may prepare the diagnostic before Current is shown.
                self._zoom_dirty_tabs.add("Current")
        self.last_result = result
        if "Track" in self._built_tabs:
            self.ion_track_view.update_snapshot()
        if "Equilibrium" in self._built_tabs:
            self.beam_feedback_view.invalidate()
        for button in self.result_export_buttons:
            button.configure(state="normal")
        if self._running_input_state is not None:
            self._solved_input_state = self._running_input_state
            self._running_input_state = None
        self.scan = result.scan
        op = result.op
        self.status.configure(
            text="Done" if op.feasible else "Done — infeasible operating point (see details)",
            text_color="gray" if op.feasible else "#c0504d",
        )
        if not op.feasible:
            reason = op.infeasible_reason or (
                "The solver returned an infeasible operating point but gave no detail "
                "(e.g. an inner temperature root-find failed to converge). Try a larger "
                "tau_E, lower beam power, or a higher central n_e.")
            if reason != self._last_infeasible_key:
                self._last_infeasible_key = reason
                messagebox.showwarning(
                    "HI-FNS — infeasible operating point",
                    "No self-consistent operating point at the central density:\n\n"
                    + reason + "\n\n(Full text is also on the Assumptions tab.)",
                    parent=self)
        else:
            self._last_infeasible_key = None
        if self._refresh_result_input_notice():
            self.status.configure(text="Inputs changed — press Run", text_color="#d98b00")
        self._render_dashboard(result)
        visible = self._current_visible_tab()
        for name in ("Beam", "Power", "Profiles", "Rotation", "Fusion", "Scan", "Summary"):
            if name in self._built_tabs:
                if ((name == "Profiles" and visible != name and self.profile_view.get() == "Fast Ions")
                        or (name == "Beam" and visible != name and self.dep_view_var.get() == "Deposition and spectra")
                        or (name == "Rotation" and visible != name)):
                    self._zoom_dirty_tabs.add(name)
                    continue
                self._tab_renderers[name](result)
        self.assump_box.delete("1.0", "end")
        self.assump_box.insert("end", self._assess(result))
        self._render_assumption_rotation_links(result)
        if visible in ("Current", "Results") and visible in self._built_tabs:
            self._zoom_dirty_tabs.discard(visible)
            self._tab_renderers[visible](result)
        self._render_references()

    def _render_scan_tab(self, result: Result):
        eq_on = self.model.plasma.enable_equipartition
        self.scan_equip_label.configure(
            text=("●  e-i equipartition: ON  (Te, Ti coupled)" if eq_on
                  else "○  e-i equipartition: off  (Te, Ti independent)"),
            text_color=("#2f7d32" if eq_on else "gray"))
        al_on = self.model.plasma.alpha_heating
        self.scan_alpha_label.configure(
            text=(f"●  alpha self-heating: ON  (f_alpha={self.model.plasma.f_alpha:.2g})" if al_on
                  else "○  alpha self-heating: off"),
            text_color=("#2f7d32" if al_on else "gray"))
        self._render_scan_plot()

    # --------------------------------------------------------------- renders
    @staticmethod
    def _available(*values):
        return all(value is not None and np.isfinite(value) for value in values)

    @staticmethod
    def _fmt(value, spec="{:.3g}", scale=1.0):
        return spec.format(value * scale) if HIJassApp._available(value) else "N/A"

    @staticmethod
    def _unavailable_plot(ax, label):
        ax.set_axis_off()
        ax.text(0.5, 0.5, f"{label}: N/A", transform=ax.transAxes, ha="center", va="center")

    @staticmethod
    def _component_power_stages(op, beam, index):
        """Injected, captured, post-orbit and post-CX power in MW for one solver row."""
        if beam.power_MW == 0.0:
            return 0.0, 0.0, 0.0, 0.0
        fractions = (op.f_capture, op.f_orbit_loss, op.f_cx_loss)
        if any(index >= len(values) for values in fractions):
            return None
        capture, orbit_loss, cx_loss = (values[index] for values in fractions)
        if not HIJassApp._available(capture, orbit_loss, cx_loss):
            return None
        captured = beam.power_MW * capture
        post_orbit = captured * (1.0 - orbit_loss)
        return beam.power_MW, captured, post_orbit, post_orbit * (1.0 - cx_loss)

    def _component_delayed_mw(self, result, index, birth_mw):
        op = result.op
        if not op.feasible:
            return None
        p = result.model.plasma
        if birth_mw == 0.0 or not p.enable_orbit_loss or p.delayed_loss_factor == 0.0:
            return 0.0
        if index >= len(op.f_delayed_loss) or not self._available(op.f_delayed_loss[index]):
            return None
        return birth_mw * op.f_delayed_loss[index]

    def _beamline_power_stages(self, result):
        """Injected, captured, post-prompt, birth and delayed MW grouped by beamline."""
        stages = [[] for _ in result.model.beams]
        for index, (line, beam) in enumerate(result.model.beam_components()):
            stages[line].append((index, self._component_power_stages(result.op, beam, index)))
        balances = []
        for rows in stages:
            if not rows or any(power is None for _, power in rows):
                balances.append(None)
                continue
            powers = np.sum([power for _, power in rows], axis=0)
            delayed = [self._component_delayed_mw(result, index, power[-1]) for index, power in rows]
            balances.append((*powers, sum(delayed) if self._available(*delayed) else None))
        return balances

    @staticmethod
    def _beamline_loss_fractions(stages):
        """Power-weighted shine-through, prompt orbit and CX fractions."""
        return [
            tuple((upstream - downstream) / upstream if upstream > 0.0 else None
                  for upstream, downstream in zip(row[:3], row[1:4]))
            if row is not None else (None, None, None)
            for row in stages
        ]

    def _render_dashboard(self, result: Result):
        self.dash_values["equilibrium"].configure(text=result.equilibrium_name)
        op = result.op
        mw = 1.0e-6
        total_injected = op.P_NB_total_w
        delayed = op.P_delayed_loss_w if op.feasible else None
        losses = {"shine-through": op.P_shine_w, "first-orbit": op.P_orbit_loss_w,
                  "charge-exchange": op.P_cx_loss_w, "delayed orbit": delayed}
        dominant = "N/A"
        if self._available(total_injected, *losses.values()) and total_injected > 0.0:
            name = max(losses, key=losses.get)
            lost = losses[name]
            dominant = f"{name}: {lost * mw:.2f} MW ({100.0 * lost / total_injected:.0f}% of P_NB)"

        plasma = result.model.plasma
        a = plasma.minor_radius
        orbit_model = plasma.orbit_model
        st_orbit = orbit_model in ("st_meanshift", "st_pitch")
        cx_mode = getattr(plasma, "cx_model", "manual_fraction")
        orb = {}
        cx = {}
        components = result.model.beam_components()
        line_stages = self._beamline_power_stages(result)
        for i, (_, f_orb, f_p) in enumerate(self._beamline_loss_fractions(line_stages)):
            rows = [(index, beam) for index, (line, beam) in enumerate(components) if line == i]
            orb[f"orb{i + 1}"] = f"f_orbit={self._fmt(f_orb)}"
            cx[f"cx{i + 1}"] = f"f_cx,P={self._fmt(f_p)}"
            if len(rows) != 1 or f_orb is None:
                continue
            index, beam = rows[0]
            sp = beam.species.upper()
            rho_li = physics.larmor_radius_m(beam.beam_energy_keV, plasma.toroidal_field, sp)
            if orbit_model == "st_pphi":
                orb[f"orb{i + 1}"] = f"P_phi orbit boundary: f_orbit={f_orb:.3f}"
            elif st_orbit:
                w = physics.st_orbit_widths(
                    beam.beam_energy_keV, plasma.toroidal_field, plasma.plasma_current / 1e6,
                    plasma.major_radius, a, plasma.elongation, plasma.triangularity, sp)
                orb[f"orb{i + 1}"] = (
                    f"rho_th={w['rho_theta'] / a:.2f} a,  w_pass={w['w_pass'] / a:.2f} a,  "
                    f"w_ban={w['w_ban'] / a:.2f} a,  f_c/f_t={1.0 - w['f_trap']:.2f}/{w['f_trap']:.2f},  "
                    f"f_orbit={f_orb:.3f}")
            else:
                dr = physics.passing_orbit_width(
                    beam.beam_energy_keV, plasma.toroidal_field, plasma.plasma_current / 1e6,
                    plasma.major_radius, a, plasma.elongation, sp)
                orb[f"orb{i + 1}"] = (
                    f"rho_Li={rho_li * 100:.1f} cm ({rho_li / a:.2f} a),  "
                    f"dr={dr * 100:.1f} cm ({dr / a:.2f} a),  f_orbit={f_orb:.3f}")
            if f_p is None:
                continue
            if cx_mode == "manual_fraction":
                cx[f"cx{i + 1}"] = f"{f_p:.3f}  (flat fraction -- manual mode, no gamma_cx)"
            else:
                f_n = op.cx_f_particle[index] if index < len(op.cx_f_particle) else 0.0
                gam = op.cx_gamma[index] if index < len(op.cx_gamma) else 0.0
                esc = op.cx_escape_probability[index] if index < len(op.cx_escape_probability) else 1.0
                n0 = op.cx_n0_m3[index] if index < len(op.cx_n0_m3) else 0.0
                warn = ""
                if gam > 1.0:
                    warn += "  ** gamma_cx>1: single-pass treatment breaking down"
                if f_p > 0.10:
                    warn += "  ** f_cx,P>10%: above PPPL-1280's Zeff=1 rough ceiling"
                cx[f"cx{i + 1}"] = (
                    f"{f_p:.3f} / {f_n:.3f} / {gam:.3f}   "
                    f"(n0={n0:.2e} m^-3, escape~{esc:.1e}){warn}")
        n_line, n_gw, f_gw = self._greenwald(plasma)
        Ip_MA = plasma.plasma_current / 1e6
        if st_orbit:
            q_star = physics.safety_factor_cyl_edge_arbitrary_A(
                Ip_MA, plasma.toroidal_field, plasma.major_radius, a, plasma.elongation, plasma.triangularity)
            q_star_label = f"{q_star:.2f}  (arbitrary-A / q_a form)"
        else:
            q_star = physics.safety_factor_cyl_edge(
                Ip_MA, plasma.toroidal_field, plasma.major_radius, a, plasma.elongation)
            q_star_label = f"{q_star:.2f}  (large-aspect cylindrical form)"

        prof_on = getattr(result.model.plasma, "profile_averaging", False)
        te0 = op.Te0_keV if prof_on else op.Te_keV
        ti0 = op.Ti0_keV if prof_on else op.Ti_keV

        rotation_mode = getattr(plasma, "rotation_model", "off")
        if result.parra_rotation:
            name = "Native 1D + Parra" if result.rotation_settings is not None else "Parra intrinsic"
            v_phi_label = f"{name} (see Rotation)" if result.rotation_profile else "N/A (see Rotation)"
        elif isinstance(result.rotation_settings, MomentumBalanceSettings):
            v_phi_label = "1D Momentum balance (see Rotation)" if result.rotation_profile else "N/A (see Rotation)"
        elif isinstance(result.rotation_settings, KineticRotationSettings):
            v_phi_label = "Kinetic midplane (see Rotation)" if result.rotation_profile else "N/A (see Rotation)"
        elif result.rotation_settings is not None:
            v_phi_label = "Native 1D (see Rotation)" if result.rotation_profile else "N/A (see Rotation)"
        elif rotation_mode == "off":
            v_phi_label = "off"
        elif not op.feasible or not self._available(te0, ti0, op.v_phi_m_s):
            v_phi_label = "N/A"
        elif rotation_mode == "manual":
            mach = toroidal_mach(plasma, op, op.v_phi_m_s)
            v_phi_label = f"⟨vφ⟩ = {op.v_phi_m_s / 1e3:+.2f} km/s  (bulk M={mach:+.2f})"
        else:
            m_i_eff = (plasma.hydrogen_fraction * physics.M_H
                       + plasma.deuterium_fraction * physics.M_D
                       + plasma.tritium_fraction * physics.M_T)
            cs = np.sqrt(max((te0 or 0.0) + (ti0 or 0.0), 1e-6) * 1e3 * physics.E_CHARGE / max(m_i_eff, 1e-30))
            mach = op.v_phi_m_s / cs if cs > 0 else 0.0
            extra = f",  T_NBI={op.torque_total_Nm:.3f} N*m" if rotation_mode == "momentum_balance" else ""
            v_phi_label = f"{op.v_phi_m_s / 1e3:+.2f} km/s  (M={mach:+.2f}, c_s~{cs / 1e3:.1f} km/s){extra}"

        heating = (op.P_e_w, op.P_i_w, op.P_alpha_w, op.P_aux_e_w, op.P_aux_i_w)
        confinement = self._confinement_label(plasma)
        values = {
            "field_current": (f"{plasma.bt_sign * plasma.toroidal_field:+.3g} / "
                              f"{plasma.ip_sign * Ip_MA:+.3g}"),
            "tauE": f"{self._fmt(op.tau_E_s)} / {self._fmt(op.tau_Ei_s)}"
                    + ("  (input)" if (plasma.tau_Ee_mode, plasma.tau_Ei_mode) == ("fixed", "fixed")
                       else f"  ({confinement})"),
            "tauE_enhancement": self._confinement_enhancement_label(plasma),
            "Te": self._fmt(op.Te_keV) + ("  (<T>)" if prof_on else ""),
            "Ti": self._fmt(op.Ti_keV) + ("  (<T>)" if prof_on else ""),
            "T0": (f"{self._fmt(te0)} / {self._fmt(ti0)}" if prof_on
                   else "(profile-corrected 0-D off)"),
            "ne0": self._fmt(op.ne0_m3, "{:.3e}") + ("  (on-axis)" if prof_on else ""),
            "nb0": self._fmt(op.nb0_m3, "{:.3e}"),
            "P_NB": self._fmt(total_injected, scale=mw), "P_shine": self._fmt(op.P_shine_w, scale=mw),
            "P_capt": self._fmt(op.P_capt_w, scale=mw), "P_orbit": self._fmt(op.P_orbit_loss_w, scale=mw),
            "P_cx": self._fmt(op.P_cx_loss_w, scale=mw), "P_useful": self._fmt(op.P_useful_w, scale=mw),
            "P_delayed": self._fmt(delayed, scale=mw),
            "cx1": cx.get("cx1", "-"), "cx2": cx.get("cx2", "-"),
            "P_e": self._fmt(op.P_e_w, scale=mw), "P_i": self._fmt(op.P_i_w, scale=mw),
            "P_ei": self._fmt(op.P_ei_w, scale=mw) if result.model.plasma.enable_equipartition else "off",
            "P_alpha": self._fmt(op.P_alpha_w, scale=mw) if result.model.plasma.alpha_heating else "off",
            "p_ecrh": (f"{plasma.p_ecrh_MW * plasma.ecrh_f_e:.2f} / "
                       f"{plasma.p_ecrh_MW * (1.0 - plasma.ecrh_f_e):.2f}   (of {plasma.p_ecrh_MW:.2f})"
                       if plasma.p_ecrh_MW > 0 else "off"),
            "p_icrh": (f"{plasma.p_icrh_MW * plasma.icrh_f_e:.2f} / "
                       f"{plasma.p_icrh_MW * plasma.icrh_f_i:.2f}   (of {plasma.p_icrh_MW:.2f})"
                       if plasma.p_icrh_MW > 0 else "off"),
            "P_heat": self._fmt(sum(heating) if self._available(*heating) else None, scale=mw),
            "Pf_tot": self._fmt(op.pf_total_w, scale=mw),
            "Pf_dt": f"{self._fmt(op.pf_thermal_w, scale=mw)} / {self._fmt(op.pf_beam_w, scale=mw)} / {self._fmt(op.pf_bb_dt_w, scale=mw)}   (= {self._fmt(op.pf_dt_w, scale=mw)})",
            "Pf_dd": f"{self._fmt(op.pf_dd_thermal_w, scale=mw)} / {self._fmt(op.pf_dd_beam_w, scale=mw)} / {self._fmt(op.pf_bb_dd_w, scale=mw)}   (= {self._fmt(op.pf_dd_w, scale=mw)})",
            "Y_n": self._fmt(op.neutron_rate_s, "{:.3e}"),
            "Q": self._fmt(op.pf_total_w / total_injected
                           if self._available(op.pf_total_w, total_injected) and total_injected > 0.0 else None),
            "E_fast": self._fmt(op.avg_fast_energy_keV),
            "beta_t": self._fmt(op.beta_t, scale=100.0),
            "q_star": q_star_label,
            "q0": self._fmt(plasma.q0, "{:.4g}"),
            "v_phi": v_phi_label,
            "orb1": orb["orb1"], "orb2": orb["orb2"],
            "f_gw": f"{f_gw:.3f}   (<n_e>={n_line:.2e}, n_GW={n_gw:.2e} m^-3)",
            "dominant": dominant,
        }
        if not op.feasible:
            # The failed solve may carry trial values and default zeros.
            for key in ("Te", "Ti", "T0", "nb0", "P_e", "P_i", "P_ei", "P_alpha",
                        "P_heat", "Pf_tot", "Pf_dt", "Pf_dd", "Y_n", "Q", "E_fast", "beta_t", "v_phi"):
                values[key] = "N/A"
        for i, row in enumerate(line_stages, 1):
            if row is None:
                values[f"nbi_balance{i}"] = "N/A"
            else:
                birth, late = row[-2:]
                net = birth - late if late is not None else None
                values[f"nbi_balance{i}"] = " / ".join(self._fmt(value) for value in (birth, late, net))
        for key, text in values.items():
            self.dash_values[key].configure(text=text, text_color=("gray10", "gray90"))
        if f_gw > 1.0:
            self.dash_values["f_gw"].configure(text_color="#c0504d")
        badge = self.dash_values["feasibility"]
        if op.feasible:
            badge.configure(text="FEASIBLE", text_color="#2f7d32")
        else:
            badge.configure(text="INFEASIBLE", text_color="#c0504d")
        cfg = result.model._tokamak_config()
        flags = {thermal_fit_applicability(op, cfg, reaction)[0] for reaction in ("dd", "dt")}
        if "outside_range" in flags:
            fit_text, fit_color = "Outside thermal fit range (local ion temperature 0.2–100 keV)", ("#9a6400", "#eab74d")
        elif flags <= {"within_range", "not_applicable"} and "within_range" in flags:
            fit_text, fit_color = "Within thermal fit range", ("gray10", "gray90")
        elif flags == {"not_applicable"}:
            fit_text, fit_color = "Thermal D–D / D–T fit not applicable", ("gray10", "gray90")
        else:
            fit_text, fit_color = "Thermal fit range not assessed", ("gray10", "gray90")
        self.dash_values["applicability"].configure(text=fit_text, text_color=fit_color)

    def _render_powerflow(self, result: Result):
        op = result.op
        mw = 1.0e-6
        v = {
            "P_inj": op.P_NB_total_w, "shine": op.P_shine_w,
            "orbit": op.P_orbit_loss_w, "cx": op.P_cx_loss_w,
            "P_use": op.P_useful_w, "P_e": op.P_e_w, "P_i": op.P_i_w, "delayed": op.P_delayed_loss_w,
        }
        view = self.pf_view_var.get()
        fig = self.pf_fig
        fig.clear()
        if not op.feasible or not self._available(*v.values()):
            self._unavailable_plot(fig.add_subplot(111), "Stationary power balance")
            self.pf_canvas.draw_idle()
            return
        v = {key: power * mw for key, power in v.items()}
        if view == "all":
            grid = fig.add_gridspec(2, 2)
            self._pf_waterfall(fig.add_subplot(grid[0, 0]), v)
            self._pf_pie(fig.add_subplot(grid[0, 1]), v)
            self._pf_sankey(fig.add_subplot(grid[1, :]), v)
        else:
            drawers = {"waterfall": self._pf_waterfall, "sankey": self._pf_sankey, "pie": self._pf_pie}
            drawers.get(view, self._pf_waterfall)(fig.add_subplot(111), v)
        closure = v["P_inj"] - sum(v[key] for key in ("shine", "orbit", "cx", "delayed", "P_e", "P_i"))
        birth_closure = v["P_use"] - sum(v[key] for key in ("delayed", "P_e", "P_i"))
        fig.suptitle(f"NBI power-flow audit   (injected / birth closure errors "
                     f"{closure:+.3g} / {birth_closure:+.3g} MW)", fontsize=11)
        self.pf_canvas.draw_idle()

    @staticmethod
    def _pf_waterfall(ax, v):
        P_inj, shine, orbit, cx = v["P_inj"], v["shine"], v["orbit"], v["cx"]
        P_use, P_e, P_i = v["P_use"], v["P_e"], v["P_i"]
        bars = [
            (0.0, P_inj, "#3b6fb0"),
            (P_inj - shine, shine, "#c0504d"),
            (P_inj - shine - orbit, orbit, "#c0504d"),
            (P_use, cx, "#c0504d"),
            (0.0, P_use, "#4f9d5d"),
        ]
        labels = ["$P_{inj}$", "shine-\nthrough", "first-\norbit", "CX\nloss", "$P_{useful}$"]
        if v["delayed"] > 0.0:
            bars.append((P_use - v["delayed"], v["delayed"], "#8f2d2a"))
            labels.append("delayed\nloss")
        bars += [(0.0, P_e, "#3fa7a7"), (0.0, P_i, "#e0913a")]
        labels += ["electrons", "ions"]
        for i, (bottom, height, color) in enumerate(bars):
            ax.bar(i, max(height, 0.0), bottom=bottom, width=0.62, color=color,
                   edgecolor="black", linewidth=0.5)
            ax.text(i, bottom + max(height, 0.0) + 0.02 * max(P_inj, 1e-9),
                    f"{height:.2f}", ha="center", va="bottom", fontsize=8)
        ax.set_xticks(range(len(bars)))
        ax.set_xticklabels(labels, fontsize=7)
        ax.set_ylabel("power [MW]")
        ax.set_title("Waterfall", fontsize=10)
        ax.margins(y=0.15)
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", alpha=0.3)

    @staticmethod
    def _pf_pie(ax, v):
        P_inj = v["P_inj"]
        wedges = [v["shine"], v["orbit"], v["cx"], v["delayed"], v["P_e"], v["P_i"]]
        names = ["shine-through", "first-orbit", "CX loss", "delayed orbit", "electrons", "ions"]
        colors = ["#c0504d", "#b03a37", "#d98b88", "#8f2d2a", "#3fa7a7", "#e0913a"]
        keep = [(w, n, c) for w, n, c in zip(wedges, names, colors) if w > 1e-9]
        if keep:
            ws, ns, cs = zip(*keep)
            slices, _ = ax.pie(ws, colors=cs, startangle=90)
            ax.set_aspect("equal", adjustable="box")
            total = sum(ws)
            labels = [f"{name}: {power:.2f} MW ({power / total:.0%})"
                      for name, power in zip(ns, ws)]
            ax.legend(slices, labels, loc="upper center", bbox_to_anchor=(0.5, 0),
                      ncol=2, fontsize=7, frameon=False, columnspacing=1, borderaxespad=0)
        ax.set_title(f"Split of $P_{{inj}}$ = {P_inj:.2f} MW", fontsize=10)

    @staticmethod
    def _pf_sankey(ax, v):
        ax.axis("off")
        ax.set_title("Sankey", fontsize=10, pad=8)
        P_inj = v["P_inj"]
        if P_inj <= 1e-9:
            ax.text(0.5, 0.5, "no injected power", ha="center", va="center", fontsize=9)
            return
        raw = [("shine-through", v["shine"], 1), ("first-orbit", v["orbit"], 1),
               ("CX loss", v["cx"], 1), ("electrons", v["P_e"], 0),
               ("delayed orbit", v["delayed"], -1), ("ions", v["P_i"], -1)]
        tolerance = max(1e-9, 1e-6 * P_inj)
        outs = [(n, w, o) for n, w, o in raw if w > tolerance]
        flows = [P_inj] + [-w for _, w, _ in outs]
        labels = ["$P_{inj}$"] + [name for name, _, _ in outs]
        orientations = [0] + [o for _, _, o in outs]
        pathlengths = [0.35]
        up = 0
        for _, _, o in outs:
            pathlengths.append(0.08 + 0.33 * up if o == 1 else 0.35)
            up += o == 1
        try:
            sankey = Sankey(ax=ax, unit=" MW", format="%.2f", scale=1.0 / P_inj,
                            gap=0.5, radius=0.08, shoulder=0.03, tolerance=tolerance)
            sankey.add(flows=flows, orientations=orientations, pathlengths=pathlengths,
                       facecolor="#3b6fb0", edgecolor="black", lw=0.6)
            # Use the Sankey's extents directly. finish() selects datalim
            # adjustment even though it sets both limits explicitly.
            left, right, bottom, top = sankey.extent
            height = top - bottom
            side = max(0.52 * height, (1.9 * height - (right - left)) / 2)
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlim(left - side, right + side)
            ax.set_ylim(bottom - 0.23 * height, top + 0.27 * height)

            diagram = sankey.diagrams[0]
            for text in diagram.texts:
                text.set_visible(False)
            positions = {0: (0.02, 0.5, "left", "center")}
            for direction, y, align in ((1, 0.98, "top"), (-1, 0.02, "bottom")):
                branches = sorted((i for i, o in enumerate(orientations) if o == direction),
                                  key=lambda i: diagram.tips[i][0])
                for index, x in zip(branches, (np.linspace(0.18, 0.82, len(branches))
                                              if len(branches) > 1 else [0.5])):
                    positions[index] = (x, y, "center", align)
            for i, (label, flow, tip) in enumerate(zip(labels, flows, diagram.tips)):
                x, y, ha, va = positions.get(i, (0.98, 0.5, "right", "center"))
                ax.annotate(f"{label}\n{abs(flow):.2f} MW", xy=tip, xytext=(x, y),
                            textcoords="axes fraction", ha=ha, va=va, fontsize=7,
                            arrowprops=dict(arrowstyle="-", color="0.4", lw=0.6))
        except Exception:
            ax.text(0.5, 0.5, "Sankey unavailable\nfor this operating point",
                    ha="center", va="center", fontsize=9)

    # ------------------------------------------------------------ fusion tab
    # ------------------------------------------------------------ current tab
    def _current_drive(self, result: Result):
        """Cache successful and unavailable diagnostics for this exact solve."""
        if self._current_cache is None or self._current_cache[0] is not result:
            self._current_cache = (result, result.model.current_drive(result.op))
        return self._current_cache[1]

    def _render_current(self, result: Result):
        current = self._current_drive(result)
        fig = self.current_fig
        fig.clear()
        disclaimer = ("Current decomposition at prescribed Ip. "
                      "This diagnostic does not evolve the current or solve an MHD equilibrium.")
        if current is None:
            reason = ("infeasible operating point" if not result.op.feasible
                      else "required radial profiles unavailable")
            self.current_readout.configure(text=disclaimer)
            self._unavailable_plot(fig.add_subplot(111), f"Current evaluation ({reason})")
            self.current_canvas.draw_idle()
            return

        model = result.model
        ma = 1e-6
        rho = np.asarray(current.rho)
        nb = np.asarray(current.j_nb) * ma
        bs = np.asarray(current.j_bs) * ma
        quantities = self._scientific_result(result).quantities
        currents = quantities["beamline.nbi_current"].values
        line_profiles = np.asarray(quantities["beamline.nbi_current_density"].values)
        efficiencies = quantities["beamline.nbi_efficiency"].values
        fast_currents = quantities["beamline.unshielded_current"].values
        direction = "CCW" if model.plasma.ip_sign > 0.0 else "CW"
        lines = [
            disclaimer,
            f"Ip = {current.I_p_A * ma:.4g} MA ({direction} viewed from above). "
            "Positive diagnostic current flows along Ip.",
            f"NBI {current.I_nb_A * ma:+.4g} MA   ·   Bootstrap {current.I_bs_A * ma:+.4g} MA   ·   "
            f"Non-inductive {(current.I_nb_A + current.I_bs_A) * ma:+.4g} MA ({current.f_ni:.1%})",
            f"Required inductive {current.I_ind_A * ma:+.4g} MA   ·   Ip = I_NB + I_BS + I_ind",
        ]
        if current.I_ind_A < 0.0:
            lines[-1] += "   ·   Non-inductive current exceeds Ip"
        for i, (beam, driven, fast, eta) in enumerate(zip(model.beams, currents, fast_currents, efficiencies), 1):
            label = "co" if beam.co_current else "counter"
            lines.append(f"NBI-{i} ({beam.species}, {label})  {driven * ma:+.4g} MA   ·   "
                         f"unshielded {fast * ma:+.4g} MA   ·   η_CD {self._fmt(eta)}   ·   injected {beam.power_MW:.3g} MW")
        unshielded = quantities["current.unshielded_current"].values
        lines.append(f"Total unshielded NBI {unshielded * ma:+.4g} MA (native-grid integral)")
        lines.append(f"Total η_CD {self._fmt(quantities['current.nbi_efficiency'].values)}   ·   "
                     f"η_CD = I_NB × R₀ × radial-average nₑ / injected NBI power   [10²⁰ A W⁻¹ m⁻²]")
        if len(current.shielding) == rho.size:
            lines.append(f"Electron shielding multiplier applied to j_fast   "
                         f"{current.shielding[0]:.3f} at ρ=0   ·   "
                         f"{np.interp(0.5, rho, current.shielding):.3f} at ρ=0.5")
        for name, label in (("bootstrap", "Bootstrap"), ("assumed_total", "Assumed Ip")):
            prefix = f"current.{name}_profile"
            integral = quantities[f"{prefix}_integral"].values
            residual = quantities[f"{prefix}_residual"].values
            relative = quantities[f"{prefix}_relative_residual"].values
            lines.append(f"{label} native-grid integral {integral * ma:+.5g} MA   ·   "
                         f"minus scalar {residual:+.4g} A ({self._fmt(relative, '{:+.3%}')})")
        configured_q = quantities["plasma.assumed_q0_input"].values
        axis_q = quantities["current.effective_axis_q"].values
        q_line = f"Assumed q: configured axis {configured_q:.4g} · effective axis {axis_q:.4g} · estimated edge {current.q_edge:.4g}"
        if result.equilibrium != DEFAULT_EQUILIBRIUM:
            q_line = f"Equilibrium q: near-axis {axis_q:.4g} · at ψₙ=0.95 {current.q_edge:.4g}"
        elif current.q0 > current.q_cyl:
            q_line += " · profile exponent clamped to zero"
        lines.append(q_line)
        if not model.plasma.profile_averaging:
            lines.append("Flat 0-D plasma. Bootstrap current is zero.")
        self.current_readout.configure(text="\n".join(lines))

        grid = fig.add_gridspec(1, 3, width_ratios=(2.25, 1.55, 1.15))
        ax_j, ax_q, ax_i = (fig.add_subplot(grid[0, col]) for col in range(3))
        ax_j.plot(rho, np.asarray(quantities["current.assumed_total_density"].values) * ma, color="0.48", ls="--",
                  label="assumed total")
        ax_j.plot(rho, nb, color="#3fa7a7", label="shielded NBI")
        fast_profile = np.asarray(quantities["current.unshielded_density"].values)
        ax_j.plot(rho, fast_profile * ma, color="#3fa7a7", ls="--", label="unshielded NBI")
        ax_j.plot(rho, bs, color="#e0913a", label="bootstrap")
        ax_j.plot(rho, nb + bs, color="#c0504d", label="non-inductive")
        for i, (beam, profile, color) in enumerate(zip(model.beams, line_profiles, ("#3b6fb0", "#7f5fb3")), 1):
            if beam.power_MW > 0.0:
                ax_j.plot(rho, profile * ma, color=color, ls=":", label=f"NBI-{i}")
        ax_j.axhline(0, color="0.55", lw=0.6)
        ax_j.set(title="Current density", xlabel=r"$\rho$", ylabel=r"$j$ [MA/m$^2$]")
        ax_j.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), fontsize=8,
                    ncol=2, frameon=False)

        ax_q.plot(rho, current.q, color="#3b6fb0")
        title = ("Assumed q and collisionality" if result.equilibrium == DEFAULT_EQUILIBRIUM
                 else "Equilibrium q and collisionality")
        ax_q.set(title=title, xlabel=r"$\rho$", ylabel=r"$q$")
        ax_q.yaxis.label.set_color("#3b6fb0")
        collisionality = np.asarray(current.nu_star_e)
        interior = (rho > 0.0) & (rho < 1.0) & (collisionality > 0.0) & np.isfinite(collisionality)
        if np.any(interior):
            ax_nu = ax_q.twinx()
            ax_nu.semilogy(rho[interior], collisionality[interior], color="#7f5fb3", ls="--")
            ax_nu.set_ylabel(r"$\nu^*_e$", color="#7f5fb3")
            ax_nu.tick_params(labelsize=8)
        else:
            ax_q.text(0.04, 0.95, "Collisionality: N/A", transform=ax_q.transAxes, va="top", fontsize=8)

        ax_i.bar(("NBI", "BS", "Ind."), np.array([current.I_nb_A, current.I_bs_A, current.I_ind_A]) * ma,
                 color=("#3fa7a7", "#e0913a", "0.6"), width=0.6)
        ax_i.axhline(current.I_p_A * ma, color="0.25", ls="--", lw=1.0, label=r"prescribed $I_p$")
        ax_i.axhline(0, color="0.45", lw=0.6)
        ax_i.set(title="Current components", ylabel="Current [MA]")
        ax_i.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), frameon=False, fontsize=8)

        for ax in (ax_j, ax_q, ax_i):
            ax.title.set_fontsize(10)
            ax.tick_params(labelsize=8)
            ax.grid(axis="y", alpha=0.25)
            ax.set_axisbelow(True)
        self.current_canvas.draw_idle()

    def _render_fusion(self, result: Result):
        op = result.op
        mw = 1.0e-6
        fig = self.fusion_fig
        fig.clear()
        if self.fusion_view.get() == "Neutron source and first wall":
            self._render_wall_flux(fig, result)
            self.fusion_canvas.draw_idle()
            return
        wedges = [
            (op.pf_thermal_w, "D-T thermal", "#4f9d5d"),
            (op.pf_beam_w, "D-T beam-target", "#3fa7a7"),
            (op.pf_bb_dt_w, "D-T beam-beam", "#8064a2"),
            (op.pf_dd_thermal_w, "D-D thermal", "#e0913a"),
            (op.pf_dd_beam_w, "D-D beam-target", "#c0504d"),
            (op.pf_bb_dd_w, "D-D beam-beam", "#4bacc6"),
        ]
        pf_total = op.pf_total_w
        fig.set_layout_engine("constrained")
        grid = fig.add_gridspec(1, 2, width_ratios=(1.15, 1))
        ax = fig.add_subplot(grid[0, 0])
        self._draw_fusion_density(fig.add_subplot(grid[0, 1]), result)
        if not op.feasible or not self._available(pf_total, *(w for w, _, _ in wedges)):
            self._unavailable_plot(ax, "Fusion results")
            self.fusion_canvas.draw_idle()
            return
        pf_tot_mw = pf_total * mw
        # A relative (not absolute) threshold: a slice under 0.5% of the total
        # would just clutter the pie with an unreadable sliver and an
        # overlapping label -- still fully available in the Dashboard's
        # D-T/D-D breakdown rows, just not worth a wedge here.
        keep = [(w * mw, n, c) for w, n, c in wedges if w * mw > 0.005 * max(pf_tot_mw, 1.0e-9)]
        if keep:
            ws, ns, cs = zip(*keep)
            ax.pie(ws, labels=[f"{n}\n{w:.3g} MW" for n, w in zip(ns, ws)],
                   colors=cs, autopct="%1.1f%%", pctdistance=0.75,
                   textprops={"fontsize": 8}, startangle=90)
        else:
            ax.text(0.5, 0.5, "no fusion power\nat this operating point",
                    ha="center", va="center", fontsize=10, transform=ax.transAxes)
        q_val = pf_total / op.P_NB_total_w if self._available(op.P_NB_total_w) and op.P_NB_total_w > 0.0 else None
        ax.set_title(
            f"$P_{{fus}}$ = {pf_tot_mw:.3g} MW   (Q={self._fmt(q_val)},  "
            f"$Y_n$={self._fmt(op.neutron_rate_s)} s$^{{-1}}$)", fontsize=10)
        self.fusion_canvas.draw_idle()

    def _render_wall_flux(self, fig, result):
        fig.set_layout_engine("constrained")
        if not result.op.feasible or not self._available(result.op.neutron_rate_s):
            self._unavailable_plot(fig.add_subplot(111), "Neutron source and first-wall flux")
            return

        wall = result.first_wall_profile
        model = result.model
        p = model.plasma
        if result.equilibrium == DEFAULT_EQUILIBRIUM:
            boundary = MillerBoundary(p.major_radius, p.minor_radius, p.elongation,
                                      float(np.clip(p.triangularity, -0.999, 0.999)))
            equilibrium = MillerEquilibrium(boundary)
            radial_label = equilibrium.rho
        else:
            equilibrium = model.equilibrium
            def radial_label(r, z):
                return model.volume_radius(equilibrium.rho(r, z))

        ax_map, ax_profile = fig.subplots(1, 2, width_ratios=(1, 1.25))
        r_min, r_max, z_min, z_max = equilibrium.boundary.bounds
        r = np.linspace(r_min, r_max, 151)
        z = np.linspace(z_min, z_max, 151)
        source = np.interp(radial_label(r[None, :], z[:, None]), wall["rho"], wall["S"])
        mesh = ax_map.pcolormesh(r, z, np.ma.masked_invalid(source), shading="auto", cmap="inferno",
                                 vmin=0.0, vmax=max(float(wall["S"].max()), 1e-30), rasterized=True)
        br, bz = equilibrium.boundary.contour()
        mesh.set_clip_path(Polygon(np.column_stack((br, bz)), transform=ax_map.transData))
        ax_map.plot(br, bz, color="#e07342", lw=1.1)
        source_bar = fig.colorbar(mesh, ax=ax_map, location="bottom", shrink=0.88, pad=0.06)
        source_bar.set_label(r"Neutron source $S_n$ [n m$^{-3}$ s$^{-1}$]", fontsize=8)
        source_bar.ax.tick_params(labelsize=8)

        rw = np.r_[wall["R"], wall["R"][-2::-1]]
        zw = np.r_[wall["Z"], -wall["Z"][-2::-1]]
        current = wall["J"] * 1e-4
        flux = wall["phi"] * 1e-4
        avg = wall["J_avg"] * 1e-4
        jw = np.r_[current, current[-2::-1]]
        points = np.column_stack((rw, zw))
        segments = np.stack((points[:-1], points[1:]), axis=1)
        ring = LineCollection(segments, cmap="viridis", linewidths=4)
        ring.set_array((jw[:-1] + jw[1:]) / 2)
        ring.set_clim(0, max(float(jw.max()), 1e-30))
        ax_map.add_collection(ring)
        ax_map.autoscale_view()
        ax_map.set(title="Fusion neutron source and first wall", xlabel="R [m]", ylabel="Z [m]", aspect="equal")
        wall_bar = fig.colorbar(ring, ax=ax_map, shrink=0.72)
        wall_bar.set_label(r"Wall loading $J_n$ [n cm$^{-2}$ s$^{-1}$]", fontsize=8)
        wall_bar.ax.tick_params(labelsize=8)

        theta = wall["theta_deg"]
        ax_profile.plot(theta, current, label=r"Normal current $J_n$")
        ax_profile.plot(theta, flux, "--", label=r"Scalar flux $\phi_n$")
        ax_profile.axhline(avg, color="0.35", ls=":", label=r"Area average $Y_n/S_{FW}$")
        ax_profile.set(xlabel="Poloidal angle [deg]", ylabel=r"Neutron flux [n cm$^{-2}$ s$^{-1}$]",
                       xlim=(0, 180), ylim=(0, None))
        ax_profile.set_xticks([0, 45, 90, 135, 180], ["0\noutboard", "45", "90\ntop", "135", "180\ninboard"])
        peak = f" · peak / average {current.max() / avg:.2f}" if avg > 0 else ""
        ax_profile.set_title("First-wall poloidal profile" + peak, fontsize=10)
        ax_profile.grid(alpha=0.25)
        ax_profile.legend(fontsize=8)
        closure = f" · Integrated wall current / neutron yield {wall['closure']:.3f}" if avg > 0 else ""
        fig.suptitle(f"Uncollided neutrons · First-wall gap {FW_GAP_OVER_A:g}a{closure}", fontsize=10)

    def _draw_fusion_density(self, ax_pf, result):
        model, op = result.model, result.op
        plasma = model.plasma
        rho = model.rho_grid()
        prof_on = plasma.profile_averaging
        te_c = op.Te0_keV if prof_on else op.Te_keV
        ti_c = op.Ti0_keV if prof_on else op.Ti_keV
        if not op.feasible or not self._available(te_c, ti_c):
            self._unavailable_plot(ax_pf, "Fusion density")
            return
        p_ti_show = plasma.temp_peaking if plasma.temp_peaking_i < 0 else plasma.temp_peaking_i
        # Use the solver's local D-T and D-D profiles when available.
        fusion_title = "Fusion density"
        if (len(op.rho_profile) > 1
                and len(op.rho_profile) == len(op.pf_thermal_profile_wm3) == len(op.pf_beam_profile_wm3)):
            rho_pf = np.asarray(op.rho_profile)
            th_total = np.asarray(op.pf_thermal_profile_wm3)
            bt_total = np.asarray(op.pf_beam_profile_wm3)
        elif not prof_on:
            rho_pf = rho
            th_total = np.full_like(rho, (op.pf_thermal_w + op.pf_dd_thermal_w) / result.volume_m3)
            bt_total = np.full_like(rho, (op.pf_beam_w + op.pf_dd_beam_w) / result.volume_m3)
        else:
            # Reconstruct a local estimate if a shaped solve lacks exported profiles.
            if not self._available(op.pf_thermal_w, op.pf_dd_thermal_w):
                self._unavailable_plot(ax_pf, "Fusion density")
                return
            fusion_title = "Fusion density (reconstructed)"
            rho_pf = rho
            pk_n = 1.0 + 2.0 * max(plasma.density_peaking, 0.0) if prof_on else 1.0
            nD0_axis = op.nD0_m3 * pk_n
            nT0_axis = op.nT0_m3 * pk_n
            ne_axis = op.ne0_m3
            sh_n = plasma.density_peaking if prof_on else 0.0
            p_te = plasma.temp_peaking if prof_on else 0.0
            sh_ti = p_ti_show if prof_on else 0.0
            th_total = (
                physics.thermal_fusion_power_density_profile(rho, nD0_axis, nT0_axis, ti_c, sh_n, sh_ti)
                + physics.thermal_dd_power_density_profile(rho, nD0_axis, ti_c, sh_n, sh_ti)
            )
            bt_total = np.zeros_like(rho)
            vol = result.volume_m3
            for index, (_, beam) in enumerate(model.beam_components()):
                sp = beam.species.upper()
                if sp not in ("D", "T"):
                    continue
                stages = self._component_power_stages(op, beam, index)
                if stages is None or stages[-1] <= 0.0:
                    continue
                eb = beam.beam_energy_keV
                p_use = stages[-1] * 1e6
                tau_s0 = physics.thermalization_time(ne_axis, te_c, eb, sp)
                nb0_axis = p_use * tau_s0 / (eb * 1e3 * physics.E_CHARGE * max(vol, 1e-9))
                target_n = nT0_axis if sp == "D" else nD0_axis
                bt_total += physics.beam_target_power_density_profile(
                    rho, nb0_axis, target_n, te_c, eb, sp, ne_axis, sh_n, p_te,
                    cm_energy=plasma.cm_energy_correction)
                if sp == "D" and nD0_axis > 0.0:
                    bt_total += physics.beam_target_dd_power_density_profile(
                        rho, nb0_axis, nD0_axis, te_c, eb, ne_axis, sh_n, p_te,
                        cm_energy=plasma.cm_energy_correction)
        ax_pf.plot(rho_pf, th_total / 1e3, label="thermal")
        ax_pf.plot(rho_pf, bt_total / 1e3, label="beam-plasma")
        ax_pf.set(title=fusion_title,
                  xlabel=r"$\rho$", ylabel=r"$P_{fus}$ [kW/m$^3$]")
        ax_pf.grid(alpha=0.3)
        ax_pf.legend(fontsize=7)

    # --------------------------------------------------------- deposition tab
    def _beam_chord_samples(self, beam, plasma, Te_keV, n=3000):
        """Sample the beam's real (R_t, Z_t) tangent chord through the plasma:
        distance-from-entry s, major radius R, normalised flux label rho, local
        n_e, neutral survival I(s)/I0 and the (unnormalised) fast-ion birth
        rate n_e*sigma*I(s)/I0. Neutral attenuation follows distance from
        entry in either absolute toroidal direction.
        """
        R0, a = plasma.major_radius, plasma.minor_radius
        rcp = plasma.centrepost_radius if getattr(plasma, "centrepost_radius", -1.0) > 0.0 else None
        Rt = R0 if beam.tangent_R_m is None else max(beam.tangent_R_m, 1e-3)
        s_ray, rho_ray, R_ray, hit, Z_ray, y_ray = physics.tangential_chords(
            R0, a, plasma.elongation, np.array([Rt]), np.array([beam.tangent_Z_m]),
            R_centrepost_m=rcp, n_samples=n, vertical_angle_deg=beam.vertical_angle_deg, return_z=True)
        if not hit[0]:
            return None
        s, rho, y = s_ray[0], rho_ray[0], y_ray[0]
        pn = max(plasma.density_peaking, 0.0) if plasma.profile_averaging else 0.0
        ne = plasma.central_density * np.maximum(1.0 - rho ** 2, 0.0) ** (2.0 * pn)
        A = physics.beam_mass_number(beam.species.upper())
        model = beam.shine_through_model
        model = "riviere" if model == "manual" else model
        # The solver evaluates Suzuki capture at a fixed 10 keV before solving Te.
        stopping_te = 10.0 if model == "suzuki" else max(Te_keV, 1.0)
        sigma = physics.stopping_cross_section_m2(
            beam.beam_energy_keV / A, model, plasma.central_density * 1e-6,
            stopping_te, plasma.effective_charge, species=beam.species)
        ds = np.gradient(s)
        tau = np.cumsum(ne * sigma * ds)
        tau = tau - tau[0]
        survival = np.exp(-tau)
        birth = ne * sigma * survival
        post = rcp if rcp is not None else R0 - a
        blocked = Rt < post and y[-1] < 0.0 and np.isclose(R_ray[0, -1], post)
        return dict(s=s, survival=survival, birth=birth, Rt=Rt, y=y, R=R_ray[0], Z=Z_ray[0],
                    entry=y[0], end=y[-1], blocked=blocked)

    def _orbit_cutoff_rho(self, beam, plasma):
        """Return the hard cutoff when the active model uses one."""
        if not plasma.enable_orbit_loss or plasma.orbit_model == "st_pphi":
            return None
        if (plasma.orbit_loss_deposition == "consistent"
                and plasma.orbit_model in ("st_meanshift", "st_pitch")):
            return None
        return physics.orbit_cutoff_rho(
            beam.beam_energy_keV, beam.species.upper(), plasma.toroidal_field,
            plasma.plasma_current / 1e6, plasma.major_radius, plasma.minor_radius,
            plasma.elongation, plasma.triangularity, plasma.orbit_model,
            beam.co_current, plasma.enable_orbit_loss)

    def _deposition_power_bins(self, op, beam, index, volume_m3, edges, fraction=None):
        """Integrate one energy component's solver births into MW per display bin."""
        stages = self._component_power_stages(op, beam, index)
        if stages is None:
            return None
        expected_mw = stages[-1]
        if expected_mw == 0:
            return np.zeros(len(edges) - 1)
        if index >= len(op.beam_birth_profiles_m3s):
            return None

        rho = np.asarray(op.deposition_rho)
        births = np.asarray(op.beam_birth_profiles_m3s[index])
        if (rho.size < 2 or births.shape != rho.shape
                or rho[0] != edges[0] or rho[-1] != edges[-1]
                or not np.all(np.diff(rho) > 0)
                or not np.all(np.isfinite(births)) or np.any(births < 0)):
            return None
        energy_j = beam.beam_energy_keV * 1e3 * physics.E_CHARGE
        power_per_rho = births * energy_j * (2.0 * volume_m3 * rho) / 1e6
        if fraction is not None:
            power_per_rho *= fraction
        # Insert bin edges into the piecewise-linear integrand before integrating.
        grid = np.union1d(rho, edges)
        values = np.interp(grid, rho, power_per_rho)
        cumulative = np.r_[0.0, np.cumsum(0.5 * (values[1:] + values[:-1]) * np.diff(grid))]
        power_mw = np.diff(cumulative[np.searchsorted(grid, edges)])
        if fraction is None and not np.isclose(power_mw.sum(), expected_mw, rtol=1e-6, atol=0.0):
            return None
        return power_mw

    @staticmethod
    def _plot_smoothed_bins(ax, edges, contents, *, passes=1, **style):
        """Smooth bin contents locally and draw a line with the same integral."""
        edges = np.asarray(edges, dtype=float)
        kernel = np.array([1, 4, 6, 4, 1]) / 16
        smoothed = contents
        for _ in range(passes):
            smoothed = np.convolve(np.pad(smoothed, 2, mode="symmetric"), kernel, mode="valid")
        centres = (edges[:-1] + edges[1:]) / 2
        x = np.r_[edges[0], centres, edges[-1]]
        y = smoothed / np.diff(edges)
        y = np.r_[y[0], y, y[-1]]
        integral = np.sum((y[:-1] + y[1:]) * np.diff(x) / 2)
        if integral > 0:
            y *= np.sum(contents) / integral
        ax.plot(x, y, **style)

    @staticmethod
    def _spectrum_display_bins(edges, multi_energy):
        """Map native density bins to an even display grid by interval overlap."""
        edges = np.asarray(edges, dtype=float)
        if not multi_energy:
            return edges, np.diag(np.diff(edges))
        display = np.linspace(edges[0], edges[-1], 61)
        right = np.minimum(display[1:, None], edges[None, 1:])
        left = np.maximum(display[:-1, None], edges[None, :-1])
        return display, np.maximum(right - left, 0.0)

    @staticmethod
    def _spectrum_display_contents(density, overlap):
        density = np.asarray(density, dtype=float)
        # Keep bins that overlap unavailable native data unavailable.
        known = np.isfinite(density)
        contents = overlap[:, known] @ density[known]
        contents[np.any(overlap[:, ~known] > 0, axis=1)] = np.nan
        return contents

    def _nbi_heating_bins(self, result, components, edges, channel):
        """Reconstruct spatial heating from births and match the solved channel total."""
        op = result.op
        if not op.feasible:
            return None
        partition, losses, watts = ((op.Le, op.beam_dl_eps_e_profiles, op.P_e_w) if channel == "e"
                                    else (op.Li, op.beam_dl_eps_i_profiles, op.P_i_w))
        heating = np.zeros(len(edges) - 1)
        if watts == 0:
            return heating
        for index, (_, beam) in enumerate(components):
            if beam.power_MW <= 0:
                continue
            if index >= len(partition):
                return None
            fraction = partition[index]
            if index < len(losses):
                loss = np.asarray(losses[index])
                if loss.shape != np.shape(op.deposition_rho):
                    return None
                fraction = np.maximum(fraction - loss, 0)
            bins = self._deposition_power_bins(op, beam, index, result.volume_m3, edges, fraction)
            if bins is None or not np.all(np.isfinite(bins)):
                return None
            heating += bins
        power = heating.sum()
        return heating * (watts * 1e-6 / power) if power > 0 else None

    @staticmethod
    def _draw_beam_top(ax, result, chords, colors):
        model = result.model
        plasma = model.plasma
        R0, a = plasma.major_radius, plasma.minor_radius
        th = np.linspace(0.0, 2.0 * np.pi, 240)
        for r, st in ((R0 - a, "-"), (R0 + a, "-"), (R0, "--")):
            ax.plot(r * np.cos(th), r * np.sin(th), st, color="0.6", lw=1.0)
        r_cp = plasma.centrepost_radius if getattr(plasma, "centrepost_radius", -1.0) > 0.0 else (R0 - a)
        ax.fill(r_cp * np.cos(th), r_cp * np.sin(th), color="0.75", zorder=0)
        ax.text(0.0, 0.0, "post", ha="center", va="center", fontsize=6.5, color="0.4")
        for label, sign, angle, radius, color in (
            (r"$I_p$", plasma.ip_sign, 2.35, R0, "0.45"),
            (r"$B_t$", plasma.bt_sign, 3.9, R0 + a, "#2f7d32"),
        ):
            arc = np.array([angle - sign * 0.19, angle + sign * 0.19])
            tail, head = radius * np.column_stack((np.cos(arc), np.sin(arc)))
            ax.annotate("", xy=head, xytext=tail,
                        arrowprops=dict(arrowstyle="-|>", color=color, lw=1.4,
                                        connectionstyle=f"arc3,rad={-0.1 * sign}"))
            x, y = radius * 1.13 * np.array([np.cos(angle), np.sin(angle)])
            direction = "CCW" if sign > 0 else "CW"
            ax.text(x, y, f"{label} {direction}", color=color, fontsize=7,
                    ha="center", va="center")
        nb = len(model.beams)
        lim = (R0 + a) * 1.32
        band_shown = False
        for i, (beam, ch) in enumerate(zip(model.beams, chords)):
            c = colors[i % len(colors)]
            phi = np.deg2rad(38.0 * (i - (nb - 1) / 2.0))
            Rt = ch["Rt"] if ch else (R0 if beam.tangent_R_m is None else max(beam.tangent_R_m, 1e-3))
            p = np.array([Rt * np.cos(phi), Rt * np.sin(phi)])
            direction = plasma.ip_sign if beam.co_current else -plasma.ip_sign
            d = direction * np.array([-np.sin(phi), np.cos(phi)])
            # Chord offsets are already ordered from entry along the beam.
            # Flipping d mirrors the path, including a centre-post endpoint.
            t_entry, t_end = (ch["entry"], ch["end"]) if ch else (-0.6 * a, 0.6 * a)
            p1, p2 = p + d * t_entry, p + d * t_end
            if beam.beam_width_m > 0.0:
                offset = 0.5 * beam.beam_width_m * np.array([np.cos(phi), np.sin(phi)])
                corners = np.array([p1 - offset, p2 - offset, p2 + offset, p1 + offset])
                ax.fill(*corners.T, color=c, alpha=0.16, lw=0.6)
                lim = max(lim, 1.12 * float(np.max(np.abs(corners))))
                band_shown = True
            lim = max(lim, 1.12 * float(np.max(np.abs([p1, p2]))))
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=c, lw=1.5, alpha=0.9,
                    ls="-" if ch else "--")
            ax.annotate("", xy=(p1 + (p2 - p1) * 0.55), xytext=p1,
                        arrowprops=dict(arrowstyle="-|>", color=c, lw=1.7))
            ax.plot([p[0]], [p[1]], "o", color=c, ms=4)
            if ch and ch.get("blocked"):
                ax.plot([p2[0]], [p2[1]], "x", color=c, ms=7, mew=2)
            ax.text(p2[0] * 1.06, p2[1] * 1.06,
                    f"NBI-{i + 1} ({'co' if beam.co_current else 'ctr'})"
                    + (" blocked" if ch and ch["blocked"] else " misses" if ch is None else ""),
                    color=c, fontsize=7, ha="center", va="center")
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal", adjustable="box")
        ax.set_title(f"{result.device} · Beam targeting (top view)", fontsize=10, fontweight="bold")
        ax.set_xlabel("X [m]" + ("\nShading: schematic aperture band" if band_shown else ""))
        ax.set_ylabel("Y [m]")
        ax.grid(alpha=0.2)

    @staticmethod
    def _draw_equilibrium_contours(ax, equilibrium, *, color, linestyle="-"):
        for level in (0.2, 0.4, 0.6, 0.8):
            ax.plot(*equilibrium.surface(np.sqrt(level)), color=color, linestyle=linestyle,
                    lw=0.9, alpha=0.85, gid="psi-contour")

    @staticmethod
    def _draw_magnetic_axis(ax, axis):
        ax.plot(*axis, marker="X", ms=10, markeredgewidth=1.2, color="#d62728",
                markeredgecolor="white", zorder=5, gid="magnetic-axis", label="Magnetic axis")

    @staticmethod
    def _draw_plasma_cross_section(ax, result):
        """Draw the poloidal geometry for the model that produced the plot."""
        model = result.model
        selection = result.equilibrium_name
        numerical = selection != "Analytical Miller" and selection != DEFAULT_EQUILIBRIUM
        if selection == DEFAULT_EQUILIBRIUM:
            p = model.plasma
            theta = np.linspace(0, 2 * np.pi, 400)
            alpha = np.arcsin(np.clip(p.triangularity, -0.999, 0.999))
            r = p.major_radius + p.minor_radius * np.cos(theta + alpha * np.sin(theta))
            z = p.elongation * p.minor_radius * np.sin(theta)
        else:
            equilibrium = model.equilibrium
            r, z = equilibrium.boundary.contour()
            if numerical:
                r_grid, z_grid, psi = result.poloidal_flux_grid
                limits = sorted((equilibrium.psi_axis, equilibrium.psi_edge))
                mesh = ax.pcolormesh(r_grid, z_grid, psi, shading="auto", cmap="viridis",
                                     vmin=limits[0], vmax=limits[1], rasterized=True, gid="psi-colormap")
                mesh.set_clip_path(Polygon(np.column_stack((r, z)), transform=ax.transData))
                colorbar = ax.figure.colorbar(mesh, ax=ax, location="bottom", shrink=0.9, pad=0.08)
                colorbar.set_label(r"$\psi$ [Wb/rad]", fontsize=8)
                colorbar.ax.tick_params(labelsize=7)
                colorbar.ax.set_gid("plasma-flux-colorbar")
            contour_color = "white" if numerical else "#397d9c"
            HIJassApp._draw_equilibrium_contours(ax, equilibrium, color=contour_color)
        axis = (p.major_radius, 0.0) if selection == DEFAULT_EQUILIBRIUM else equilibrium.axis
        HIJassApp._draw_magnetic_axis(ax, axis)
        ax.plot(r, z, color="#263b4a", lw=1.3, label="_nolegend_", gid="plasma-boundary", zorder=3)
        title = selection + (r" · $\psi_N$ contours" if selection == "Analytical Miller" else "")
        ax.set(title=title, xlabel="R [m]", ylabel="Z [m]", aspect="equal")
        ax.title.set_fontsize(9)
        ax.xaxis.label.set_fontsize(8)
        ax.yaxis.label.set_fontsize(8)
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.15)
        ax.set_gid("plasma-cross-section")

    @staticmethod
    def _draw_beam_poloidal(ax, result, chords, colors):
        p = result.model.plasma
        R0, a = p.major_radius, p.minor_radius
        theta = np.linspace(0.0, 2.0 * np.pi, 240)
        model = result.model
        HIJassApp._draw_plasma_cross_section(ax, result)
        post = p.centrepost_radius if p.centrepost_radius > 0.0 else R0 - a
        ax.axvline(post, color="0.65", ls=":", lw=0.8)
        for i, (beam, chord) in enumerate(zip(result.model.beams, chords), 1):
            color = colors[i - 1]
            Rt = R0 if beam.tangent_R_m is None else beam.tangent_R_m
            Zt, tilt = beam.tangent_Z_m, beam.vertical_angle_deg
            width, height = beam.beam_width_m, beam.beam_height_m
            cos_tilt = np.cos(np.radians(tilt))
            direction = "co" if beam.co_current else "counter"
            ax.plot(Rt, Zt, marker="+", ms=9, color=color, linestyle="none",
                    label=f"NBI-{i} ({direction}), tilt {tilt:+g}°  ·  Rₜ={Rt:g}, Zₜ={Zt:g} m")
            if width > 0.0 or height > 0.0:
                ax.fill(Rt + 0.5 * width * np.cos(theta), Zt + 0.5 * height / cos_tilt * np.sin(theta),
                        color=color, alpha=0.16, lw=0.8)
                du, dv, _ = physics.beam_ray_bundle(width, height, a)
                ray_R, ray_Z = Rt + du, Zt + dv / cos_tilt
                if result.equilibrium == DEFAULT_EQUILIBRIUM:
                    _, _, _, hit = physics.tangential_chords(
                        R0, a, p.elongation, ray_R, ray_Z, R_centrepost_m=post,
                        n_samples=11, vertical_angle_deg=tilt)
                else:
                    hit = model.beam_aperture_hits(i - 1)
                ax.scatter(ray_R[hit], ray_Z[hit], s=7, color=color, alpha=0.65, linewidths=0)
                ax.scatter(ray_R[~hit], ray_Z[~hit], s=12, facecolors="none", edgecolors=color, linewidths=0.6)
            if chord is not None:
                rad, z = chord["R"], chord["Z"]
                ax.plot(rad, z, color=color, lw=1.4)
                if tilt != 0.0:
                    i0, i1 = len(rad) // 5, 2 * len(rad) // 5
                    ax.annotate("", xy=(rad[i1], z[i1]), xytext=(rad[i0], z[i0]),
                                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.1))
        ax.set_aspect("equal", adjustable="box")
        ax.set_title(f"Poloidal view · {ax.get_title()}")
        xlabel = "R [m]\nFilled / hollow dots: traced ray hits / misses"
        if result.equilibrium == DEFAULT_EQUILIBRIUM:
            xlabel += " · Elliptical tracing"
        ax.set_xlabel(xlabel)
        ax.title.set_fontsize(10)
        ax.xaxis.label.set_fontsize(8)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), frameon=False, fontsize=8)
        ax.grid(alpha=0.2)

    def _render_deposition(self, result: Result):
        op = result.op
        model = result.model
        plasma = model.plasma
        fig = self.dep_fig
        fig.clear()
        Te = op.Te_keV if self._available(op.Te_keV) else 10.0
        colors = ["tab:blue", "tab:orange", "tab:green", "tab:red"]
        chords = ([model.beam_axis(i) for i in range(len(model.beams))]
                  if result.equilibrium != DEFAULT_EQUILIBRIUM else
                  [self._beam_chord_samples(b, plasma, Te) for b in model.beams])
        components = model.beam_components()
        line_losses = self._beamline_loss_fractions(self._beamline_power_stages(result))

        if self.dep_view_var.get() == "Geometry":
            fig.set_layout_engine("constrained")
            top_ax, poloidal_ax = fig.subplots(1, 2)
            self._draw_beam_top(top_ax, result, chords, colors)
            self._draw_beam_poloidal(poloidal_ax, result, chords, colors)
            fig.suptitle("Beam axes and aperture geometry", fontsize=11)
            self.dep_canvas.draw_idle()
            return
        fig.set_layout_engine("constrained")
        grid = fig.add_gridspec(2, 2)

        # (2) attenuation + birth rate along the beam ---------------------
        ax = fig.add_subplot(grid[0, 0])
        ax2 = ax.twinx()
        shine_lines = []
        for i, ch in enumerate(chords):
            f_shine, _, _ = line_losses[i]
            if f_shine is not None:
                shine_lines.append(f"NBI-{i + 1} solver: shine {f_shine:.1%} · capture {1.0 - f_shine:.1%}")
            beam = model.beams[i]
            if ch is None or beam.power_MW <= 0.0 or beam.energy_fractions[0] == 0.0:
                continue
            c = colors[i % len(colors)]
            distance = ch["s"]
            steps = np.diff(distance)
            gaps = np.flatnonzero(steps > 2.5 * np.median(steps)) + 1 if steps.size else []
            birth = ch["birth"]
            peak = np.max(birth, initial=0.0)
            for segment, (x, survival, source) in enumerate(zip(
                np.split(distance, gaps), np.split(ch["survival"], gaps), np.split(birth, gaps),
            )):
                ax.plot(x, survival, color=c, lw=1.6,
                        label=f"NBI-{i + 1} survival" if segment == 0 else None)
                smoothed = np.convolve(np.pad(source, 1, mode="edge"), [0.2, 0.6, 0.2], mode="valid")
                ax2.plot(x, smoothed / (peak if peak > 0 else 1.0), color=c, lw=1.2, ls=":",
                         label=f"NBI-{i + 1} birth rate" if segment == 0 else None)
        ax.set_xlabel("distance along beam from plasma entry [m]")
        ax.set_ylabel(r"neutral survival $I(s)/I_0$")
        ax.set_ylim(0.0, 1.03)
        ax2.set_ylabel("fast-ion birth rate (norm.)")
        ax2.set_ylim(0.0, 1.05)
        ax.set_title("Neutral preview: beam axis, full energy", fontsize=10)
        ax.grid(alpha=0.2)
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        if h1 or h2:
            ax.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper right")
        if shine_lines:
            ax.text(0.97, 0.5, "\n".join(["All-component beamline totals", *shine_lines]), transform=ax.transAxes,
                    fontsize=7.5, va="center", ha="right",
                    bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))

        # (3) confined fast-ion birth power on the solver's flux surfaces
        ax = fig.add_subplot(grid[1, 0])
        edges = np.linspace(0.0, 1.0, 26)
        total = np.zeros(len(edges) - 1)
        notes = []
        plotted = 0
        unavailable = False
        line_bins = [[] for _ in model.beams]
        for index, (line, beam) in enumerate(components):
            bins = self._deposition_power_bins(op, beam, index, result.volume_m3, edges)
            line_bins[line].append((beam, bins))
        for i, rows in enumerate(line_bins):
            if not rows or any(bins is None for _, bins in rows):
                notes.append(f"NBI-{i + 1}: spatial profile unavailable (N/A)")
                unavailable = True
                continue
            power_mw = np.sum([bins for _, bins in rows], axis=0)
            if not np.any(power_mw):
                notes.append(f"NBI-{i + 1}: zero deposited power")
                continue
            c = colors[i % len(colors)]
            self._plot_smoothed_bins(ax, edges, power_mw, color=c, lw=1.3, label=f"NBI-{i + 1}")
            total += power_mw
            plotted += 1
            for beam, bins in rows:
                if not np.any(bins):
                    continue
                rc = self._orbit_cutoff_rho(beam, plasma)
                if rc is not None and rc < 0.999:
                    ax.axvline(rc, color=c, ls="--", lw=1.0, alpha=0.75,
                               label=f"NBI-{i + 1} {beam.beam_energy_keV:g} keV cutoff")
        if plotted > 1 and not unavailable:
            self._plot_smoothed_bins(ax, edges, total, color="k", lw=2.0, label="total")
        if notes:
            ax.text(0.03, 0.97, "\n".join(notes), transform=ax.transAxes, va="top", fontsize=8)
        radial_label = ("normalised flux radius" if result.equilibrium == DEFAULT_EQUILIBRIUM
                        else "normalised volume radius")
        ax.set_xlabel(radial_label + r" $\rho$")
        ax.set_ylabel(r"birth power [MW per unit $\rho$]")
        ax.set_title("Confined fast-ion birth power", fontsize=10)
        ax.set_xlim(0.0, 1.0)
        ax.grid(alpha=0.2)
        if plotted:
            ax.legend(fontsize=7, loc="upper right")

        heating_ax = fig.add_subplot(grid[0, 1])
        for channel, label, color in (("e", "Electrons", "#0072b2"), ("i", "Ions", "#d55e00")):
            heating = self._nbi_heating_bins(result, components, edges, channel)
            if heating is not None:
                self._plot_smoothed_bins(heating_ax, edges, heating, color=color,
                                         label=f"{label} · {heating.sum():.3g} MW")
        if heating_ax.lines:
            heating_ax.set(title="NBI heating to electrons and ions", xlabel=radial_label + r" $\rho$",
                           ylabel=r"Heating [MW per unit $\rho$]", xlim=(0, 1), ylim=(0, None))
            heating_ax.legend(fontsize=8)
            heating_ax.grid(alpha=0.2)
        else:
            self._unavailable_plot(heating_ax, "NBI heating to electrons and ions")

        ax = fig.add_subplot(grid[1, 1])
        if op.feasible:
            moments = self._fast_ions(result)
            total = bin_fast_ion_spectrum(moments)
            active_energies = {beam.beam_energy_keV for _, beam in components if beam.power_MW > 0}
            multi_energy = len(active_energies) > 1
            edges, overlap = self._spectrum_display_bins(
                total.grids["energy_edge"].coordinates[0].values, multi_energy)
            passes = 2 if multi_energy else 1
            for part, (i, beam) in zip(moments.snapshot.beam_components, components):
                if beam.power_MW <= 0.0:
                    continue
                spectrum = bin_fast_ion_spectrum(moments, scope="component", entity=part.id)
                quantity = spectrum.quantities["population_per_keV"]
                if quantity.values is not None:
                    self._plot_smoothed_bins(ax, edges, self._spectrum_display_contents(quantity.values, overlap),
                                         passes=passes,
                              color=colors[i % len(colors)],
                              linestyle={1: "-", 2: "--", 3: ":"}.get(part.energy_harmonic, "-"),
                              label=f"NBI-{i + 1} {part.species} {beam.beam_energy_keV:g} keV")
            quantity = total.quantities["population_per_keV"]
            if quantity.values is not None:
                self._plot_smoothed_bins(ax, edges, self._spectrum_display_contents(quantity.values, overlap),
                                         passes=passes,
                          color="black", linewidth=1.4, linestyle="-.", label="Total")
            if quantity.availability != "available" and ax.lines:
                ax.text(0.03, 0.97, "Incomplete spectrum", transform=ax.transAxes, va="top", fontsize=8)
        if ax.lines:
            ax.set(xlabel="Energy [keV]", ylabel="Particles / keV", ylim=(0, None))
            survival = " · delayed survival" if moments.numerical.settings["delayed_time_samples"] else ""
            ax.set_title(f"Volume-integrated residence spectrum{survival}", fontsize=9)
            if multi_energy:
                ax.text(0.02, 0.98, "Display-smoothed", transform=ax.transAxes,
                        va="top", fontsize=7, color="0.35")
            ax.grid(alpha=0.2)
            ax.legend(fontsize=7)
        else:
            self._unavailable_plot(ax, "Volume-integrated residence spectrum")

        self.dep_canvas.draw_idle()

    # --------------------------------------------------------- references tab
    def _build_references(self, parent):
        self.ref_frame = ScrollFrame(parent, label_text="References for the active models")
        self.ref_frame.pack(fill="both", expand=True, padx=4, pady=(4, 2))
        self.ref_frame.grid_columnconfigure(0, weight=1)

        bar = ctk.CTkFrame(parent)
        bar.pack(fill="x", padx=4, pady=(2, 4))
        self._make_logo(bar).pack(side="left", padx=(6, 8), pady=6)
        ctk.CTkLabel(bar, text="Spotted something strange?  Please report it.",
                     anchor="w").pack(side="left", padx=(0, 8))
        ctk.CTkButton(bar, text="Send feedback", width=110,
                      command=self._open_feedback_mail).pack(side="left", padx=4)
        ctk.CTkButton(bar, text="HI-FNS on GitHub", width=140,
                      command=lambda: webbrowser.open(REPO_URL)).pack(side="left", padx=4)
        # human-readable, scraper-unfriendly (no literal user@host anywhere)
        ctk.CTkLabel(bar, text=f"{_FEEDBACK_USER}  [at]  {_FEEDBACK_HOST}",
                     text_color="gray", font=ctk.CTkFont(size=11)).pack(side="left", padx=8)

    def _open_feedback_mail(self):
        addr = _FEEDBACK_USER + "@" + _FEEDBACK_HOST
        webbrowser.open("mailto:" + addr + "?subject=" + "HI-FNS%20feedback")

    def _make_logo(self, parent, px: int = 44):
        try:
            img = Image.open(_LOGO_PATH)
        except OSError:
            return self._draw_default_logo(parent, px)
        logo_img = ctk.CTkImage(light_image=img, dark_image=img, size=(px, px))
        label = ctk.CTkLabel(parent, image=logo_img, text="")
        label._logo_image = logo_img
        return label

    def _draw_default_logo(self, parent, px: int = 44):
        fig = Figure(figsize=(px / 100.0, px / 100.0), dpi=100)
        fig.patch.set_alpha(0.0)
        ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
        ax.set_xlim(-1.35, 1.35)
        ax.set_ylim(-1.35, 1.35)
        ax.set_aspect("equal", adjustable="box")
        ax.axis("off")
        cols = ["#e6194B", "#3cb44b", "#4363d8"]
        for k in range(3):
            a0 = np.deg2rad(90.0 + k * 120.0 + 6.0)
            a1 = np.deg2rad(90.0 + (k + 1) * 120.0 - 30.0)
            t = np.linspace(a0, a1, 24)
            ax.plot(np.cos(t), np.sin(t), color=cols[k], lw=3.0, solid_capstyle="round")
            p = np.array([np.cos(a1), np.sin(a1)])
            tang = np.array([-np.sin(a1), np.cos(a1)])
            ax.annotate("", xy=(p + tang * 0.02), xytext=(p - tang * 0.30),
                        arrowprops=dict(arrowstyle="-|>", color=cols[k], lw=2.4))
        canvas = FigureCanvasTkAgg(fig, master=parent)
        canvas.draw()
        return canvas.get_tk_widget()

    def _active_reference_keys(self, model, *, native_rotation=False, parra_rotation=False, kinetic_rotation=False):
        """(group title -> [ref keys]) for a model snapshot."""
        plasma = model.plasma
        ee, ei = plasma.tau_Ee_mode, plasma.tau_Ei_mode
        orbit = plasma.orbit_model
        shine = {beam.shine_through_model for beam in model.beams}
        groups: dict[str, list[str]] = {}

        groups["Machine geometry"] = ["__machine__"]

        stop = []
        if shine & {"riviere", "manual"}:
            stop.append("riviere")
        if "janev_suzuki" in shine:
            stop.append("janev_suzuki")
        if "suzuki" in shine:
            stop.append("suzuki")
        stop.append("stix")
        groups["Beam stopping / deposition"] = stop

        conf = []
        modes = {ee, ei}
        if "iter98y2" in modes:
            conf.append("iter98y2")
        if "kaye_nstx_lmode" in modes or "kaye_nstx_hmode" in modes:
            conf.append("kaye_nstx")
        if "neoclassical" in modes:
            conf += ["neoclassical_ch", "wesson"]
        if "neoclassical_arbA" in modes:
            conf += ["helander_arbA", "helander_sigmar", "linliu_miller",
                     "hinton_wiley", "satake_fow", "uckan"]
        if not conf:
            conf = ["iter98y2"]
        groups["Confinement model"] = conf

        if plasma.enable_orbit_loss:
            if orbit in ("st_meanshift", "st_pitch", "st_pphi"):
                groups["First-orbit loss model"] = [
                    "akers_start", "gwb1981", "linliu_miller", "uckan", "goldston_rutherford"]
            else:
                groups["First-orbit loss model"] = ["wesson", "goldston_rutherford"]

        prim = ["bosch_hale", "nrl"]
        if plasma.enable_equipartition:
            prim.append("nrl")
        groups["Fusion & plasma primitives"] = list(dict.fromkeys(prim))

        cx_mode = plasma.cx_model
        if cx_mode == "manual_fraction":
            groups["Charge-exchange loss"] = ["pppl1280_cx"]
        else:
            groups["Charge-exchange loss"] = [
                "janev_smith_1993", "swaczyna_2024", "freeman_jones_1974", "pppl1280_cx"]

        groups.update(self._rotation_reference_keys(model, native_rotation=native_rotation,
                                                    parra_rotation=parra_rotation, kinetic_rotation=kinetic_rotation))
        return groups

    @staticmethod
    def _rotation_reference_keys(model, *, native_rotation=False, parra_rotation=False, kinetic_rotation=False):
        if kinetic_rotation:
            return {"Collisionless midplane rotation": ["rotation_sorokina", "rotation_desktop"]}
        groups = {}
        if parra_rotation:
            groups["Parra intrinsic rotation"] = ["rotation_parra", "rotation_desktop"]
        if native_rotation:
            groups["Native 1D toroidal rotation"] = ["rotation_native", "rotation_desktop"]
        elif model.plasma.rotation_model == "momentum_balance":
            groups["0D momentum balance"] = ["rotation_desktop", "wesson", "stix"]
        elif model.plasma.rotation_model == "manual":
            groups["Manual mean toroidal velocity"] = ["rotation_desktop"]
        return groups

    def _render_references(self):
        for child in self.ref_frame.winfo_children():
            child.destroy()
        if self.last_result is None:
            return
        device = self.last_result.device
        row = 0
        groups = self._active_reference_keys(self.last_result.model,
                                              native_rotation=self.last_result.rotation_settings is not None,
                                              parra_rotation=self.last_result.parra_rotation,
                                              kinetic_rotation=isinstance(self.last_result.rotation_settings,
                                                                          KineticRotationSettings))
        for title, keys in groups.items():
            ctk.CTkLabel(self.ref_frame, text=title, anchor="w",
                         font=ctk.CTkFont(size=13, weight="bold")).grid(
                row=row, column=0, sticky="w", padx=6, pady=(10, 2))
            row += 1
            seen = set()
            for key in keys:
                if key == "__machine__":
                    rows = MACHINE_REFERENCES.get(
                        device, [(f"{device}: no reference on file.", "")])
                else:
                    if key in seen:
                        continue
                    seen.add(key)
                    rows = [REFERENCES.get(key, (key, ""))]
                for cite, url in rows:
                    line = ctk.CTkFrame(self.ref_frame, fg_color="transparent")
                    line.grid(row=row, column=0, sticky="ew", padx=6, pady=1)
                    line.grid_columnconfigure(0, weight=1)
                    ctk.CTkLabel(line, text="- " + cite, anchor="w", justify="left",
                                 wraplength=760).grid(row=0, column=0, sticky="w")
                    if url:
                        ctk.CTkButton(line, text="open", width=54,
                                      command=lambda u=url: webbrowser.open(u)).grid(
                            row=0, column=1, padx=(8, 0))
                    row += 1
        ctk.CTkLabel(self.ref_frame, anchor="w", text_color="gray", wraplength=760,
                     text=("Links are Google Scholar searches (they resolve to the paper) except "
                           "where a DOI is certain. Please flag anything that looks wrong via "
                           "Send feedback.")).grid(row=row, column=0, sticky="w", padx=6, pady=(12, 4))

    def _switch_profile_view(self, _selected):
        if self.last_result is not None:
            self._render_profiles(self.last_result)

    def _render_fast_ion_profiles(self, result):
        moments = self._fast_ions(result)
        fig = self.prof_fig
        fig.clear()
        label = self._fast_ion_label(result.fast_ion_settings.angular_model)
        fig.suptitle(f"Reconstructed fast-ion profiles · {label}", fontsize=11)
        layout = fig.add_gridspec(2, 3)
        grid = moments.grids.get("deposition_rho")
        for index, (key, title, unit, scale) in enumerate((
            ("density", "Fast-ion density", "10¹⁹ m⁻³", 1e19),
            ("mean_energy", "Population-weighted mean energy", "keV", 1),
            ("energy_density", "Stored energy density", "kJ/m³", 1e3),
            ("pressure_parallel", "Parallel pressure", "kPa", 1e3),
            ("pressure_perpendicular", "Perpendicular pressure", "kPa", 1e3),
            ("pressure_kinetic", "Kinetic scalar pressure", "kPa", 1e3),
        )):
            ax = fig.add_subplot(layout[index // 3, index % 3])
            quantity = moments.quantities[f"reconstructed.total.profile.{key}"]
            if grid is None or quantity.values is None:
                self._unavailable_plot(ax, title)
                continue
            rho = grid.coordinates[0].values
            beamlines = moments.quantities[f"reconstructed.beamline.profile.{key}"]
            if beamlines.values is not None:
                styles = (("tab:blue", "-"), ("tab:orange", "--"))
                for index, (values, (color, style)) in enumerate(zip(beamlines.values, styles), start=1):
                    ax.plot(rho, np.asarray(values, dtype=float) / scale, color=color,
                            linestyle=style, label=f"NBI-{index}")
            ax.plot(rho, np.asarray(quantity.values, dtype=float) / scale, color="black",
                    linewidth=1.4, linestyle="-.", label="Total")
            ax.legend(fontsize=8)
            ax.set(title=title, xlabel="ρ", ylabel=unit)
            ax.grid(alpha=0.25)
        self.prof_canvas.draw_idle()

    def _render_profiles(self, result: Result):
        if self.profile_view.get() == "Fast Ions":
            self._render_fast_ion_profiles(result)
            return
        model = result.model
        op = result.op
        plasma = model.plasma
        rho = model.rho_grid()
        density = model.density_profile(rho)
        prof_on = getattr(plasma, "profile_averaging", False)
        te_c = op.Te0_keV if prof_on else op.Te_keV
        ti_c = op.Ti0_keV if prof_on else op.Ti_keV
        fig = self.prof_fig
        fig.clear()
        if not op.feasible or not self._available(te_c, ti_c):
            self._unavailable_plot(fig.add_subplot(111), "Operating-point profiles")
            self.prof_canvas.draw_idle()
            return
        te_profile = model.temperature_profile(rho, te_c)
        ti_profile = model.temperature_profile(rho, ti_c, ion=True)

        grid = fig.add_gridspec(2, 3, height_ratios=(3, 1))
        ax_n = fig.add_subplot(grid[0, 0])
        ax_n.plot(rho, density / 1e20, label=r"$n_e$")
        if not prof_on and self._available(op.nb0_m3):
            ax_n.plot(rho, np.full_like(rho, op.nb0_m3 / 1e20), label=r"$n_b$ (flat)")
        elif (prof_on and len(op.rho_profile) > 1 and len(op.rho_profile) == len(op.nb_profile_m3)
              and np.all(np.isfinite(op.nb_profile_m3))):
            ax_n.plot(op.rho_profile, np.asarray(op.nb_profile_m3) / 1e20, label=r"$n_b$")
        else:
            ax_n.text(0.03, 0.97, "Fast-ion density profile: N/A",
                      transform=ax_n.transAxes, va="top", fontsize=8)
        if prof_on and len(op.rho_profile) > 1 and len(op.rho_profile) == len(op.n_fuel_profile_m3):
            ion_rho = np.asarray(op.rho_profile)
            fuel = np.asarray(op.n_fuel_profile_m3)
        else:
            ion_rho = rho
            fuel = op.n_thermal_m3 * density / op.ne0_m3
        ne_unit, impurity_unit = physics.compute_charge_neutrality(1.0, plasma.effective_charge)
        impurity = (impurity_unit / ne_unit) * model.density_profile(ion_rho)
        ax_n.plot(ion_rho, (fuel + impurity) / 1e20, label="Thermal ions", linestyle="--")
        ax_n.set(title=r"Density profiles, $p_n=%.2f$" % plasma.density_peaking,
                 xlabel=r"$\rho$", ylabel=r"Density [$10^{20}\,\mathrm{m}^{-3}$]")
        ax_n.grid(alpha=0.3)
        if ax_n.lines and len(ax_n.lines) > 1:
            ax_n.legend(fontsize=8)

        ax_t = fig.add_subplot(grid[0, 1])
        ax_t.plot(rho, te_profile, label=r"$T_e$")
        ax_t.plot(rho, ti_profile, label=r"$T_i$")
        p_ti_show = plasma.temp_peaking if plasma.temp_peaking_i < 0 else plasma.temp_peaking_i
        ax_t.set(title="Temperature", xlabel=r"$\rho$", ylabel=r"$T$ [keV]")
        ax_t.grid(alpha=0.3)
        ax_t.legend(fontsize=8)

        # tau_S(rho): local thermalization time from the local n_e(rho), T_e(rho).
        # n_e and T_e can have very different peaking, so they don't reach their
        # (unphysical, edge-of-grid) zero at the same rho -- floor each one
        # independently as a safety net against div-by-zero, but also drop the
        # last few grid points, where whichever profile floors first would
        # otherwise show up as an artificial kink right at rho=1.
        ax_tau = fig.add_subplot(grid[0, 2])
        edge_cut = max(len(rho) - 4, 1)
        rho_tau = rho[:edge_cut]
        ne_floor = np.maximum(density[:edge_cut], 1.0e17)
        te_floor = np.maximum(te_profile[:edge_cut], 0.05)
        for i, beam in model.beam_components():
            if beam.power_MW <= 0.0:
                continue
            sp = beam.species.upper()
            eb = beam.beam_energy_keV
            tau_prof = np.array([
                physics.thermalization_time(float(ne_i), float(te_i), eb, sp)
                for ne_i, te_i in zip(ne_floor, te_floor)
            ])
            ax_tau.plot(rho_tau, tau_prof * 1e3, label=f"NBI-{i + 1} · {eb:.0f} keV")
        ax_tau.set(title="Thermalization",
                   xlabel=r"$\rho$", ylabel=r"$\tau_S$ [ms]")
        ax_tau.set_yscale("log")
        ax_tau.grid(alpha=0.3, which="both")
        if ax_tau.lines:
            key = fig.add_subplot(grid[1, 2])
            key.set_axis_off()
            handles, labels = ax_tau.get_legend_handles_labels()
            key.legend(handles, labels, loc="center", fontsize=7, frameon=False,
                       title="Thermalization curves", title_fontsize=7,
                       handlelength=1.2, borderaxespad=0)

        ax_f = fig.add_subplot(grid[1, :2])
        ax_f.axis("off")
        ax_f.text(0, 0.85, "Profile parameters", fontsize=10, weight="bold")
        ax_f.text(0, 0.60, r"$n_e(\rho)=n_{e0}(1-\rho^2)^{2p_n}$", fontsize=8)
        ax_f.text(0, 0.40, r"$T_{e,i}(\rho)=T_{e0,i0}(1-\rho^2)^{2p_T}$", fontsize=8)
        ax_f.text(0, 0.20, rf"$p_{{Te}}={plasma.temp_peaking:.2f}$, $p_{{Ti}}={p_ti_show:.2f}$",
                  fontsize=8)

        for ax in fig.axes:
            ax.title.set_fontsize(9)
            ax.xaxis.label.set_fontsize(8)
            ax.yaxis.label.set_fontsize(8)
            ax.tick_params(which="both", labelsize=7)
        self.prof_canvas.draw_idle()

    def _render_scan_plot(self):
        if not getattr(self, "scan", None):
            return
        selected = self.observable_var.get()
        keys = self.OBSERVABLES[self.DISPLAY_GROUPS[selected]]
        fig = self.scan_fig
        fig.clear()
        fig.set_layout_engine("constrained")
        density_axis = self.scan["n_e"] / 1e20
        if len(keys) > 2:
            layout = fig.add_gridspec(2, 2)
            axes_list = [fig.add_subplot(layout[row, col]) for row in range(2) for col in range(2)]
            for ax, key in zip(axes_list, keys):
                finite = np.isfinite(self.scan[key])
                ax.plot(density_axis[finite], self.scan[key][finite], marker="o", ms=3,
                        label=self.LATEX_NAMES[key])
                ax.set_title(f"{self.LATEX_NAMES[key]} [${self.LATEX_UNITS[self.UNITS[key]]}$]")
                ax.set_xlabel(r"$n_e$ [$10^{20}\,\mathrm{m}^{-3}$]")
                ax.grid(alpha=0.3)
                ax.legend()
                if key == "Y_neutron_bb" and not getattr(self.model.plasma, "enable_beam_beam", False):
                    ax.set_ylim(-1.0, 1.0)
                    ax.text(0.5, 0.5, "beam-beam fusion off\n(Losses section)", ha="center", va="center",
                            transform=ax.transAxes, fontsize=9, color="0.45")
            if len(axes_list) > len(keys) and set(keys) == {"n_D", "n_T", "n_b"}:
                ax4 = axes_list[len(keys)]
                species = {b.species.upper() for b in self.model.beams if b.power_MW > 0.0}
                target_key = "n_T" if species == {"D"} else "n_D" if species == {"T"} else None
                reason = None
                if target_key is None:
                    if not species:
                        reason = "No active neutral beams"
                    elif species == {"H"}:
                        reason = "Hydrogen beams have no modeled fusion target"
                    else:
                        reason = "Fast-ion density by species is unavailable\nfor mixed-beam scans"
                else:
                    target = self.scan[target_key]
                    density = self.scan["n_b"]
                    valid = np.isfinite(target) & (target > 0.0) & np.isfinite(density)
                    if np.any(valid):
                        target_sub = target_key[-1]
                        ax4.plot(density_axis[valid], density[valid] / target[valid], marker="o", ms=3,
                                 color="tab:purple", label=fr"$n_{{b0}}/n_{{{target_sub}}}$")
                        ax4.set_title("Fast-ion / D-T target-ion density ratio")
                        ax4.set_xlabel(r"$n_e$ [$10^{20}\,\mathrm{m}^{-3}$]")
                        ax4.grid(alpha=0.3)
                        ax4.legend()
                    else:
                        reason = "No positive D-T target-ion density in this scan"
                if reason is not None:
                    ax4.set_title("Fast-ion / D-T target-ion density ratio")
                    ax4.text(0.5, 0.5, reason, ha="center", va="center",
                             transform=ax4.transAxes, fontsize=9, wrap=True)
                    ax4.set_xticks([])
                    ax4.set_yticks([])
        else:
            ax = fig.add_subplot(111)
            for key in keys:
                finite = np.isfinite(self.scan[key])
                ax.plot(density_axis[finite], self.scan[key][finite], marker="o", ms=3,
                        label=f"{self.LATEX_NAMES[key]} [${self.LATEX_UNITS[self.UNITS[key]]}$]")
            ax.set_xlabel(r"$n_e$ [$10^{20}\,\mathrm{m}^{-3}$]")
            ax.grid(alpha=0.3)
            ax.legend()
            if set(keys) == {"Te", "Ti"}:
                all_vals = np.concatenate([self.scan[k][np.isfinite(self.scan[k])] for k in keys])
                top = min(float(all_vals.max()), 100.0) if all_vals.size else 100.0
                ax.set_ylim(0.0, top)
        vmin = self.scan["n_e_valid_min"][0]
        vmax = self.scan["n_e_valid_max"][0]
        plasma = self.model.plasma
        equip_on = plasma.enable_equipartition
        alpha_on = plasma.alpha_heating
        eq_sensitive = selected in self.EQUIP_SENSITIVE
        al_sensitive = selected in self.ALPHA_SENSITIVE
        valid_range = f"{self._fmt(vmin, '{:.2e}')} .. {self._fmt(vmax, '{:.2e}')}" if self._available(vmin, vmax) else "N/A"
        suptitle = rf"Valid $n_e$ range: {valid_range} m$^{{-3}}$"
        tags = []
        if eq_sensitive:
            tags.append("equipartition ON (Te, Ti coupled)" if equip_on else "equipartition off")
        if al_sensitive:
            tags.append(f"alpha self-heating ON (f={plasma.f_alpha:.2g})" if alpha_on
                        else "alpha self-heating off")
        if tags:
            suptitle += "\n" + " | ".join(tags)
        fig.suptitle(suptitle, fontsize=10)
        self.scan_canvas.draw_idle()

        self.scan_text.delete("1.0", "end")
        eq_tag = "ON (Te,Ti coupled)" if equip_on else "off"
        al_tag = f"ON (f={plasma.f_alpha:.2g})" if alpha_on else "off"
        self.scan_text.insert("end", f"e-i equipartition: {eq_tag}"
                              f"{'  <- affects this group' if eq_sensitive else ''}\n")
        self.scan_text.insert("end", f"alpha self-heating: {al_tag}"
                              f"{'  <- affects this group' if al_sensitive else ''}\n\n")
        self.scan_text.insert("end", "Requested n_e: %.3e .. %.3e m^-3\n"
                              % (self.model.plasma.n_e_min, self.model.plasma.n_e_max))
        self.scan_text.insert("end", f"Valid range: {valid_range} m^-3\n\n")
        for key in keys:
            vals = self.scan[key][np.isfinite(self.scan[key])]
            if vals.size:
                self.scan_text.insert("end", f"{key} [{self.UNITS[key]}]: {vals.min():.4g} .. {vals.max():.4g}\n")
            else:
                self.scan_text.insert("end", f"{key} [{self.UNITS[key]}]: no feasible values\n")

    def _render_summary(self, result: Result):
        scan = result.scan
        fig = self.sum_fig
        fig.clear()
        fig.suptitle("Density scan · Reduced 0.5D", fontsize=10)
        grid = fig.add_gridspec(4, 4, height_ratios=(1, 1, 1, 2.15))
        axes = [fig.add_subplot(grid[row, col]) for row in range(2) for col in range(4)]
        axes.extend(fig.add_subplot(grid[2, columns]) for columns in (0, 1, slice(2, 4)))
        density_axis = scan["n_e"] / 1e20
        panels = [
            ("Temperature [keV]", lambda ax: (ax.plot(density_axis, scan["Te"], label=r"$T_e$"),
                                              ax.plot(density_axis, scan["Ti"], label=r"$T_i$"))),
            ("Heating [MW]", lambda ax: (ax.plot(density_axis, scan["P_e"], label=r"$P_e$"),
                                         ax.plot(density_axis, scan["P_i"], label=r"$P_i$"))),
            ("Q = P_fus / P_NB", lambda ax: ax.plot(density_axis, scan["Q"])),
            ("Losses [MW]", lambda ax: (ax.plot(density_axis, scan["P_shine-through"], label=r"$P_{shine}$"),
                                        ax.plot(density_axis, scan["P_orbit"], label=r"$P_{prompt}$"),
                                        ax.plot(density_axis, scan["P_cx"], label=r"$P_{cx}$"),
                                        ax.plot(density_axis, scan["P_delayed"], label=r"$P_{delayed}$"),
                                        ax.plot(density_axis, scan["P_lost_total"], label=r"$P_{lost,total}$", color="k"))),
            (r"Species n [$\mathrm{m}^{-3}$]", lambda ax: (ax.plot(density_axis, scan["n_D"], label=r"$n_D$"),
                                                           ax.plot(density_axis, scan["n_T"], label=r"$n_T$"),
                                                           ax.plot(density_axis, scan["n_b"], label=r"$n_b$"))),
            ("Fusion power [MW]", lambda ax: (ax.plot(density_axis, scan["Pf_tot"], label=r"$P_{f,tot}$"),
                                              ax.plot(density_axis, scan["Pf_th"], label=r"$P_{f,th}$"),
                                              ax.plot(density_axis, scan["Pf_b"], label=r"$P_{f,b}$"),
                                              ax.plot(density_axis, scan["Pf_bb"], label=r"$P_{f,bb}$"))),
            ("Times [s]", lambda ax: (ax.plot(density_axis, scan["tau_S"], label=r"$\tau_S$"),
                                      ax.plot(density_axis, scan["tauE_e"], label=r"$\tau_{E,e}$"),
                                      ax.plot(density_axis, scan["tauE_i"], label=r"$\tau_{E,i}$"),
                                      ax.plot(density_axis, scan["tau_IE"], label=r"$\tau_{IE}$"))),
            ("Neutron rate [1/s]", lambda ax: (ax.plot(density_axis, scan["Y_neutron_b"], label=r"$Y_{beam}$"),
                                               ax.plot(density_axis, scan["Y_neutron_th"], label=r"$Y_{th}$"),
                                               ax.plot(density_axis, scan["Y_neutron_bb"], label=r"$Y_{bb}$"),
                                               ax.plot(density_axis, scan["Y_neutron"], label=r"$Y_{full}$", color="k"))),
            ("R = U_fast / U_th", lambda ax: ax.plot(density_axis, scan["R"])),
            ("Pressure [Pa]", lambda ax: (ax.plot(density_axis, scan["Pr_th"], label=r"$p_{th}$"),
                                          ax.plot(density_axis, scan["Pr_fast"], label=r"$p_{fast}$"))),
            ("Toroidal beta [%]", lambda ax: ax.plot(density_axis, scan["beta_T"])),
        ]
        for index, (ax, (title, draw)) in enumerate(zip(axes, panels)):
            draw(ax)
            ax.set_title(title, fontsize=9)
            ax.grid(alpha=0.25)
            ax.tick_params(labelsize=8)
            ax.yaxis.get_offset_text().set_fontsize(8)
            if index >= 8:
                ax.set_xlabel(r"$n_e$ [$10^{20}\,\mathrm{m}^{-3}$]", fontsize=7)
            if title in ("Temperature [keV]", "Heating [MW]", r"Species n [$\mathrm{m}^{-3}$]",
                         "Fusion power [MW]", "Times [s]", "Pressure [Pa]", "Losses [MW]", "Neutron rate [1/s]"):
                ax.legend(fontsize=7, handlelength=1.0, labelspacing=0.25, borderpad=0.25)
        details = fig.add_subplot(grid[3, :])
        details.set_axis_off()
        params = "\n".join(textwrap.fill(line, width=115, subsequent_indent="  ")
                           for line in self._summary_parameters(result).splitlines())
        footer = details.text(0, 0.98, params, transform=details.transAxes,
                              fontsize=8, va="top", family="monospace", linespacing=1.05)
        # The footer has its own row and must not squeeze the plot columns.
        footer.set_in_layout(False)
        self.sum_canvas.draw_idle()

    # --------------------------------------------------------------- helpers
    @staticmethod
    def _delayed_loss_label(plasma):
        k = plasma.delayed_loss_factor
        if not plasma.enable_orbit_loss:
            return f"k={k:g} (inactive with first-orbit off)"
        return f"k={k:g}" + (" (off)" if k == 0.0 else "")

    @staticmethod
    def _confinement_label(plasma):
        modes = plasma.tau_Ee_mode, plasma.tau_Ei_mode
        return next((label for label, pair in CONFINEMENT_MODES.items() if pair == modes),
                    " / ".join(modes))

    @staticmethod
    def _confinement_enhancement_label(plasma):
        h = plasma.tauE_enhancement
        inactive = " (inactive with fixed confinement)" if (
            plasma.tau_Ee_mode == plasma.tau_Ei_mode == "fixed") else ""
        return f"h = {h:.4g}, H = {1.0 + h:.4g}{inactive}"

    @staticmethod
    def _greenwald(p, n_e0: float | None = None):
        """(<n_e>_line, n_GW, <n_e>/n_GW) in m^-3, for on-axis density n_e0
        (default: central_density).  <n_e> = n_e0 * L, L = line-average of the
        (1-rho^2)^(2 p_n) profile shape.  n_GW = Ip[MA]/(pi a^2) x 1e20.
        """
        n_e0 = p.central_density if n_e0 is None else float(n_e0)
        n_gw = (p.plasma_current / 1e6) / (np.pi * max(p.minor_radius, 1e-6) ** 2) * 1e20
        rho = np.linspace(0.0, 1.0, 201)
        # Flat (shape 1) when profile averaging is off, matching the solver.
        p_n = max(p.density_peaking, 0.0) if p.profile_averaging else 0.0
        shape = float(np.mean(np.maximum(1.0 - rho ** 2, 0.0) ** (2.0 * p_n)))
        n_line = n_e0 * shape
        return n_line, n_gw, (n_line / n_gw if n_gw > 0 else float("inf"))

    @staticmethod
    def _effective_beam_shares(beam, index, components):
        return ", ".join(f"{100 * (component.power_MW / beam.power_MW):.8g}% at {component.beam_energy_keV:.8g} keV"
                         for line, component in components if line == index)

    def _assess(self, result: Result) -> str:
        model, op = result.model, result.op
        plasma = model.plasma
        aspect = plasma.major_radius / max(plasma.minor_radius, 1e-6)
        lines = ["ASSUMPTIONS & VALIDITY", "=" * 40, ""]
        lines.append(f"Operating-point equilibrium: {result.equilibrium_name}. Density scan: {DEFAULT_EQUILIBRIUM}.")
        lines.append(f"First-wall flux uses an axisymmetric wall offset {FW_GAP_OVER_A:g}a from the plasma, "
                     "with centre-column and first-crossing shadowing. The diagnostic estimates "
                     "uncollided flux and excludes scattering and blanket transport. The beam–beam "
                     "neutron source follows the beam–target profile when available.")
        lines.append(f"Device: {result.device}    aspect ratio A = R0/a = {aspect:.2f}")
        lines.append(f"B0 = {plasma.bt_sign * plasma.toroidal_field:+.3g} T, "
                     f"Ip = {plasma.ip_sign * plasma.plasma_current / 1e6:+.3g} MA "
                     "(positive is counter-clockwise viewed from above).")
        lines.append("Beam co/counter labels are relative to Ip. Safety factors use field and current magnitudes.")
        lines.append("The shared solver evaluates birth pitch using the signed fields and beam direction.")
        lines.append("Finite aperture: a Gaussian ray bundle truncated at the full elliptic duct outline (2 sigma).")
        stopping = self._stopping_models_text(*(SHINE_MODEL_TO_LABEL.get(b.shine_through_model, b.shine_through_model)
                                               for b in model.beams))
        lines.append(f"NBI stopping model: {stopping}.")
        lines.append("Traced shine-through is ray-weighted. Manual shine-through prescribes total capture.")
        if result.equilibrium == DEFAULT_EQUILIBRIUM:
            lines.append("Aggregate prompt orbit loss uses the beam axis. Consistent ST birth profiles use ray-wise survival.")
        else:
            lines.append("Radial profiles use ρ = √(enclosed volume / total volume). "
                         "Prompt loss is weighted over traced births. "
                         "Stopping uses the existing 10 keV reference temperature.")
            lines.append("Current uses equilibrium birth pitch, field and poloidal area with reduced Cordey and Sauter formulas.")
        lines.append("The neutral preview traces the full-energy axis chord. Beamline totals use all solver components.")
        lines.append("The fast-ion residence spectrum uses deterministic slowing-down from each beam energy. "
                     "The model omits collisional diffusion in speed, which rounds the injection edges and "
                     "populates a tail above each injection energy. Plot smoothing is for display.")
        lines.append("Reference estimate for PONTE, Calculated 2D and a 120 keV D beam: "
                     "the tail e-folding scale is approximately 24 keV. This is a birth-weighted local "
                     "estimate for that reference case. A Fokker–Planck calculation is needed "
                     "to predict the broadened spectrum and above-injection population.")
        lines.append(f"Effective normalized thermal H/D/T fractions: {plasma.hydrogen_fraction:.8g} / "
                     f"{plasma.deuterium_fraction:.8g} / {plasma.tritium_fraction:.8g}.")
        if plasma.effective_charge >= physics.Z_IMPURITY:
            lines.append(f"  Zeff ≥ {physics.Z_IMPURITY:g}: the carbon charge-neutrality model uses its undiluted "
                         "fallback. Other models still receive the specified Zeff.")
        components = model.beam_components()
        for i, beam in enumerate(model.beams, 1):
            if beam.power_MW <= 0.0:
                lines.append(f"  NBI-{i}: off (zero injected power).")
                continue
            shares = self._effective_beam_shares(beam, i - 1, components)
            lines.append(f"  NBI-{i} effective energy shares: {shares}.")
            if beam.tangent_R_m is not None and beam.tangent_R_m < 1e-3:
                lines.append(f"  NBI-{i}: the chord calculation uses a 1 mm floor for tangent R.")
            lines.append(f"  NBI-{i}: W={beam.beam_width_m:g} m, H={beam.beam_height_m:g} m, "
                         f"tilt={beam.vertical_angle_deg:+g} deg, R_t={self._fmt(beam.tangent_R_m)} m, Z_t={beam.tangent_Z_m:g} m")
        n_line, n_gw, f_gw = self._greenwald(plasma)
        lines.append(f"Greenwald (at ne_c={plasma.central_density:.3g} on-axis):"
                     f"  <n_e>_line = n_e0*L = {n_line:.3e}  (L = line-avg of (1-rho^2)^2p_n),"
                     f"  n_GW = Ip/(pi a^2) = {n_gw:.3e} m^-3,  <n_e>/n_GW = {f_gw:.3f}"
                     + ("   ! above the Greenwald limit" if f_gw > 1.0 else ""))
        lines.append(f"Confinement model: {self._confinement_label(plasma)}")
        lines.append(f"  {self._confinement_enhancement_label(plasma)}. Scaling uses tauE = H x tauE_scaling.")
        q0_use = ("orbit and current evaluation" if result.equilibrium == DEFAULT_EQUILIBRIUM
                  else "the reduced Pφ loss model and the density scan")
        if isinstance(result.rotation_settings, KineticRotationSettings):
            if result.rotation_settings.geometry_mode != "fixed_current":
                q0_use += " and kinetic axis pitch"
        lines.append(f"Assumed q0 = {plasma.q0:.4g} (dimensionless), prescribed for {q0_use}.")
        lines.append(f"  tau_Ee_mode = {plasma.tau_Ee_mode}, tau_Ei_mode = {plasma.tau_Ei_mode}")
        if plasma.tau_Ee_mode == "fixed":
            lines.append(f"  fixed tauE,e = {plasma.tauE_e:.4g} s")
        if plasma.tau_Ei_mode == "fixed":
            lines.append(f"  fixed tauE,i = {plasma.tauE_i:.4g} s")
        dirs = ", ".join(f"NBI-{i + 1} {'co' if b.co_current else 'counter'}-current"
                         for i, b in enumerate(model.beams))
        orbit_model = getattr(plasma, "orbit_model", "large_aspect")
        st_orbit = orbit_model in ("st_meanshift", "st_pitch")
        orbit_label = {
            "large_aspect": "large-aspect (q* rho_Li, direction-only mean-shift)",
            "st_meanshift": "ST orbits - mean-shift (arbitrary A: q_a, banana + gyro channels)",
            "st_pitch": "ST orbits - pitch-resolved (co/counter/trapped classes)",
            "st_pphi": "ST orbits - P_phi orbit boundary",
        }.get(orbit_model, orbit_model)
        lines.append(f"First-orbit loss: {'ON' if plasma.enable_orbit_loss else 'off'}  ({dirs})")
        lines.append(f"  orbit model: {orbit_label}")
        a = plasma.minor_radius
        wide = False
        line_stages = self._beamline_power_stages(result)
        for i, (shine, orbit, cx) in enumerate(self._beamline_loss_fractions(line_stages)):
            lines.append(f"  NBI-{i + 1}: shine-through={self._fmt(shine)}, "
                         f"first-orbit={self._fmt(orbit)}, CX={self._fmt(cx)}")
        for index, (i, b) in enumerate(components):
            if b.power_MW <= 0.0:
                continue
            label = f"NBI-{i + 1} ({b.beam_energy_keV:g} keV)"
            sp = b.species.upper()
            rho_li = physics.larmor_radius_m(b.beam_energy_keV, plasma.toroidal_field, sp)
            stages = self._component_power_stages(op, b, index)
            f_orb = self._fmt(op.f_orbit_loss[index] if stages and stages[1] > 0.0 else None, "{:.3f}")
            if orbit_model == "st_pphi":
                lines.append(f"  {label}: solver f_orbit = {f_orb}")
            elif st_orbit:
                w = physics.st_orbit_widths(
                    b.beam_energy_keV, plasma.toroidal_field, plasma.plasma_current / 1e6,
                    plasma.major_radius, a, plasma.elongation, plasma.triangularity, sp)
                f_c = 1.0 - w["f_trap"]
                lines.append(
                    f"  {label}: rho_Li = {rho_li / a:.2f} a,  rho_theta = {w['rho_theta'] / a:.2f} a,  "
                    f"w_pass = {w['w_pass'] / a:.2f} a,  w_ban = {w['w_ban'] / a:.2f} a,")
                lines.append(
                    f"          q_a = {w['q_a']:.1f},  passing f_c = {f_c:.2f} / trapped f_t = {w['f_trap']:.2f},  "
                    f"f_orbit = {f_orb}")
                wide = wide or w["w_ban"] / a > 0.5
            else:
                dr = physics.passing_orbit_width(
                    b.beam_energy_keV, plasma.toroidal_field, plasma.plasma_current / 1e6,
                    plasma.major_radius, a, plasma.elongation, sp)
                lines.append(f"  {label}: rho_Li = {rho_li * 100:.1f} cm ({rho_li / a:.2f} a), "
                             f"passing orbit dr = {dr * 100:.1f} cm ({dr / a:.2f} a), f_orbit = {f_orb}")
                wide = wide or rho_li / a > 0.3 or dr / a > 0.3
        if st_orbit:
            lines.append("  ST orbit models: widths from the poloidal gyroradius rho_theta (not q*rho_Li).")
            lines.append("  Drift shift is inward (co) / outward (counter) for both passing and trapped;")
            lines.append("  the gyro channel (born within 1 rho_Li of the LCFS) is direction-independent, so")
            lines.append("  co f_orbit is non-zero but < counter (split ~1.5x, not 0 vs 1).")
            lines.append("  Birth profile: same Beer-Lambert n_e*sigma*exp(-n_e*sigma*x) as the large-aspect")
            lines.append("  model and the Beam tab’s chord plot (stopping_cross_section_m2).")
            lines.append("  Refs: Akers NF (START NBI); Goldston-White-Boozer PRL 47 (1981); Goldston & Rutherford (1995).")
        elif wide:
            lines.append("  ! orbit width >~ 0.3 a: the large-aspect estimate is crude here -- try an ST orbit model.")
        cx_mode = getattr(plasma, "cx_model", "manual_fraction")
        if cx_mode == "manual_fraction":
            lines.append(f"CX loss: manual fraction = {plasma.cx_loss_fraction:.3g} (flat efficiency knob)")
        else:
            cx_label = "manual n0/ne" if cx_mode == "manual_n0" else "penetration (n0_LCFS/ne)"
            ratio = plasma.cx_n0_over_ne if cx_mode == "manual_n0" else plasma.cx_n0_lcfs_over_ne
            ratio_label = "n0/ne" if cx_mode == "manual_n0" else "n0_LCFS/ne"
            lines.append(f"CX loss: {cx_label}, {ratio_label}={ratio:.2g}  "
                         f"(docs/CX_model.tex Sec.2 survival integral; power-weighted CX losses on the Dashboard)")
            lines.append("  sigma_cx: Janev & Smith (1993) Sec.2.3.1 form, refit by Swaczyna, Bzowski & Kubiak")
            lines.append("  (arXiv:2411.13174, 2024, Eq. A1) -- 5% accuracy 1-100 keV/amu.")
            if cx_mode == "penetration":
                lines.append("  n0(rho) decay length: INTERIM approximate ionization/CX rate coefficients, not an")
                lines.append("  independently verified ADAS/Voronov fit -- order-of-magnitude only.")
            lines.append("  Escape probability (re-ionization before the wall) is shown but NOT applied: every")
            lines.append("  CX event is conservatively treated as a full loss, per the doc's default.")
        rot_mode = getattr(plasma, "rotation_model", "off")
        if result.parra_rotation and result.rotation_settings is not None:
            lines.append("Native 1D + Parra: fixed-background addition of a zero-edge intrinsic offset.")
        if result.parra_rotation and result.rotation_settings is None:
            lines.append("Toroidal rotation: Parra intrinsic, hollow branch, zero edge velocity.")
            lines.append("  The core scaling is applied locally to the solved ion temperature at zero NBI.")
            lines.append("  No pedestal correction is applied. The operating point uses stationary-target reactivity.")
            if result.rotation_error:
                lines.append(f"  Rotation unavailable: {result.rotation_error}")
        elif isinstance(result.rotation_settings, KineticRotationSettings):
            lines.append("Kinetic rotation · Sorokina & Ilgisonis (2012), linear narrow-orbit approximation.")
            field_kind = "tabulated" if result.rotation_settings.er_interior_V_m else "linear"
            lines.append(f"  Outward Eᵣ(a) = {result.rotation_settings.edge_er_V_m:+.5g} V/m, {field_kind} midplane field.")
            share = result.rotation_settings.peaked_fraction
            mode = result.rotation_settings.source_mode
            if mode == "analytic":
                lines.append(f"  Isothermal Maxwellian, n₀/nA = 1 − s + s(1 − ρ²)², s = {share:g}.")
            else:
                lines.append(f"  HI-FNS Maxwellian extension · {KINETIC_LABELS[mode]}. See Eᵣ and mapping for the source coordinate.")
                lines.append("  Fixed quantities use axis values. Pressure drive includes Ti dn/dρ² and n dTi/dρ².")
                lines.append("  Normalize by nA vT₀. Mach uses source Ti and local Te. Check each local drive ≪ 1.")
            if share or mode != "analytic":
                lines.append("  Velocities refer to positive ions. Paired fluxes use fictitious equal-mass ±e species.")
                lines.append("  The flux difference represents a normalized current. The half-sum isolates common flow.")
                lines.append("  Velocity gaps indicate zero n or Ti, or a local response parameter ≥ 1.")
            lines.append("  Midplane moments and flux-surface averages. No beam torque, collisions, wall or reactivity feedback.")
            if result.rotation_profile:
                k = result.rotation_profile
                lines.append(f"  {GEOMETRY_LABELS[k['geometry_mode']]} · κ = {k['elongation']:g}, δ = {k['triangularity']:g}, "
                             f"kinetic q₀ = {k['q_axis']:.5g}, kinetic |Ip| = {k['plasma_current_A']/1e6:.5g} MA.")
                lines.append("  Kinetic geometry is prescribed independently of thermal equilibrium.")
                lines.append(f"  Axis field response = {k['response_parameter']:.3g}, "
                             f"q₀ρL/(κa) = {k['orbit_parameter']:.3g}. Both should be small compared with one.")
            if result.rotation_error:
                lines.append(f"  Rotation unavailable: {result.rotation_error}")
        elif isinstance(result.rotation_settings, MomentumBalanceSettings):
            settings = result.rotation_settings
            ext = settings.extensions
            lines.append("1D Momentum balance with signed confined-birth NBI torque. Intrinsic torque is zero.")
            if ext.slip_length_m:
                lines.append(f"  Stationary exterior, slip length {ext.slip_length_m:g} m. Edge rotation is solved.")
            else:
                lines.append(f"  Prescribed edge Ωφ = {settings.edge_omega_rad_s:+.4g} rad/s.")
            lines.append(f"  Edge/core χφ = {ext.chi_edge_over_core:g}. Inward pinch λ = {ext.pinch_multiplier:g}.")
            if ext.pinch_multiplier:
                lines.append(f"  Pinch number peaks at ρ = {ext.pinch_peak_rho:g} and vanishes by ρ = 0.95.")
            if ext.active:
                lines.append("  Research assumptions. An effective χφ may already include pinch or other explicit losses.")
                if ext.particle_convection:
                    lines.append(f"  Net τp = {result.particle_settings.confinement_multiplier:g} × τE,e. "
                                 f"Recycling {ext.recycling:.1%}, pellet share {ext.pellet_fraction:.1%}, "
                                 f"layer exits {ext.layer_fraction:.1%}.")
                    lines.append(f"  Gas / return / exit depths [m] = {ext.gas_depth_m:g} / "
                                 f"{ext.return_depth_m:g} / {ext.layer_depth_m:g}. Cold returns carry zero momentum.")
                    lines.append("  The reduced JET reference underestimates TRANSP convection near ρ = 0.9. "
                                 "Fuel penetration and beam supply affect the radial current.")
                if ext.cx_braking_Nm:
                    lines.append(f"  Prescribed thermal CX braking {ext.cx_braking_Nm:+g} N·m. "
                                 "Check the sign for counter-rotation.")
                if ext.cx_edge_rate_s:
                    lines.append(f"  Thermal CX edge drag {ext.cx_edge_rate_s:g} /s.")
                if ext.cx_braking_Nm or ext.cx_edge_rate_s:
                    lines.append(f"  Thermal CX depth {ext.cx_depth_m:g} m. Keep fast-ion CX losses separate.")
            if settings.tau_phi_over_tauEi is not None:
                lines.append(f"  τφ = {settings.tau_phi_over_tauEi:.4g} × solved τE,i. "
                             "χφ sets the momentum above edge corotation to net torque × τφ.")
            if result.rotation_profile:
                lines.append("  " + self._balance_readout(result.rotation_profile))
            elif result.rotation_error:
                lines.append("  Rotation unavailable. " + result.rotation_error)
            if not hasattr(result.model, "equilibrium"):
                lines.append("  Reduced geometry uses similar ellipses, constant R0 and volume fraction ρ².")
            lines.append("  Rotation is evaluated after the stationary-target operating-point solve.")
        elif result.rotation_settings is not None:
            settings = result.rotation_settings
            lines.append("Toroidal rotation: Native 1D steady momentum balance")
            lines.append(f"  Momentum diffusivity = {settings.diffusivity_m2_s:.4g} m²/s, "
                         f"pinch = {settings.pinch_m_s:+.4g} m/s (negative inward).")
            if settings.edge_er_V_m is None:
                lines.append(f"  Prescribed edge angular velocity = {settings.edge_omega_rad_s:+.4g} rad/s.")
            elif result.rotation_profile is not None:
                edge = result.rotation_profile["samples"][0]["edge_omega_rad_s"]
                lines.append(f"  Edge rotation inferred from outward E_r = {settings.edge_er_V_m:+.4g} V/m "
                             f"gives {edge:+.4g} rad/s.")
            else:
                lines.append(f"  Prescribed outward edge E_r = {settings.edge_er_V_m:+.4g} V/m.")
            lines.append(f"  Main-ion force balance uses outboard poloidal velocity {settings.poloidal_velocity_m_s:+.4g} m/s.")
            lines.append("  The edge pressure term uses the last shell centre for the pressure slope divided by density.")
            if result.rotation_profile is not None:
                torque = result.rotation_profile["samples"][0]["total_thermal_torque_Nm"]
                lines.append(f"  Net beam torque = {torque:+.4g} N·m (positive co-current).")
            elif result.rotation_error:
                lines.append(f"  Rotation unavailable: {result.rotation_error}")
            lines.append("  Local confined-birth torque omits return-current torque, delayed losses and orbit redistribution.")
            lines.append("  Rotation is evaluated after the stationary-target operating-point solve.")
        elif rot_mode == "off":
            lines.append("Bulk toroidal rotation: off (v_phi=0, beam-target reactivity uses a stationary target)")
        elif rot_mode == "manual":
            lines.append(f"Manual thermal fuel mass mean ⟨vφ⟩ = {plasma.manual_v_phi_m_s:+.4g} m/s (positive co-current).")
            lines.append("  vφ(ρ) = ⟨vφ⟩ Ti(ρ) / ⟨Ti⟩, with n_fuel m_ion dV weights excluding fast ions.")
            lines.append("  Beam-target reactivity uses the prescribed mean. The radial profile is diagnostic.")
        else:
            lines.append(f"Bulk toroidal rotation: momentum balance, tau_phi={plasma.tau_phi_over_tauEi:.2g}*tau_E,i "
                         "(Dashboard v_phi and NBI torque are positive along Ip)")
            if op.feasible and self._available(op.v_phi_m_s):
                lines.append(f"  Bulk toroidal velocity = {op.v_phi_m_s:+.4g} m/s (positive co-current).")
                if self._available(op.torque_total_Nm):
                    lines.append(f"  Net beam torque = {op.torque_total_Nm:+.4g} N·m.")
            lines.append("  Beam-target reactivity uses the rotation-adjusted relative velocity.")
            lines.append("  The momentum confinement time uses a prescribed multiple of ion energy")
            lines.append("  confinement time. Treat the resulting velocity as an order-of-magnitude estimate.")
        if getattr(plasma, "enable_beam_beam", False):
            lines.append("Beam-beam fusion: ON -- pairs components across NBI-1 and NBI-2")
            lines.append("  using each component's population and mean fast-ion energy.")
            lines.append("  Folded into the D-T/D-D fusion power and neutron-rate totals above and into the")
            lines.append("  Scan tab's Neutrons group; H-containing and T-T pairs contribute no modeled fusion.")
        else:
            lines.append("Beam-beam fusion: off")
        lines.append(f"e-i equipartition: {'ON (coupled Te/Ti solve)' if plasma.enable_equipartition else 'off (decoupled Te, Ti)'}")
        if getattr(plasma, "profile_averaging", False):
            p_ti = plasma.temp_peaking if plasma.temp_peaking_i < 0 else plasma.temp_peaking_i
            pkn = 1.0 + 2.0 * max(plasma.density_peaking, 0.0)
            pkte = 1.0 + 2.0 * max(plasma.temp_peaking, 0.0)
            pkti = 1.0 + 2.0 * max(p_ti, 0.0)
            lines.append(f"Profile-corrected 0-D: ON  -- balance runs on <n_e> = n_e0 / {pkn:.2f} "
                         f"(density peaking {plasma.density_peaking:.2g}).")
            lines.append(f"  Te0 = <Te> x {pkte:.2f} (p_Te={plasma.temp_peaking:.2g}),  "
                         f"Ti0 = <Ti> x {pkti:.2f} (p_Ti={p_ti:.2g}).")
            te0, ti0, neutrons = (op.Te0_keV, op.Ti0_keV, op.neutron_rate_s) if op.feasible else (None, None, None)
            lines.append(f"  Te0 = {self._fmt(te0, '{:.2f}')} keV, Ti0 = {self._fmt(ti0, '{:.2f}')} keV, "
                         f"neutrons = {self._fmt(neutrons, '{:.2e}')} n/s.")
            lines.append("  A negative ion temperature exponent uses the electron exponent.")
            lines.append("  Fusion / pressure use the on-axis values and separate Te and Ti profile shapes.")
        else:
            lines.append("Profile-corrected 0-D: off  -- n_e0 and T treated as uniform "
                         "(reported T is a flat-plasma effective value).")
        if op.feasible and self._available(op.pf_dd_w) and op.pf_dd_w > 0.0:
            lines.append(f"D-D fusion: {self._fmt(op.pf_dd_w, scale=1e-6)} MW  "
                         f"(thermal {self._fmt(op.pf_dd_thermal_w, scale=1e-6)} + "
                         f"beam-target {self._fmt(op.pf_dd_beam_w, scale=1e-6)}); "
                         f"D-T {self._fmt(op.pf_dt_w, scale=1e-6)} MW.")
        if plasma.alpha_heating:
            lines.append(f"Alpha self-heating: ON  (f_alpha={plasma.f_alpha:.3g}; "
                         f"P_a = f_alpha*(3.5/17.6)*P_fus, fixed-point, e/i split by slowing-down)")
        else:
            lines.append("Alpha self-heating: off")
        aux_e = plasma.p_ecrh_MW * plasma.ecrh_f_e + plasma.p_icrh_MW * plasma.icrh_f_e
        aux_i = plasma.p_ecrh_MW * (1.0 - plasma.ecrh_f_e) + plasma.p_icrh_MW * plasma.icrh_f_i
        if plasma.p_ecrh_MW > 0 or plasma.p_icrh_MW > 0:
            lines.append(f"Aux heating (prescribed source added to the Te/Ti balance):")
            lines.append(f"  ECRH {plasma.p_ecrh_MW:.3g} MW  (f_e={plasma.ecrh_f_e:.3g}),  "
                         f"ICRH {plasma.p_icrh_MW:.3g} MW  (f_e={plasma.icrh_f_e:.3g}, f_i={plasma.icrh_f_i:.3g})")
            lines.append(f"  -> electrons {aux_e:.3g} MW,  ions {aux_i:.3g} MW")
            if plasma.p_icrh_MW > 0 and abs(plasma.icrh_f_e + plasma.icrh_f_i - 1.0) > 1e-6:
                nt = plasma.p_icrh_MW * (1.0 - plasma.icrh_f_e - plasma.icrh_f_i)
                lines.append(f"  ICRH f_e+f_i = {plasma.icrh_f_e + plasma.icrh_f_i:.8g}. "
                             f"Injected minus assigned ICRH power: {nt:+.3g} MW.")
        else:
            lines.append("Aux heating (ECRH/ICRH): off")
        lines.append("")
        state = self._delayed_loss_label(plasma)
        delay_power = self._fmt(op.P_delayed_loss_w if op.feasible else None, scale=1e-6)
        lines.append(f"Delayed orbit loss: {state}, P_delayed={delay_power} MW.")
        lines.append("P_useful is confined birth power after shine-through, prompt orbit loss and CX.")
        lines.append("P_useful = P_e + P_i + P_delayed. The birth profile integrates to P_useful.")
        for i, row in enumerate(line_stages, 1):
            if row is None:
                lines.append(f"  NBI-{i} power balance: N/A")
                continue
            injected, captured, post_prompt, birth, late = row
            net = birth - late if late is not None else None
            lines.append(f"  NBI-{i} [MW]: injected {injected:.3g}, shine {injected - captured:.3g}, "
                         f"prompt {captured - post_prompt:.3g}, CX {post_prompt - birth:.3g}, "
                         f"birth {birth:.3g}, delayed {self._fmt(late)}, net e+i {self._fmt(net)}")
        lines.append(f"Centre-of-mass beam cross-sections: {'ON' if plasma.cm_energy_correction else 'off'} "
                     "(D–T / D–D beam-target and enabled beam–beam). Thermal cross-sections are unchanged.")
        lines.append("")
        lines.append("Per-component stopping and heating:")
        for index, (i, beam) in enumerate(components):
            if beam.power_MW <= 0.0:
                continue
            e_per_amu = beam.beam_energy_keV / physics.beam_mass_number(beam.species.upper())
            lines.append(f"  NBI-{i + 1}: {beam.power_MW:g} MW at {beam.beam_energy_keV:g} keV, "
                         f"{beam.shine_through_model}, E/A = {e_per_amu:.0f} keV/amu")
            stages = self._component_power_stages(op, beam, index)
            if stages is not None and index < min(len(op.Le), len(op.Li)):
                useful = stages[-1]
                late = self._component_delayed_mw(result, index, useful)
                lines.append(f"    Electron / ion heating before delayed loss: "
                             f"{useful * op.Le[index]:.3g} / {useful * op.Li[index]:.3g} MW"
                             f" | delayed loss: {self._fmt(late)} MW")
            if beam.shine_through_model == "janev_suzuki" and not (100.0 <= e_per_amu <= 1.0e4):
                lines.append("    ! Janev-Suzuki fit valid 100-1e4 keV/amu; input clipped.")
        lines.append("")
        lines.append("Fit ranges / notes:")
        lines.append("  Bosch–Hale D–T and D–D thermal reactivity fits cover local Ti = 0.2–100 keV.")
        lines.append("  Riviere / Janev-Suzuki stopping: order-of-magnitude fits (see physics.py).")
        if "kaye_nstx_lmode" in (plasma.tau_Ee_mode, plasma.tau_Ei_mode):
            lines.append("  Kaye NSTX L-mode: an ST-appropriate fit (A ~ 1.3-1.5 dataset).")
        if "kaye_nstx_hmode" in (plasma.tau_Ee_mode, plasma.tau_Ei_mode):
            lines.append("  Kaye NSTX H-mode (Kaye 2006, NF 46 848, 'Case 1'): ST fit,")
            lines.append("  tauE ~ Ip^0.57 Bt^1.08 ne^0.44 P^-0.73 (A ~ 1.3-1.5 dataset).")
            lines.append("  P_loss for the scaling = useful beam power + ECRH + ICRH (no alpha).")
        if "iter98y2" in (plasma.tau_Ee_mode, plasma.tau_Ei_mode):
            lines.append("  IPB98(y,2): ELMy H-mode fit to conventional-A devices (A ~ 2.5-4);")
            if aspect < 2.0:
                lines.append(f"  ! A = {aspect:.2f} < 2 -- IPB98(y,2) is being extrapolated well")
                lines.append("    outside its dataset here; a fixed tauE or an ST fit is safer.")
            lines.append("  P_loss for the scaling = useful beam power + ECRH + ICRH (no alpha).")
        if plasma.tau_Ei_mode in ("neoclassical", "neoclassical_arbA"):
            lines.append("  Neoclassical ion transport has no anomalous channel -> Ti can be")
            lines.append("  large / implausible; treat as a lower bound on ion transport.")
        if plasma.tau_Ei_mode == "neoclassical_arbA":
            lines.append("  Arbitrary-A ion channel: chi_i ~ q_a^2 rho_i^2 nu_ii (f_t/f_c) with")
            lines.append("  f_t = Lin-Liu & Miller, q_a = Uckan (Helander PoP 7 (2000); Hinton-Wiley")
            lines.append("  PRL 29 (1972); Satake PoP 9 (2002)). NOT a smooth reduction of the")
            lines.append("  eps^-1.5 form -- can differ by ~1 order of magnitude either way; run both.")
        if aspect < 2.0 and plasma.tau_Ee_mode == "fixed":
            lines.append("  A < 2: conventional-aspect confinement scalings (IPB98) would be")
            lines.append("  extrapolating here; a fixed tauE input sidesteps that.")
        lines.append("")
        lines.append("OPERATING POINT")
        lines.append("-" * 40)
        lines.append(f"feasible: {op.feasible}")
        if not op.feasible:
            lines.append(f"reason: {op.infeasible_reason or 'N/A'}")
        else:
            lines.append(f"n_thermal / n_sum = {self._fmt(op.n_thermal_fraction, '{:.3f}')}")
            if self._available(op.n_thermal_fraction) and op.n_thermal_fraction < 0.15:
                lines.append("  ! near the feasibility edge: Ti is very sensitive here.")
            if self._available(op.Ti0_keV) and op.Ti0_keV > 100.0:
                lines.append(f"  ! On-axis Ti = {op.Ti0_keV:.3g} keV exceeds the thermal reactivity fit range.")
            if not self._available(op.pf_total_w, op.neutron_rate_s):
                lines.append("  ! The solver returned unavailable fusion power or neutron rate.")
        return "\n".join(lines)

    @staticmethod
    def _tau_used_str(scan, scan_key: str, mode: str, manual_val: float) -> str:
        """String for an actually-used confinement time: the fixed input value,
        or the min..max range over the current scan for a physics-based mode.
        """
        if mode == "fixed":
            return f"{manual_val:.3g} s (fixed input)"
        if scan_key in scan:
            v = scan[scan_key][np.isfinite(scan[scan_key])]
            if v.size:
                return f"[{v.min():.3g} .. {v.max():.3g}] s ({mode})"
        return f"N/A ({mode})"

    def _summary_parameters(self, result: Result) -> str:
        p = result.model.plasma
        op = result.op
        equip_state = "ON" if p.enable_equipartition else "off"
        alpha_state = f"ON (f_alpha={p.f_alpha:.3g})" if p.alpha_heating else "off"
        orbit_model_short = {"large_aspect": "large-A", "st_meanshift": "ST mean-shift",
                             "st_pitch": "ST pitch-resolved", "st_pphi": "P_phi orbit boundary"}.get(
            getattr(p, "orbit_model", "large_aspect"), getattr(p, "orbit_model", ""))
        orbit_state = f"ON [{orbit_model_short}]" if p.enable_orbit_loss else "off"
        prof_state = ("ON (n_e0 -> <n_e>; <T> + T0 reported)"
                      if getattr(p, "profile_averaging", False) else "off (uniform n_e, T)")
        _, n_gw, f_gw_c = self._greenwald(p)
        f_gw_lo = self._greenwald(p, p.n_e_min)[2]
        f_gw_hi = self._greenwald(p, p.n_e_max)[2]
        tau_e_str = self._tau_used_str(result.scan, "tauE_e", p.tau_Ee_mode, p.tauE_e)
        tau_i_str = self._tau_used_str(result.scan, "tauE_i", p.tau_Ei_mode, p.tauE_i)
        lines = [
            f"Device: {result.device}    R0={p.major_radius:.3g} m    a={p.minor_radius:.3g} m    "
            f"k={p.elongation:.3g}    delta={p.triangularity:.3g}\n"
            f"B0={p.bt_sign * p.toroidal_field:+.3g} T    "
            f"Ip={p.ip_sign * p.plasma_current / 1e6:+.3g} MA (+CCW)    "
            f"Zeff={p.effective_charge:.3g}    ne_c(on-axis)={p.central_density:.3g}    "
            f"ne_scan=[{p.n_e_min:.3g}, {p.n_e_max:.3g}] m^-3\n"
            f"n_GW={n_gw:.3g} m^-3    <n_e>/n_GW: {f_gw_c:.2f} at ne_c, "
            f"[{f_gw_lo:.2f} .. {f_gw_hi:.2f}] across the scan\n"
            f"Effective H/D/T={p.hydrogen_fraction:.6g}/{p.deuterium_fraction:.6g}/{p.tritium_fraction:.6g}    "
            f"conf={self._confinement_label(p)}\n"
            f"{self._confinement_enhancement_label(p)}    assumed q0={p.q0:.4g}\n"
            f"tauE,e used = {tau_e_str}    tauE,i used = {tau_i_str}\n"
            f"e-i equipartition={equip_state}    alpha self-heating={alpha_state}    "
            f"first-orbit loss={orbit_state}    CX model={CX_MODELS_INV.get(p.cx_model, p.cx_model)}"
            f"{f' ({p.cx_loss_fraction:.3g})' if p.cx_model == 'manual_fraction' else ''}\n"
            f"Delayed orbit {self._delayed_loss_label(p)}    "
            f"P_delayed={self._fmt(op.P_delayed_loss_w if op.feasible else None, scale=1e-6)} MW    "
            f"COM beam cross-sections={'ON' if p.cm_energy_correction else 'off'}\n"
            f"Central point ({result.equilibrium_name})    NBI birth={self._fmt(op.P_useful_w, scale=1e-6)} MW    "
            f"net e+i={self._fmt(op.P_e_w + op.P_i_w if op.feasible else None, scale=1e-6)} MW\n"
            f"profile-corrected 0-D={prof_state}\n"
            f"ECRH={p.p_ecrh_MW:.3g} MW (f_e={p.ecrh_f_e:.3g})    "
            f"ICRH={p.p_icrh_MW:.3g} MW (f_e={p.icrh_f_e:.3g}, f_i={p.icrh_f_i:.3g})",
        ]
        components = result.model.beam_components()
        for index, beam in enumerate(result.model.beams, start=1):
            if beam.power_MW <= 0.0:
                lines.append(f"NBI-{index}: off")
                continue
            shares = self._effective_beam_shares(beam, index - 1, components)
            lines.append(f"NBI-{index}: {beam.species.upper()}    P={beam.power_MW:.3g} MW    "
                         f"E={beam.beam_energy_keV:.3g} keV    model={beam.shine_through_model}    "
                         f"{'co' if beam.co_current else 'counter'}-current   "
                         f"W/H={beam.beam_width_m:g}/{beam.beam_height_m:g} m, tilt={beam.vertical_angle_deg:+g} deg\n"
                         f"  Effective shares: {shares}")
        return "\n".join(lines)

    # ---------------------------------------------------------------- presets
    def _set_entry(self, key: str, value):
        if key in self.entries:
            self.entries[key].delete(0, "end")
            self.entries[key].insert(0, str(value))

    def _restore_machine_identity(self, name, preset):
        # Explicit custom names are independent of preset provenance.
        resolved = self.PRESET_ALIASES.get(preset, preset) if isinstance(preset, str) else None
        if resolved not in self.PLASMA_PRESETS:
            return name, None
        return (resolved if name == preset else name), resolved

    def _apply_preset(self, name: str):
        name = self.PRESET_ALIASES.get(name, name)
        preset = self.PLASMA_PRESETS[name]
        self.equilibrium_var.set(DEFAULT_EQUILIBRIUM)
        non_entry_keys = ("profile_averaging", "confinement_mode")
        for field, value in preset.items():
            if field in non_entry_keys:
                continue  # not Plasma text entries -- handled below
            self._set_entry(f"plasma.{field}", value)
        self._set_entry("plasma.centrepost_radius", -1)
        # Full preset overwrite, same as every other field here: devices
        # without their own "profile_averaging" key turn the checkbox off.
        self.profile_var.set(bool(preset.get("profile_averaging", False)))
        # Confinement scaling appropriate to this device's aspect ratio, so
        # e.g. switching PONTE -> ITER doesn't leave an ST-fit Kaye scaling
        # active on a conventional-aspect machine.
        confinement_mode = preset.get("confinement_mode", "Fixed tauE (input)")
        if confinement_mode not in CONFINEMENT_MODES:
            confinement_mode = "Fixed tauE (input)"
        self.confinement_var.set(confinement_mode)
        models = self.MODEL_PRESETS[name]
        defaults = self.MODEL_PRESETS["defaults"]["plasma"]
        for field in ("tauE_enhancement", "q0", "delayed_loss_factor"):
            self._set_entry(f"plasma.{field}", defaults[field])
        self.cm_energy_var.set(defaults["cm_energy_correction"])
        self.orbit_model_var.set(models["orbit_model"])
        self.orbit_var.set(True)
        self.cx_model_var.set("Manual fraction")
        self._set_entry("models.cx_loss_fraction", models.get("cx_loss_fraction", 0.1))
        self._set_entry("models.cx_n0_over_ne", 1.0e-5)
        self._set_entry("models.cx_n0_lcfs_over_ne", 0.02)
        self.rotation_model_var.set("Off")
        self._set_entry("rotation.peaked_fraction", 0.)
        if "momentum.slip_length_m" in self.entries:
            self.kinetic_er_var.set("")
            self.kinetic_geometry_var.set(GEOMETRY_LABELS["circular"])
            self.kinetic_source_var.set(KINETIC_LABELS["analytic"])
            self.particle_convection_var.set(False)
            for key, value in MOMENTUM_DEFAULTS.items():
                self._set_entry("momentum." + key, value)
        self._set_entry("models.manual_v_phi_m_s", 0.0)
        self._set_entry("models.tau_phi_over_tauEi", 1.0)
        for _, field, default in ROTATION_FIELDS:
            self._set_entry(f"rotation.{field}", default)
        self.equip_var.set(True)
        self.alpha_var.set(True)
        self._set_entry("models.f_alpha", models.get("f_alpha", 0.0))
        self.beam_beam_var.set(False)
        major_radius = preset["major_radius"]

        heating = self.MACHINE_HEATING_PRESETS.get(name, {})
        tangency_m = heating.get("tangency_m", {})
        energy_fractions = heating.get("energy_fractions", {})
        shine_model = models["shine_through_model"]
        default_beams = [("D", 0.0, 100.0, True), ("D", 0.0, 100.0, True)]
        for beam_index, (species, power, energy_keV, co_current) in enumerate(
                heating.get("beams", default_beams)):
            self._set_entry(f"beam{beam_index}.species", species)
            self._set_entry(f"beam{beam_index}.power_MW", power)
            self._set_entry(f"beam{beam_index}.beam_energy_keV", energy_keV)
            shares = energy_fractions.get(beam_index, DEFAULT_BEAM_ENERGY_FRACTIONS)
            for (_, field), share in zip(BEAM_SHARE_FIELDS, shares):
                self._set_entry(f"beam{beam_index}.{field}", 100.0 * share)
            getattr(self, f"beam_dir_var_{beam_index}").set("co" if co_current else "counter")
            getattr(self, f"shine_var_{beam_index}").set(shine_model)
            self._set_entry(f"beam{beam_index}.manual_shine_through_fraction", 0.01)
            # Reset tangent geometry too, so it doesn't carry over a
            # previously-selected, differently-scaled device's beam aiming.
            tangent_R_m, tangent_Z_m = tangency_m.get(beam_index, (major_radius, 0.0))
            self._set_entry(f"beam{beam_index}.tangent_R_m", tangent_R_m)
            self._set_entry(f"beam{beam_index}.tangent_Z_m", tangent_Z_m)
            for field, value in self.MODEL_PRESETS["defaults"]["beam"].items():
                self._set_entry(f"beam{beam_index}.{field}", value)
        self._set_entry("aux.p_ecrh_MW", heating.get("ecrh_MW", 0.0))
        self._set_entry("aux.p_icrh_MW", heating.get("icrh_MW", 0.0))
        # All corresponding HOT-JASS presets use these heating fractions.
        self._set_entry("aux.ecrh_f_e", 1.0)
        self._set_entry("aux.icrh_f_e", 0.5)
        self._set_entry("aux.icrh_f_i", 0.5)

        if "diagnostics.confinement_multiplier" in self.entries:
            for _, field, default in PARTICLE_FIELDS:
                self._set_entry(f"diagnostics.{field}", default)
            self.fast_ion_angle.set(self._fast_ion_label(FAST_ION_DEFAULTS.angular_model))
        self.active_device = name
        self._original_preset = name
        self._highlight_active_preset()
        self._run()

    # ------------------------------------------------ machine configuration
    CONFIG_TYPE = "HI-FNS machine configuration"
    CONFIG_VERSION = 1
    CONFIG_UNITS = {
        "length": "m", "density": "m^-3", "field": "T", "plasma_current": "MA",
        "power": "MW", "beam_energy": "keV", "beam_energy_shares": "percent",
        "angle": "deg", "time": "s", "rotation_velocity": "m/s",
        "other_numeric_inputs": "dimensionless",
    }

    def _config_controls(self):
        """Map each persistent selector to its rail variable and stable codes."""
        controls = {
            "equilibrium": ("equilibrium_var", EQUILIBRIUM_MODELS),
            "confinement": ("confinement_var", CONFINEMENT_MODES),
            "orbit_model": ("orbit_model_var", ORBIT_MODELS),
            "cx_model": ("cx_model_var", CX_MODELS),
            "rotation_model": ("rotation_model_var", ROTATION_MODELS),
            "kinetic_er_interior_V_m": ("kinetic_er_var", None),
            "kinetic_geometry": ("kinetic_geometry_var", KINETIC_GEOMETRIES),
            "kinetic_source": ("kinetic_source_var", KINETIC_SOURCES),
            "particle_convection": ("particle_convection_var", None),
            "profile_averaging": ("profile_var", None),
            "enable_equipartition": ("equip_var", None),
            "alpha_heating": ("alpha_var", None),
            "enable_orbit_loss": ("orbit_var", None),
            "enable_beam_beam": ("beam_beam_var", None),
            "cm_energy_correction": ("cm_energy_var", None),
        }
        for i in (0, 1):
            controls[f"beam{i}_shine_through"] = (f"shine_var_{i}", SHINE_LABEL_TO_MODEL)
            controls[f"beam{i}_co_current"] = (f"beam_dir_var_{i}", {"co": True, "counter": False})
        return controls

    def _rail_values(self):
        return {key: entry.get() for key, entry in self.entries.items()}

    def _input_state(self):
        return (self._config_revision, self.active_device, self._rail_values(),
                {key: getattr(self, attr).get() for key, (attr, _) in self._config_controls().items()},
                self.fast_ion_angle.get())

    def _on_machine_name(self, *_):
        self.active_device = self.machine_name_var.get().strip() or "NEW MACHINE"
        self._update_dirty_hint()

    def _refresh_result_input_notice(self):
        baseline = self._running_input_state or self._solved_input_state or self._initial_input_state
        edited = baseline is not None and baseline != self._input_state()
        if edited and not self.result_input_notice.winfo_manager():
            self.result_input_notice.grid(row=0, column=0, sticky="ew", padx=4, pady=(0, 6))
        elif not edited and self.result_input_notice.winfo_manager():
            self.result_input_notice.grid_forget()
        return edited

    def _apply_config_inputs(self, entries, controls, name, preset, fast_ion_settings=FAST_ION_DEFAULTS):
        self._config_revision += 1
        controls = {"equilibrium": DEFAULT_EQUILIBRIUM, "particle_convection": False,
                    "kinetic_er_interior_V_m": "", "kinetic_geometry": GEOMETRY_LABELS["circular"], "kinetic_source": KINETIC_LABELS["analytic"], **controls}
        for key, value in entries.items():
            self._set_entry(key, value)
        for key, (attr, _) in self._config_controls().items():
            getattr(self, attr).set(controls[key])
        self.fast_ion_angle.set(self._fast_ion_label(fast_ion_settings.angular_model))
        self.active_device = name
        self._original_preset = preset
        self._highlight_active_preset()
        self._snapshot_inputs()
        self.status.configure(text="Configuration awaiting Run", text_color="#d98b00")

    def _new_machine(self):
        # Required HOT-JASS cells stay unset. The web app has no scan bounds,
        # so retain the desktop's generic scan interval in this draft.
        entries = dict.fromkeys(self.entries, "")
        entries.update({
            "plasma.elongation": 1.0, "plasma.triangularity": 0.0,
            "plasma.effective_charge": 1.0, "plasma.centrepost_radius": -1.0,
            "plasma.density_peaking": 1.0, "plasma.temp_peaking": 1.0,
            "plasma.temp_peaking_i": -1.0, "plasma.hydrogen_fraction": 0.0,
            "plasma.deuterium_fraction": 1.0, "plasma.tritium_fraction": 0.0,
            "plasma.n_e_min": SCAN_BOUNDS[0], "plasma.n_e_max": SCAN_BOUNDS[1],
            "plasma.q0": 1.0, "plasma.tauE_enhancement": 0.0, "plasma.delayed_loss_factor": 0.0,
            "models.cx_loss_fraction": 0.0, "models.cx_n0_over_ne": 0.0, "models.cx_n0_lcfs_over_ne": 0.0,
            "models.manual_v_phi_m_s": 0.0, "models.tau_phi_over_tauEi": 1.0, "models.f_alpha": 0.0,
            "aux.p_ecrh_MW": 0.0, "aux.ecrh_f_e": 1.0, "aux.p_icrh_MW": 0.0,
            "aux.icrh_f_e": 0.5, "aux.icrh_f_i": 0.5,
        })
        controls = {
            "confinement": "Fixed tauE (input)", "orbit_model": "Large-aspect (q* rho_Li)",
            "cx_model": "Manual fraction", "rotation_model": "Off", "profile_averaging": True,
            "enable_equipartition": False, "alpha_heating": True, "enable_orbit_loss": True,
            "enable_beam_beam": False, "cm_energy_correction": False,
        }
        for i in (0, 1):
            # The reference builder falls back to 80 keV for an inactive beam.
            # Tangent R remains an explicit draft field in the desktop rail.
            defaults = {"species": "D", "power_MW": 0.0, "beam_energy_keV": 80.0, "tangent_Z_m": 0.0,
                        "manual_shine_through_fraction": 0.0, **self.MODEL_PRESETS["defaults"]["beam"]}
            defaults.update({key: share * 100 for (_, key), share in
                             zip(BEAM_SHARE_FIELDS, DEFAULT_BEAM_ENERGY_FRACTIONS)})
            entries.update({f"beam{i}.{key}": value for key, value in defaults.items()})
            controls[f"beam{i}_shine_through"] = "Manual"
            controls[f"beam{i}_co_current"] = "co"
        entries.update({f"diagnostics.{field}": default for _, field, default in PARTICLE_FIELDS})
        entries.update({f"rotation.{field}": default for _, field, default in ROTATION_FIELDS})
        entries["rotation.peaked_fraction"] = 0.
        entries.update({"momentum." + key: value for key, value in MOMENTUM_DEFAULTS.items()})
        self._apply_config_inputs(entries, controls, "NEW MACHINE", None)

    def _particle_settings(self):
        try:
            values = {field: float(self.entries[f"diagnostics.{field}"].get())
                      for _, field, _ in PARTICLE_FIELDS}
        except ValueError as exc:
            raise ValueError("Particle balance diagnostic inputs must be numbers.") from exc
        return ParticleBalanceSettings(**values)

    @classmethod
    def _decode_particle_settings(cls, document):
        block = document.get("diagnostics", {})
        cls._require_config_keys(block, (), "diagnostics", optional=("particle_balance", "fast_ion_moments"))
        if "particle_balance" not in block:
            return PARTICLE_DEFAULTS
        values = block["particle_balance"]
        cls._require_config_keys(values, tuple(field for _, field, _ in PARTICLE_FIELDS),
                                 "diagnostics.particle_balance")
        if any(type(value) not in (int, float) for value in values.values()):
            raise ValueError("Particle balance diagnostic inputs must be numbers.")
        return ParticleBalanceSettings(**values)

    @staticmethod
    def _fast_ion_label(code):
        return next((label for label, key in FAST_ION_ANGLES.items() if key == code), next(iter(FAST_ION_ANGLES)))

    def _fast_ion_settings(self):
        return FastIonMomentSettings(FAST_ION_ANGLES[self.fast_ion_angle.get()])

    @classmethod
    def _decode_fast_ion_settings(cls, document):
        settings = document.get("diagnostics", {}).get("fast_ion_moments", {})
        cls._require_config_keys(settings, (), "diagnostics.fast_ion_moments", optional=("angular_model",))
        code = settings.get("angular_model", FAST_ION_DEFAULTS.angular_model)
        if not isinstance(code, str) or code not in FAST_ION_ANGLES.values():
            raise ValueError(f"Unknown fast-ion angular model: {code!r}")
        return FastIonMomentSettings(code)

    @staticmethod
    def _diagnostic_config(particle, fast_ions):
        extensions = {}
        if particle != PARTICLE_DEFAULTS:
            extensions["particle_balance"] = dataclasses.asdict(particle)
        if fast_ions != FAST_ION_DEFAULTS:
            extensions["fast_ion_moments"] = {"angular_model": fast_ions.angular_model}
        return {"diagnostics": extensions} if extensions else {}

    def _config_document(self):
        inputs = {}
        for key, raw in self._rail_values().items():
            section, field = key.split(".", 1)
            if section == "diagnostics":
                continue
            value = raw.strip()
            if not value:
                parsed = None
            elif field == "species":
                parsed = value.upper()
            else:
                try:
                    parsed = float(value)
                except ValueError as exc:
                    raise ValueError(f"{key} must be numeric or blank") from exc
            inputs.setdefault(section, {})[field] = parsed
        controls = {}
        for key, (attr, codes) in self._config_controls().items():
            selected = getattr(self, attr).get()
            if key == "kinetic_er_interior_V_m":
                if selected.strip():
                    controls[key] = list(_interior_field(selected))
                continue
            value = codes[selected] if codes is not None else selected
            if key != "equilibrium" or selected != DEFAULT_EQUILIBRIUM:
                controls[key] = list(value) if isinstance(value, tuple) else value
        document = {
            "type": self.CONFIG_TYPE, "schema_version": self.CONFIG_VERSION,
            "machine_name": self.active_device, "units": self.CONFIG_UNITS,
            "inputs": inputs, "controls": controls, **self._diagnostic_config(self._particle_settings(), self._fast_ion_settings()),
        }
        if controls["kinetic_geometry"] == "circular":
            del controls["kinetic_geometry"]
        if controls["kinetic_source"] == "analytic":
            del controls["kinetic_source"]
        if not controls["particle_convection"]:
            del controls["particle_convection"]
        if inputs["momentum"] == MOMENTUM_DEFAULTS:
            del inputs["momentum"]
        if inputs["rotation"]["peaked_fraction"] == 0.:
            del inputs["rotation"]["peaked_fraction"]
        if controls["rotation_model"] != "native_1d" and inputs["rotation"] == dataclasses.asdict(ROTATION_DEFAULTS):
            del inputs["rotation"]
        if self._original_preset is not None:
            document["original_preset"] = self._original_preset
        return document

    @staticmethod
    def _require_config_keys(data, keys, context, optional=()):
        if not isinstance(data, dict):
            raise ValueError(f"{context} must be an object")
        missing = set(keys) - data.keys()
        unknown = data.keys() - set(keys) - set(optional)
        if missing:
            raise ValueError(f"{context} missing {', '.join(sorted(missing))}")
        if unknown:
            raise ValueError(f"{context} has unknown keys {', '.join(sorted(unknown))}")

    def _decode_config(self, document, *, inactive_fallbacks=None, model=None):
        """Validate the complete document and stage rail values before applying it."""
        if not isinstance(document, dict) or document.get("type") != self.CONFIG_TYPE:
            raise ValueError("Expected a versioned HI-FNS machine configuration")
        version = document.get("schema_version")
        if type(version) is not int or version != self.CONFIG_VERSION:
            raise ValueError(f"Unsupported configuration schema version {version!r}")
        self._require_config_keys(document, ("type", "schema_version", "machine_name", "units", "inputs", "controls"),
                                  "Configuration", optional=("original_preset", "diagnostics"))
        name = document["machine_name"]
        if not isinstance(name, str) or not name.strip() or any(c in name for c in "\r\n"):
            raise ValueError("machine_name must be a non-empty single line")
        original_preset = document.get("original_preset")
        name, preset = self._restore_machine_identity(name.strip(), original_preset)
        if original_preset is not None and preset is None:
            raise ValueError("original_preset must name an existing HI-FNS preset")
        if document["units"] != self.CONFIG_UNITS:
            raise ValueError("Unsupported configuration units")

        groups = {}
        for key in self.entries:
            section, field = key.split(".", 1)
            if section != "diagnostics":
                groups.setdefault(section, set()).add(field)
        inputs = document["inputs"]
        self._require_config_keys(inputs, groups.keys() - {"rotation", "momentum"}, "inputs", optional=("rotation", "momentum"))
        entries = {}
        for section, fields in groups.items():
            block = inputs.get(section, dataclasses.asdict(ROTATION_DEFAULTS) if section == "rotation" else None)
            optional = {"edge_er_V_m", "poloidal_velocity_m_s", "peaked_fraction"} if section == "rotation" else set()
            if section == "momentum":
                block = inputs.get(section, {})
                self._require_config_keys(block, (), "inputs.momentum", optional=fields)
                block = MOMENTUM_DEFAULTS | block
            else:
                self._require_config_keys(block, fields - optional, f"inputs.{section}", optional=optional)
            if section == "rotation":
                block = dataclasses.asdict(ROTATION_DEFAULTS) | {"peaked_fraction": 0.} | block
            for field, value in block.items():
                key = f"{section}.{field}"
                if value is None:
                    entries[key] = ""
                elif field == "species":
                    if value not in ("H", "D", "T"):
                        raise ValueError(f"{key} must be H, D, T or null")
                    entries[key] = value
                else:
                    if type(value) not in (int, float) or not math.isfinite(value):
                        raise ValueError(f"{key} must be a finite number or null")
                    entries[key] = str(value)

        controls = {}
        bindings = self._config_controls()
        defaults = {"equilibrium": "reduced_0.5D", "particle_convection": False, "kinetic_source": "analytic",
                    "kinetic_geometry": "circular", "kinetic_er_interior_V_m": []}
        self._require_config_keys(document["controls"], bindings.keys() - defaults.keys(), "controls", optional=defaults)
        for key, (_, codes) in bindings.items():
            value = document["controls"].get(key, defaults.get(key))
            if key == "kinetic_er_interior_V_m":
                if not isinstance(value, list):
                    raise ValueError("Expected an array of interior radial fields.")
                KineticRotationSettings(0., er_interior_V_m=value)
                controls[key] = ", ".join(map(str, value))
                continue
            if codes is None:
                if type(value) is not bool:
                    raise ValueError(f"controls.{key} must be true or false")
                controls[key] = value
                continue
            label = next((text for text, code in codes.items()
                          if value == (list(code) if isinstance(code, tuple) else code)
                          and (type(code) is not bool or type(value) is bool)), None)
            if label is None:
                raise ValueError(f"Unsupported controls.{key}: {value!r}")
            controls[key] = label

        # Stage a fresh model so a failed load cannot touch the rail or results.
        # Null inputs may make a draft unsolvable, but supplied active values
        # must pass the same checks as Run.
        staged = SimpleNamespace(
            MODEL_PRESETS=self.MODEL_PRESETS, PLASMA_FIELDS=self.PLASMA_FIELDS,
            entries={key: SimpleNamespace(get=lambda value=value: value) for key, value in entries.items()})
        for key, (attr, _) in bindings.items():
            setattr(staged, attr, SimpleNamespace(get=lambda value=controls[key]: value))
        staged_model = HotJassModel() if model is None else model
        errors = HIJassApp._apply_inputs(staged, staged_model, allow_unset=True, inactive_fallbacks=inactive_fallbacks)
        if errors:
            raise ValueError(", ".join(errors))
        entries.update({f"diagnostics.{key}": str(value) for key, value in
                        dataclasses.asdict(self._decode_particle_settings(document)).items()})
        return entries, controls, name, preset, self._decode_fast_ion_settings(document)

    def _save_config(self):
        try:
            document = self._config_document()
            model = HotJassModel()
            inactive_fallbacks = []
            _, labels, name, _, _ = self._decode_config(document, model=model, inactive_fallbacks=inactive_fallbacks)
        except (ValueError, OverflowError, KeyError) as exc:
            self.status.configure(text=f"Config not saved: {exc}", text_color="#c0504d", wraplength=340)
            return
        native, compatible = "HI-FNS JSON", "HOT-JASS JSON"
        selected = ctk.StringVar(master=self, value=native)
        path = filedialog.asksaveasfilename(
            parent=self, title="Save machine inputs (JSON)", defaultextension=".json",
            filetypes=[(native, "*.json"), (compatible, "*.json")], typevariable=selected)
        if not path:
            return
        try:
            if selected.get() == compatible:
                document, notes = export_hot_jass_config(
                    document, labels=labels, model=model, inactive_fallbacks=inactive_fallbacks,
                )
                if not self._confirm_hot_jass_config(name, notes, exporting=True):
                    return
            Path(path).write_text(json.dumps(document, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                                  encoding="utf-8")
        except (OSError, ValueError, OverflowError) as exc:
            self.status.configure(text=f"Config not saved: {exc}", text_color="#c0504d", wraplength=340)
            return
        self.status.configure(text=f"Saved inputs to {Path(path).name}", text_color="gray", wraplength=340)

    @staticmethod
    def _unique_config_object(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"Duplicate configuration key {key!r}")
            result[key] = value
        return result

    @staticmethod
    def _invalid_config_constant(value):
        raise ValueError(f"Invalid JSON number {value}")

    def _confirm_hot_jass_config(self, name, notes, *, exporting=False):
        dialog = ctk.CTkToplevel(self)
        dialog.withdraw()
        dialog.title("Export HOT-JASS configuration" if exporting else "Import HOT-JASS configuration")
        dialog.transient(self)
        dialog.minsize(480, 320)
        dialog.columnconfigure(0, weight=1)
        dialog.rowconfigure(1, weight=1)
        prompt = f"Save {name} as HOT-JASS JSON?" if exporting else f"Load {name} into the input rail?"
        ctk.CTkLabel(dialog, text=prompt, anchor="w", wraplength=600).grid(
            row=0, column=0, sticky="ew", padx=16, pady=(12, 4))
        details = ctk.CTkTextbox(dialog, width=620, height=300, wrap="word")
        details.grid(row=1, column=0, sticky="nsew", padx=16, pady=4)
        details.insert("1.0", "\n\n".join(notes))
        details.configure(state="disabled")
        buttons = ctk.CTkFrame(dialog, fg_color="transparent")
        buttons.grid(row=2, column=0, sticky="e", padx=16, pady=(4, 12))

        confirmed = False

        def accept():
            nonlocal confirmed
            confirmed = True
            dialog.destroy()

        ctk.CTkButton(buttons, text="Cancel", width=90, command=dialog.destroy).pack(side="left", padx=(0, 8))
        action = "Save config" if exporting else "Load config"
        ctk.CTkButton(buttons, text=action, width=110, command=accept).pack(side="left")
        dialog.bind("<Escape>", lambda _: dialog.destroy())
        dialog.update_idletasks()
        x = self.winfo_rootx() + (self.winfo_width() - dialog.winfo_reqwidth()) // 2
        y = self.winfo_rooty() + (self.winfo_height() - dialog.winfo_reqheight()) // 2
        dialog.geometry(f"+{max(x, 0)}+{max(y, 0)}")
        dialog.deiconify()
        dialog.wait_visibility()
        dialog.grab_set()
        dialog.focus_set()
        self.wait_window(dialog)
        return confirmed

    def _load_config(self):
        path = filedialog.askopenfilename(title="Load machine inputs (JSON)", filetypes=[("JSON file", "*.json")])
        if not path:
            return
        try:
            document = json.loads(Path(path).read_text(encoding="utf-8"),
                                  object_pairs_hook=self._unique_config_object,
                                  parse_constant=self._invalid_config_constant)
            notes = []
            inactive_fallbacks = []
            if is_hot_jass_config(document):
                document, notes = convert_hot_jass_config(
                    document, config_type=self.CONFIG_TYPE, schema_version=self.CONFIG_VERSION,
                    units=self.CONFIG_UNITS, presets=self.PLASMA_PRESETS,
                    control_codes={key: codes for key, (_, codes) in self._config_controls().items()},
                )
            staged = self._decode_config(document, inactive_fallbacks=inactive_fallbacks if notes else None)
        except (OSError, ValueError, OverflowError) as exc:
            self.status.configure(text=f"Config not loaded: {exc}", text_color="#c0504d", wraplength=340)
            return
        if notes:
            if inactive_fallbacks:
                notes.append("HI-FNS keeps these out-of-range inactive entries on the rail and uses model "
                             "defaults while they are inactive: " + ", ".join(inactive_fallbacks) + ".")
            if not self._confirm_hot_jass_config(staged[2], notes):
                return
        self._apply_config_inputs(*staged)

    # --------------------------------------------------------------- export
    def _export_summary(self, kind: str):
        if self.last_result is None:
            self.status.configure(text="Nothing to export yet", text_color="#c0504d")
            return
        self._ensure_tab_built("Summary")
        extension = ".pdf" if kind == "pdf" else ".png"
        path = filedialog.asksaveasfilename(
            title="Save HI-FNS summary sheet", defaultextension=extension,
            filetypes=[("PDF file", "*.pdf")] if kind == "pdf"
            else [("PNG image", "*.png"), ("JPEG image", "*.jpg")],
        )
        if path:
            self.sum_fig.savefig(path, bbox_inches="tight")

    def _export_json(self):
        result = self.last_result
        if result is None or not result.ok:
            self.status.configure(text="Nothing to export yet", text_color="#c0504d")
            return
        path = filedialog.asksaveasfilename(
            title="Save HI-FNS run record", defaultextension=".json",
            filetypes=[("JSON file", "*.json")],
        )
        if not path:
            return
        op, model = result.op, result.model
        record = {
            "generated": datetime.now().isoformat(timespec="seconds"),
            "git_sha": self._git_sha(),
            "device": result.device,
            "original_preset": result.original_preset,
            "mode": result.mode,
            "equilibrium": EQUILIBRIUM_MODELS[result.equilibrium],
            "plasma": dataclasses.asdict(result.input_plasma if result.beam_feedback_fit else model.plasma),
            "beams": [dataclasses.asdict(b) for b in model.beams],
            "beam_components": [
                {"beamline": line + 1, "species": beam.species, "energy_keV": beam.beam_energy_keV,
                 "power_MW": beam.power_MW}
                for line, beam in model.beam_components()
            ],  # Same row order as operating_point's per-component arrays.
            "operating_point": dataclasses.asdict(op),
            "summary": result.summary,
            **self._diagnostic_config(result.particle_settings, result.fast_ion_settings),
        }
        if isinstance(result.rotation_settings, MomentumBalanceSettings):
            record["balance_1d"] = dataclasses.asdict(result.rotation_settings)
        elif isinstance(result.rotation_settings, KineticRotationSettings):
            record["kinetic_rotation"] = dataclasses.asdict(result.rotation_settings)
        elif result.rotation_settings is not None:
            record["native_rotation"] = dataclasses.asdict(result.rotation_settings)
        if result.parra_rotation:
            record["parra_rotation"] = True
        if result.beam_feedback_fit is not None:
            record["beam_feedback_fit"] = result.beam_feedback_fit

        def json_values(value):
            if isinstance(value, dict):
                return {key: json_values(item) for key, item in value.items()}
            if isinstance(value, (list, tuple)):
                return [json_values(item) for item in value]
            if isinstance(value, (float, np.floating)):
                return float(value) if math.isfinite(value) else None
            return value

        try:
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(json_values(record), handle, indent=2, allow_nan=False,
                          default=lambda o: float(o) if hasattr(o, "__float__") else str(o))
        except (OSError, ValueError, TypeError) as exc:
            self.status.configure(text=f"Run record not saved: {exc}", text_color="#c0504d")
            return
        self.status.configure(text=f"Wrote {Path(path).name}", text_color="gray")

    # "plasma.<field>" is the entry key for most PlasmaParams fields, but a
    # few live under a different prefix (left over from the Models -> Losses
    # rail reorganisation, or the aux-heating section) -- redirect those.
    _PLASMA_ENTRY_PREFIX_OVERRIDE = {
        "cx_loss_fraction": "models", "cx_n0_over_ne": "models",
        "cx_n0_lcfs_over_ne": "models", "manual_v_phi_m_s": "models",
        "tau_phi_over_tauEi": "models", "f_alpha": "models",
        "p_ecrh_MW": "aux", "ecrh_f_e": "aux", "p_icrh_MW": "aux",
        "icrh_f_e": "aux", "icrh_f_i": "aux",
    }

    def _import_json(self):
        """Load a "Run record (JSON)" previously written by _export_json():
        restores every plasma/beam input field and model toggle, then
        re-solves.         Tolerant of a record from an older/newer HI-FNS version
        (a field this version doesn't have is ignored; a field this version
        expects but the record lacks keeps its current value).
        """
        path = filedialog.askopenfilename(
            title="Load HI-FNS run record", filetypes=[("JSON file", "*.json"), ("All files", "*.*")],
        )
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8") as handle:
                record = json.load(handle)
        except Exception as exc:
            self.status.configure(text=f"Could not read {Path(path).name}: {exc}", text_color="#c0504d")
            return
        plasma_dict = record.get("plasma")
        beam_dicts = record.get("beams")
        if not isinstance(plasma_dict, dict) or not isinstance(beam_dicts, list) or len(beam_dicts) < 2:
            self.status.configure(text="Not a HI-FNS run record (missing plasma/beams)", text_color="#c0504d")
            return

        if any(plasma_dict.get(flag, 1.0) not in (-1.0, 1.0) for flag in ("bt_sign", "ip_sign")):
            self.status.configure(text="Invalid: run record direction flags must be +1 or -1",
                                  text_color="#c0504d")
            return

        try:
            particle_settings = self._decode_particle_settings(record)
            fast_ion_settings = self._decode_fast_ion_settings(record)
        except (ValueError, OverflowError) as exc:
            self.status.configure(text=f"Invalid: {exc}", text_color="#c0504d")
            return
        kinetic = None
        if "kinetic_rotation" in record:
            try:
                if ("balance_1d" in record or "native_rotation" in record or record.get("parra_rotation")
                        or plasma_dict.get("rotation_model", "off") != "off"):
                    raise ValueError("Conflicting rotation models.")
                kinetic = KineticRotationSettings(**record["kinetic_rotation"])
            except (TypeError, ValueError, OverflowError) as exc:
                self.status.configure(text=f"Invalid rotation settings. {exc}", text_color="#c0504d")
                return
        balance = None
        if "balance_1d" in record:
            try:
                if record.get("native_rotation") or record.get("parra_rotation"):
                    raise ValueError("Conflicting rotation models.")
                balance = MomentumBalanceSettings(**record["balance_1d"])
            except (TypeError, ValueError, OverflowError) as exc:
                self.status.configure(text=f"Invalid rotation settings. {exc}", text_color="#c0504d")
                return
        native_rotation = record.get("native_rotation")
        if native_rotation is not None:
            try:
                defaults = dataclasses.asdict(ROTATION_DEFAULTS)
                optional = {"edge_er_V_m", "poloidal_velocity_m_s"}
                self._require_config_keys(native_rotation, defaults.keys() - optional, "native_rotation",
                                          optional=optional)
                native_rotation = defaults | native_rotation
                if any(type(value) not in (int, float) or not math.isfinite(value)
                       for key, value in native_rotation.items()
                       if key != "edge_er_V_m" or value is not None) or native_rotation["diffusivity_m2_s"] <= 0:
                    raise ValueError("Native rotation requires finite settings and positive diffusivity.")
            except (ValueError, OverflowError) as exc:
                self.status.configure(text=f"Invalid: {exc}", text_color="#c0504d")
                return

        feedback_fit = record.get("beam_feedback_fit")
        if feedback_fit is not None:
            try:
                feedback_fit = fit_request(feedback_fit)
                if record.get("equilibrium") not in ("analytical_miller", "calculated_2d"):
                    raise ValueError("Beam feedback needs a Miller or Calculated 2D base equilibrium.")
            except (ValueError, TypeError, OverflowError) as exc:
                self.status.configure(text=f"Invalid: {exc}", text_color="#c0504d")
                return

        self.fast_ion_angle.set(self._fast_ion_label(fast_ion_settings.angular_model))
        for key, value in dataclasses.asdict(particle_settings).items():
            self._set_entry(f"diagnostics.{key}", value)

        def set_entry(key, value):
            if key in self.entries:
                self.entries[key].delete(0, "end")
                self.entries[key].insert(0, str(value))

        if "hydrogen_fraction" not in plasma_dict:
            set_entry("plasma.hydrogen_fraction", 0.0)
        defaults = self.MODEL_PRESETS["defaults"]["plasma"]
        self.cm_energy_var.set(plasma_dict.get("cm_energy_correction", defaults["cm_energy_correction"]))
        for field in ("tauE_enhancement", "q0", "delayed_loss_factor"):
            if field not in plasma_dict:
                set_entry(f"plasma.{field}", defaults[field])
        for field, flag, key, unit in (
            ("toroidal_field", "bt_sign", "plasma.toroidal_field", 1.0),
            ("plasma_current", "ip_sign", "plasma.plasma_current_MA", 1.0e6),
        ):
            if field in plasma_dict:
                raw = plasma_dict[field]
                try:
                    value = abs(float(raw)) / unit * plasma_dict.get(flag, 1.0)
                except (TypeError, ValueError, OverflowError):
                    value = raw
                set_entry(key, value)
        for field, value in plasma_dict.items():
            if field in ("toroidal_field", "plasma_current"):
                continue
            prefix = self._PLASMA_ENTRY_PREFIX_OVERRIDE.get(field, "plasma")
            set_entry(f"{prefix}.{field}", value)

        def set_by_label(var, mapping, wanted):
            for label, key in mapping.items():
                if key == wanted:
                    var.set(label)
                    return

        self.equilibrium_var.set(DEFAULT_EQUILIBRIUM)
        set_by_label(self.equilibrium_var, EQUILIBRIUM_MODELS, record.get("equilibrium"))
        set_by_label(self.confinement_var, CONFINEMENT_MODES,
                     (plasma_dict.get("tau_Ee_mode", "fixed"), plasma_dict.get("tau_Ei_mode", "fixed")))
        self.orbit_var.set(bool(plasma_dict.get("enable_orbit_loss", False)))
        set_by_label(self.orbit_model_var, ORBIT_MODELS, plasma_dict.get("orbit_model", "large_aspect"))
        set_by_label(self.cx_model_var, CX_MODELS, plasma_dict.get("cx_model", "manual_fraction"))
        set_by_label(self.rotation_model_var, ROTATION_MODELS, plasma_dict.get("rotation_model", "off"))
        for field, value in (native_rotation or dataclasses.asdict(ROTATION_DEFAULTS)).items():
            set_entry(f"rotation.{field}", "" if value is None else value)
        self.kinetic_er_var.set(", ".join(map(str, kinetic.er_interior_V_m)) if kinetic else "")
        self.kinetic_geometry_var.set(GEOMETRY_LABELS[kinetic.geometry_mode if kinetic else "circular"])
        self.kinetic_source_var.set(KINETIC_LABELS[kinetic.source_mode if kinetic else "analytic"])
        set_entry("rotation.peaked_fraction", kinetic.peaked_fraction if kinetic else 0.)
        extensions = balance.extensions if balance else BalanceExtensions()
        self.particle_convection_var.set(extensions.particle_convection)
        for key in MOMENTUM_DEFAULTS:
            set_entry("momentum." + key, getattr(extensions, key))
        if kinetic is not None:
            set_by_label(self.rotation_model_var, ROTATION_MODELS, "kinetic")
            set_entry("rotation.edge_er_V_m", kinetic.edge_er_V_m)
        elif balance is not None:
            set_by_label(self.rotation_model_var, ROTATION_MODELS, balance.mode)
            set_entry("rotation.edge_omega_rad_s", balance.edge_omega_rad_s)
            if balance.diffusivity_m2_s is None:
                set_entry("models.tau_phi_over_tauEi", balance.tau_phi_over_tauEi)
            else:
                set_entry("rotation.diffusivity_m2_s", balance.diffusivity_m2_s)
        elif native_rotation is not None:
            self.rotation_model_var.set("Native 1D + Parra" if record.get("parra_rotation") is True else "Native 1D")
        elif record.get("parra_rotation") is True:
            self.rotation_model_var.set("Parra intrinsic")
        self.beam_beam_var.set(bool(plasma_dict.get("enable_beam_beam", False)))
        self.equip_var.set(bool(plasma_dict.get("enable_equipartition", False)))
        self.alpha_var.set(bool(plasma_dict.get("alpha_heating", False)))
        self.profile_var.set(bool(plasma_dict.get("profile_averaging", False)))

        for i, beam in enumerate(beam_dicts[:2]):
            prefix = f"beam{i}"
            fractions = beam.get("energy_fractions", DEFAULT_BEAM_ENERGY_FRACTIONS)
            try:
                shares = tuple(100.0 * float(fraction) for fraction in fractions)
            except (TypeError, ValueError):
                shares = ()
            if len(shares) != len(BEAM_SHARE_FIELDS):
                shares = ("", "", "")
            for (_, field), share in zip(BEAM_SHARE_FIELDS, shares):
                set_entry(f"{prefix}.{field}", share)
            for field in ("species", "power_MW", "beam_energy_keV", "tangent_R_m",
                          "tangent_Z_m", "manual_shine_through_fraction"):
                if field in beam and beam[field] is not None:
                    set_entry(f"{prefix}.{field}", beam[field])
            for field, default in self.MODEL_PRESETS["defaults"]["beam"].items():
                set_entry(f"{prefix}.{field}", beam.get(field, default))
            set_by_label(getattr(self, f"shine_var_{i}"), SHINE_LABEL_TO_MODEL,
                         beam.get("shine_through_model", "manual"))
            getattr(self, f"beam_dir_var_{i}").set("co" if beam.get("co_current", True) else "counter")

        name = record.get("device", "custom")
        self.active_device, self._original_preset = self._restore_machine_identity(
            name, record.get("original_preset", name))
        self._highlight_active_preset()
        run_options = {} if feedback_fit is None else {"feedback_fit": feedback_fit}
        if self._run(**run_options):
            self.status.configure(text=f"Loaded {Path(path).name}", text_color="gray")

    @staticmethod
    def _git_sha() -> str:
        try:
            return subprocess.check_output(
                ["git", "rev-parse", "--short", "HEAD"],
                cwd=Path(__file__).parent, stderr=subprocess.DEVNULL,
            ).decode().strip()
        except Exception:
            return "unknown"

    # -------------------------------------------------------------- settings
    def _load_settings(self) -> dict:
        try:
            saved = json.loads(SETTINGS_PATH.read_text(encoding="utf-8"))
            if not isinstance(saved, dict):
                return {}
            saved.pop("_equilibrium", None)
            for beam in ("beam0", "beam1"):
                for dimension in ("beam_width_m", "beam_height_m"):
                    saved.pop(f"{beam}.{dimension}", None)
            return saved
        except Exception:
            return {}

    def _save_settings(self):
        data = self._rail_values()
        data["_fast_ion_angular_model"] = self._fast_ion_settings().angular_model
        data["_mode"] = self.mode_toggle.get()
        data["_ui_scale"] = UI_SCALES[self._ui_scale_idx]
        data["_confinement"] = self.confinement_var.get()
        data["_orbit_loss"] = bool(self.orbit_var.get())
        data["_orbit_model"] = self.orbit_model_var.get()
        data["_equipartition"] = bool(self.equip_var.get())
        data["_alpha_heating"] = bool(self.alpha_var.get())
        data["_profile_averaging"] = bool(self.profile_var.get())
        data["_cx_model"] = self.cx_model_var.get()
        data["_rotation_model"] = self.rotation_model_var.get()
        data["_kinetic_er"] = self.kinetic_er_var.get()
        data["_kinetic_geometry"] = self.kinetic_geometry_var.get()
        data["_kinetic_source"] = self.kinetic_source_var.get()
        data["_particle_convection"] = self.particle_convection_var.get()
        data["_beam_beam"] = bool(self.beam_beam_var.get())
        data["_cm_energy_correction"] = bool(self.cm_energy_var.get())
        data["_active_device"] = self.active_device
        data["_original_preset"] = self._original_preset
        data["_resume_run"] = self._solved_input_state == self._input_state()
        for beam_index in (0, 1):
            for dimension in ("beam_width_m", "beam_height_m"):
                data.pop(f"beam{beam_index}.{dimension}", None)
            data[f"beam{beam_index}._shine"] = getattr(self, f"shine_var_{beam_index}").get()
            data[f"beam{beam_index}._dir"] = getattr(self, f"beam_dir_var_{beam_index}").get()
        try:
            SETTINGS_PATH.parent.mkdir(parents=True, exist_ok=True)
            SETTINGS_PATH.write_text(json.dumps(data, indent=2), encoding="utf-8")
        except Exception:
            pass

    def _on_close(self):
        # CustomTkinter's teardown destroys every widget individually
        # (Python-level, one Tcl call per widget), which for this window's
        # widget count can take tens of seconds and reads as "frozen" or
        # "won't close". Settings are already saved by this point, so there
        # is nothing left to lose by skipping the graceful per-widget
        # destroy: hide the window immediately (instant feedback) and end
        # the process directly -- the OS reclaims every window and the
        # (daemon) solver thread right away.
        if "Track" in self._built_tabs:
            self.ion_track_view.shutdown()
        if "Rotation" in self._built_tabs:
            self.orbit_worker.shutdown(wait=False, cancel_futures=True)
        self._save_settings()
        self.withdraw()
        os._exit(0)


if __name__ == "__main__":
    try:
        HIJassApp().mainloop()
    except Exception as exc:  # noqa: BLE001
        message = str(exc).lower()
        if "display" in message or "tk" in message or "no $display" in message:
            print("HI-FNS requires a desktop session with a valid DISPLAY.")
        else:
            raise
