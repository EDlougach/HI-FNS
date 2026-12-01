# HOT-JASS source notice (app.py reconstruction and writer)
# BSD 3-Clause License
#
# Copyright (c) 2026, Eugenia Dlougach
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice, this
#    list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from
#    this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

"""Serialize the HOT-JASS NBI_OUT v1 compatibility product from a solved snapshot.

Reconstruction and fixed-width writer adapted from HOT-JASS app.py (69650ad),
distributed under the BSD 3-Clause License. This adapter uses the existing scientific current
cache and omits the web preview. The reconstructed columns stay in this format.
"""

from dataclasses import dataclass

import numpy as np

from hotjass import physics as hj_physics
from scientific_results import ScientificResult
from scientific_results_export import atomic_output


_trapezoid = getattr(np, "trapezoid", None) or np.trapz

PRESSURE_MODELS = {
    "Birth pitch + scattering": None,
    "Isotropic": 1.0 / 3.0,
    "Anisotropic (parallel)": 1.0,
}


@dataclass(frozen=True)
class NBIOutOptions:
    """Export-only controls with the same defaults as the HOT-JASS web UI."""

    na1: int = 100
    pressure: str = "Birth pitch + scattering"

    def __post_init__(self):
        if type(self.na1) is not int or not 5 <= self.na1 <= 1000:
            raise ValueError("Grid points NA1 must be an integer from 5 to 1000.")
        if self.pressure not in PRESSURE_MODELS:
            raise ValueError("Select a supported fast-ion pressure convention.")


NBI_OUT_COLUMNS = ("RHO", "PEBM", "PIBM", "PBEAM", "NIBM", "PBLON", "PBPER", "CUFI", "CUBM",
                   "SNEBM", "SNNBM", "SNIBM1", "SNIBM2", "SNIBM3", "SCUBM", "NNBM1", "NNBM2",
                   "NNBM3", "STNBDP", "SDNBDP1", "SDNBDP2", "SDNBTP")


def _pitch_relax_l2(uc3: np.ndarray, beta: np.ndarray, n: int = 200) -> np.ndarray:
    """Energy-weighted relaxation of the l = 2 pitch moment over the steady
    slowing-down distribution: int u^4/(u^3+u_c^3) G^beta du / int u^4/(u^3+u_c^3) du,
    G = u^3 (1+u_c^3)/(u^3+u_c^3). G^(beta/3) is the l = 1 factor of the NBCD
    model (hotjass.current._pitch_integral); l = 2 decays as G^beta."""
    u = (np.arange(n) + 0.5) / n
    u3 = u[None, :] ** 3
    c = np.asarray(uc3, dtype=float).reshape(-1, 1)
    b = np.asarray(beta, dtype=float).reshape(-1, 1)
    w = u[None, :] ** 4 / (u3 + c)
    g = u3 * (1.0 + c) / (u3 + c)
    return (np.sum(w * g ** b, axis=1) / np.sum(w, axis=1)).reshape(np.shape(uc3))


def _fast_pitch2_profiles(op, model, components) -> list:
    """Energy-weighted <xi^2>(rho) per beam component on op.rho_profile:
    <xi^2> = 1/3 + (2/3) P2(xi0) K(u_c, beta), xi0 the birth-weighted mean
    pitch (op.beam_pitch_profiles; the spread within a bin is neglected),
    K = _pitch_relax_l2, with E_c, u_c and beta = Z_eff/Zbar exactly as in
    hotjass.current (same impurity, D/T mix and profiles)."""
    cfg = model._tokamak_config()
    zeff = max(float(model.plasma.effective_charge), 1.0)
    ne = np.maximum(np.asarray(op.ne_profile_m3, dtype=float), 1.0e10)
    te = np.maximum(np.asarray(op.Te_profile_keV, dtype=float), 0.01)
    n_fuel = np.asarray(op.n_fuel_profile_m3, dtype=float)
    ne1, nc1 = hj_physics.compute_charge_neutrality(1.0, zeff)
    n_c, zc = (nc1 / ne1) * ne, hj_physics.Z_IMPURITY
    n_d, n_t = float(cfg.mix_D) * n_fuel, float(cfg.mix_T) * n_fuel
    n_h = float(cfg.mix_H) * n_fuel
    zh = (n_h + n_d / 2.0 + n_t / 3.0 + n_c * zc ** 2 / 12.0) / ne
    out = []
    for (_, beam), xi0 in zip(components, op.beam_pitch_profiles):
        ab = hj_physics.beam_mass_number(beam.species.upper())
        uc3 = (14.8 * ab * te * zh ** (2.0 / 3.0) / max(beam.beam_energy_keV, 1e-6)) ** 1.5
        beta = zeff / np.maximum((n_h * ab + n_d * ab / 2.0 + n_t * ab / 3.0 + n_c * zc ** 2 * ab / 12.0) / ne, 1e-6)
        p2_0 = 1.5 * np.asarray(xi0, dtype=float) ** 2 - 0.5
        out.append(1.0 / 3.0 + (2.0 / 3.0) * p2_0 * _pitch_relax_l2(uc3, beta))
    return out


def _tau_ratio_on(op, i: int, rho) -> np.ndarray:
    """tau_eff/tau_S of beam component i on rho (delayed orbit loss; 1 when off)."""
    if i < len(op.beam_tau_ratio_profiles):
        return np.interp(rho, op.deposition_rho, op.beam_tau_ratio_profiles[i])
    return np.ones_like(np.asarray(rho, dtype=float))


def _nbi_out_data(model, op, scientific, current, options):
    """Scalars, per-source rows and profile columns of NBI_OUT v1 from the
    last solve. Profiles need profile-corrected 0-D (the solver's plasma
    profiles); without it STATUS = -3 and every column but RHO is zero.
    Not modelled by HOT-Jass, written as zeros: SNNBM (bulk-ion CX on beam
    neutrals) and NNBM1-3 (beam-neutral densities)."""
    plasma = model.plasma
    na1, pitch2 = options.na1, PRESSURE_MODELS[options.pressure]
    components = model.beam_components()
    rho = (np.arange(na1) + 0.5) / na1
    drho = 1.0 / na1
    vol = model.plasma_volume()
    cols = {c: np.zeros(na1) for c in NBI_OUT_COLUMNS}
    cols["RHO"] = rho * plasma.minor_radius * np.sqrt(plasma.elongation)

    def vint(f):                                   # integral f dV, dV = V 2 rho drho
        return float(vol * np.sum(f * 2.0 * rho) * drho)

    # Per beamline (ASTRA beam-file groups), folded over its E, E/2, E/3.
    sources = []
    for source in scientific.beamlines:
        k = source.source_index
        pinj = pshine = ploss = 0.0
        for j, (line, beam) in enumerate(components):
            if line != k:
                continue
            pw = beam.power_MW * 1.0e6
            fc = op.f_capture[j] if j < len(op.f_capture) else 1.0
            fo = op.f_orbit_loss[j] if j < len(op.f_orbit_loss) else 0.0
            fx = op.f_cx_loss[j] if j < len(op.f_cx_loss) else plasma.cx_loss_fraction
            fd = op.f_delayed_loss[j] if j < len(op.f_delayed_loss) else 0.0
            pinj, pshine = pinj + pw, pshine + pw * (1.0 - fc)
            ploss += pw * fc * (fo + (1.0 - fo) * fx + (1.0 - fo) * (1.0 - fx) * fd)
        sources.append((k + 1, pinj, pshine, pinj - pshine, ploss))

    torque = sum(hj_physics.nbi_torque_Nm(
        beam.power_MW * 1.0e6 * (op.f_capture[j] if j < len(op.f_capture) else 1.0)
        * (1.0 - (op.f_orbit_loss[j] if j < len(op.f_orbit_loss) else 0.0))
        * (1.0 - (op.f_cx_loss[j] if j < len(op.f_cx_loss) else plasma.cx_loss_fraction)),
        beam.beam_energy_keV, beam.species.upper(),
        beam.tangent_R_m if beam.tangent_R_m is not None else plasma.major_radius,
        bool(beam.co_current)) for j, (_, beam) in enumerate(components))
    status, message = 0, ""
    ibm = 0.0
    if op.rho_profile and op.beam_birth_profiles_m3s:
        r_op = np.asarray(op.rho_profile)

        def on_grid(values):
            return np.interp(rho, r_op, np.asarray(values, dtype=float))

        ne = on_grid(op.ne_profile_m3)
        te = on_grid(op.Te_profile_keV)
        xi2_parts = _fast_pitch2_profiles(op, model, components) if pitch2 is None else []
        for j, ((_, beam), birth) in enumerate(zip(components, op.beam_birth_profiles_m3s)):
            sp = beam.species.upper()
            eb = beam.beam_energy_keV
            src = on_grid(birth)                          # confined births [m^-3 s^-1]
            dep = src * eb * 1.0e3 * hj_physics.E_CHARGE   # W/m^3
            le = op.Le[j] if j < len(op.Le) else 0.5
            li = op.Li[j] if j < len(op.Li) else 1.0 - le
            dl = j < len(op.beam_survival_P)              # delayed orbit loss on
            lost_n = on_grid(op.beam_dl_lost_N_profiles[j]) if dl else 0.0
            if dl:
                le = np.maximum(le - on_grid(op.beam_dl_eps_e_profiles[j]), 0.0)
                li = np.maximum(li - on_grid(op.beam_dl_eps_i_profiles[j]), 0.0)
            cols["PEBM"] += le * dep
            cols["PIBM"] += li * dep
            cols["PBEAM"] += (le + li) * dep
            cols["SNEBM"] += src
            # thermal ion source: the beam ions that thermalise (not those lost on the way)
            cols[{"H": "SNIBM1", "D": "SNIBM2", "T": "SNIBM3"}.get(sp, "SNIBM1")] += src * (1.0 - lost_n)
            # Fast ions of this component, as the solver: S h tau_th(n_e, T_e) (x tau_eff/tau_S).
            tau = np.array([hj_physics.thermalization_time(float(n), float(t), eb, sp)
                            if (n > 0.0 and t > 1.0e-4) else 0.0 for n, t in zip(ne, te)])
            if dl:
                tau = tau * _tau_ratio_on(op, j, rho)
                rows = np.abs(np.asarray(op.rho_profile)[None, :] - rho[:, None]).argmin(axis=1)
                surv_rows = [(op.beam_survival_u[j][r], op.beam_survival_P[j][r]) for r in rows]
            nb = src * tau
            cols["NIBM"] += nb
            e_avg = np.array([hj_physics.average_fast_energy_keV(float(t), eb, sp) for t in te])
            if dl:                                         # survivors' mean energy, per radius
                eg = np.linspace(1.0e-3, eb, 301)
                for i in range(na1):
                    f_i = hj_physics.slowing_down_distribution(float(max(te[i], 1e-4)), 1.0, eb, eg, sp,
                                                               surv_rows[i])
                    if _trapezoid(f_i, eg) > 0.0:
                        e_avg[i] = _trapezoid(eg * f_i, eg) / _trapezoid(f_i, eg)
            u = nb * e_avg * 1.0e3 * hj_physics.E_CHARGE      # energy density = PBPER + PBLON/2
            xi2 = on_grid(xi2_parts[j]) if pitch2 is None else np.full(na1, pitch2)
            cols["PBLON"] += 2.0 * xi2 * u
            cols["PBPER"] += (1.0 - xi2) * u
            # Momentum: each birth carries m v R_tan (nbi_torque_Nm); force
            # density = torque density / R0, positive along I_p.
            r_t = beam.tangent_R_m if beam.tangent_R_m is not None else plasma.major_radius
            m_b = hj_physics.beam_mass_number(sp) * hj_physics.M_PROTON
            v_b = float(hj_physics.beam_velocity(eb, sp))
            cols["SCUBM"] += (1.0 if beam.co_current else -1.0) * src * m_b * v_b * r_t / plasma.major_radius
            # Beam-target rates per target ion, n_b <sigma v> over the local
            # slowing-down spectrum (as beam_target_*_from_profiles).
            if sp not in ("D", "T") or eb <= 0.0:
                continue
            energies = np.linspace(1.0e-3, eb, 601)
            if sp == "D":
                v = np.abs(hj_physics.beam_velocity(energies, "D")
                           - (1.0 if beam.co_current else -1.0) * op.v_phi_m_s)
                e_rel = 0.5 * hj_physics.M_D * v ** 2 / (1.0e3 * hj_physics.E_CHARGE)
                sv_p = hj_physics.bosch_hale_dd_cross_section(e_rel, "p", plasma.cm_energy_correction) * v
                sv_n = hj_physics.bosch_hale_dd_cross_section(e_rel, "n", plasma.cm_energy_correction) * v
            sv_dt = hj_physics.beam_target_reactivity_spectrum(energies, sp, op.v_phi_m_s,
                                                               bool(beam.co_current),
                                                               plasma.cm_energy_correction)
            for i in range(na1):
                if nb[i] <= 0.0 or te[i] <= 1.0e-4:
                    continue
                f = hj_physics.slowing_down_distribution(float(te[i]), float(nb[i]), eb, energies, sp,
                                                         surv_rows[i] if dl else None)
                if sp == "D":
                    cols["SDNBTP"][i] += _trapezoid(f * sv_dt, energies)
                    cols["SDNBDP1"][i] += _trapezoid(f * sv_p, energies)
                    cols["SDNBDP2"][i] += _trapezoid(f * sv_n, energies)
                else:
                    cols["STNBDP"][i] += _trapezoid(f * sv_dt, energies)
        if current is not None:
            # Use the raw cached CurrentDrive values. The standard scientific
            # result masks non-finite samples, while the legacy writer formats them.
            r_cd = np.asarray(scientific.grids["current_rho"].coordinates[0].values)
            cols["CUBM"] = np.interp(rho, r_cd, current.j_nb)
            unshielded = np.sum([np.asarray(x) for x in current.j_fast_per_beam], axis=0) if (
                len(current.j_fast_per_beam)) else np.zeros(len(r_cd))
            cols["CUFI"] = np.interp(rho, r_cd, unshielded)
            ibm = current.I_nb_A
        elif op.feasible:
            raise ValueError("NBI_OUT requires the cached current diagnostic for this solved point.")
    else:
        status, message = -3, "NBI profiles need profile-corrected 0-D (PLASMA)"

    pinj = sum(s[1] for s in sources)
    pshine = sum(s[2] for s in sources)
    ploss = sum(s[4] for s in sources)
    pion = pinj - pshine
    pheat = vint(cols["PEBM"] + cols["PIBM"])
    if status == 0 and abs(pion - (pheat + ploss)) > 1.0e-2 * max(pion, 1.0):
        status = 1
        message = (f"Energy balance: PION - PHEAT - PLOSS = {(pion - pheat - ploss) * 1e-6:.3g} MW "
                   "(cutoff deposition dropped births; use an ST orbit model)")
    scalars = [
        ("TIME", 0.0), ("NCALL", 0), ("NA1", na1), ("STATUS", status), ("MESSAGE", message),
        ("PINJ", pinj), ("PSHINE", pshine), ("PION", pion), ("PLOSS", ploss), ("PHEAT", pheat),
        ("WFAST", vint(cols["PBPER"] + 0.5 * cols["PBLON"])),
        ("IBM", ibm), ("TORQ", torque),
        ("NRATE", op.neutron_rate_beam_s + op.neutron_rate_bb_s), ("NSRC", len(sources)),
    ]
    return scalars, sources, cols


def nbi_out_text(model, op, scientific: ScientificResult, *, current, options: NBIOutOptions) -> str:
    """Render NBI_OUT v1 from a model, point and scientific cache for the same solve."""
    if scientific.backend != "hotjass" or scientific.backend_version != "0.9.0":
        raise ValueError("NBI_OUT v1 compatibility requires a hotjass v0.9.0 result.")
    if (scientific.effective_inputs["operating_density_m3"] != op.ne0_m3
            or len(scientific.beamlines) != len(model.beams)
            or (current is not None) != ("current_rho" in scientific.grids)):
        raise ValueError("NBI_OUT requires scientific and current data from the same solved point.")
    scalars, sources, columns = _nbi_out_data(model, op, scientific, current, options)
    out = ["# NBI_OUT v1"]
    for key, val in scalars:
        if isinstance(val, str):
            out.append(f'{key:<10}"{val}"')
        elif isinstance(val, int):
            out.append(f"{key:<10}{val:10d}")
        else:
            out.append(f"{key:<10}{val:24.16E}")
    out.append("SOURCES")
    out += [f"{n:10d}" + "".join(f"{x:24.16E}" for x in row) for n, *row in sources]
    out.append(f"{'NPROF':<10}{len(NBI_OUT_COLUMNS):10d}")
    out.append("COLUMNS " + " ".join(NBI_OUT_COLUMNS))
    table = np.column_stack([columns[c] for c in NBI_OUT_COLUMNS])
    out += ["".join(f"{x:24.16E}" for x in row) for row in table]
    out.append("END")
    return "\n".join(out) + "\n"


def export_nbi_out(model, op, scientific: ScientificResult, path, *, current, options: NBIOutOptions):
    """Write a complete legacy file atomically."""
    content = nbi_out_text(model, op, scientific, current=current, options=options)
    with atomic_output(path) as file:
        file.write(content.encode("ascii"))
