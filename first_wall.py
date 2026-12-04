"""Uncollided neutron source and first-wall point-kernel diagnostic.

Adapted from HOT-JASS Web. Source weighting supports the solved BeamPlasma
radial coordinate and falls back to a uniform source for missing profiles.
"""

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

import numpy as np


FW_GAP_OVER_A = 0.5   # assumed plasma-first-wall gap, in units of the minor radius


def first_wall_contour(plasma, gap_over_a: float = FW_GAP_OVER_A, th=None):
    """First wall at Miller angles `th`: the D-shape boundary (same as the
    Geometry plot) offset outward along its normal by g = gap_over_a * a. On
    the inboard side the wall cannot sit inside the centre post (when one is
    set explicitly) or the axis, so R is clipped there.
    Returns (R_w, Z_w, n_R, n_Z), n = unit normal pointing away from the plasma."""
    R0, a, kappa = plasma.major_radius, plasma.minor_radius, plasma.elongation
    delta = np.clip(plasma.triangularity, -0.999, 0.999)
    th = np.linspace(0.0, 2.0 * np.pi, 2001) if th is None else np.asarray(th, dtype=float)
    x = np.arcsin(delta)
    R = R0 + a * np.cos(th + x * np.sin(th))
    Z = kappa * a * np.sin(th)
    dR = -a * np.sin(th + x * np.sin(th)) * (1.0 + x * np.cos(th))
    dZ = kappa * a * np.cos(th)
    norm = np.maximum(np.hypot(dR, dZ), 1e-12)
    n_R, n_Z = dZ / norm, -dR / norm
    g = gap_over_a * a
    Rw, Zw = R + g * n_R, Z + g * n_Z
    r_min = max(plasma.centrepost_radius if plasma.centrepost_radius > 0.0 else 0.0, 0.01 * R0)
    clipped = Rw < r_min
    Rw = np.where(clipped, r_min, Rw)
    n_R, n_Z = np.where(clipped, -1.0, n_R), np.where(clipped, 0.0, n_Z)   # flat centre-post face
    return Rw, Zw, n_R, n_Z


def first_wall_area_m2(plasma, gap_over_a: float = FW_GAP_OVER_A) -> float:
    """First-wall area [m^2] of first_wall_contour(), S = 2 pi \\oint R dl."""
    Rw, Zw, _, _ = first_wall_contour(plasma, gap_over_a)
    dl = np.hypot(np.diff(Rw), np.diff(Zw))
    return float(2.0 * np.pi * np.sum(0.5 * (Rw[1:] + Rw[:-1]) * dl))


def wall_neutron_profile(plasma, op, gap_over_a: float = FW_GAP_OVER_A,
                         n_wall: int = 61, n_rho: int = 16, n_th: int = 32, n_phi: int = 32,
                         *, equilibrium=None, volume_radius=None) -> dict:
    """Poloidal profile of the uncollided neutron flux on first_wall_contour().

    Source S(rho) [n m^-3 s^-1], uniform on the selected flux surfaces: the solver's thermal and beam-target
    fusion-power profiles, each scaled to its own neutron yield (beam-beam
    takes the beam-target shape); uniform when profile averaging is off.
    Point kernel, no attenuation in the plasma, nothing scattered back:

        J(x_w)   = sum S dV (n.d) / (4 pi d^2)    current through the wall
        phi(x_w) = sum S dV       / (4 pi d^2)    scalar flux

    Lines of sight that cross the centre column (a cylinder at the inboard
    wall radius) are blocked. Up-down and +-phi symmetry: wall points on the
    upper half only, source over phi in [0, pi], doubled.
    \\oint J dA = Y_n is returned as `closure` (a check, ~1).
    Returns arrays over the upper wall (theta_deg from the outboard midplane,
    about (R0, 0)) in n m^-2 s^-1."""
    R0, a, kappa = plasma.major_radius, plasma.minor_radius, plasma.elongation
    x = np.arcsin(np.clip(plasma.triangularity, -0.999, 0.999))
    # source cells (cell centres) on the Miller grid
    rho = (np.arange(n_rho) + 0.5) / n_rho
    th = (np.arange(n_th) + 0.5) * 2.0 * np.pi / n_th
    rr, tt = np.meshgrid(rho, th, indexing="ij")
    u = tt + x * np.sin(tt)
    R = R0 + rr * a * np.cos(u)
    Z = kappa * rr * a * np.sin(tt)
    jac = np.abs(a * np.cos(u) * kappa * rr * a * np.cos(tt)
                 + rr * a * np.sin(u) * (1.0 + x * np.cos(tt)) * kappa * a * np.sin(tt))
    dA = jac * (1.0 / n_rho) * (2.0 * np.pi / n_th)                    # poloidal cell area
    cell_volume = 2.0 * np.pi * R * dA
    labels = rr
    if equilibrium is not None:
        labels = volume_radius(equilibrium.rho(R, Z))
    inside_source = np.isfinite(labels)
    y_th = op.neutron_rate_thermal_s
    y_b = op.neutron_rate_beam_s + op.neutron_rate_bb_s
    rho = np.linspace(0.0, 1.0, 121)

    def source_profile(profile, yield_s):
        if len(op.rho_profile) > 1 and len(profile) == len(op.rho_profile) and np.any(np.asarray(profile) > 0):
            local = np.interp(labels, op.rho_profile, profile)
            radial = np.interp(rho, op.rho_profile, profile)
        else:
            local, radial = np.ones_like(labels), np.ones_like(rho)
        local = np.where(inside_source, np.maximum(local, 0), 0.0)
        norm = np.sum(local * cell_volume)
        scale = yield_s / norm if norm > 0.0 else 0.0
        return local * scale, np.maximum(radial, 0) * scale

    th_cells, th_profile = source_profile(op.pf_thermal_profile_wm3, y_th)
    beam_cells, beam_profile = source_profile(op.pf_beam_profile_wm3, y_b)
    S = th_profile + beam_profile
    src = ((th_cells + beam_cells) * R * dA).ravel()
    Rs, Zs = R.ravel(), Z.ravel()
    phi = (np.arange(n_phi) + 0.5) * np.pi / n_phi
    cphi, sphi = np.cos(phi), np.sin(phi)
    xs, ys = Rs[:, None] * cphi, Rs[:, None] * sphi                     # (n_src, n_phi)
    w = 2.0 * src[:, None] * (np.pi / n_phi) / (4.0 * np.pi)          # 2: phi in [-pi, 0] mirrored
    # wall points on the upper half, and the blocking cylinder
    th_w = np.linspace(0.0, np.pi, n_wall)
    Rw, Zw, nR, nZ = first_wall_contour(plasma, gap_over_a, th_w)
    Rc, Zc, _, _ = first_wall_contour(plasma, gap_over_a, np.linspace(0.0, 2.0 * np.pi, 241))
    r_blk = float(Rc.min())
    # inside-the-vessel mask on an (R, Z) grid, for the first-crossing test: the torus is
    # not convex, so a near-tangential ray can leave the vessel and come back in -- it
    # must stop at the first wall it meets
    from matplotlib.path import Path
    n_g = 250
    r_lo, r_hi, z_hi = float(Rc.min()), float(Rc.max()), float(np.abs(Zc).max())
    gR, gZ = np.linspace(r_lo, r_hi, n_g), np.linspace(-z_hi, z_hi, n_g)
    GR, GZ = np.meshgrid(gR, gZ, indexing="ij")
    inside = Path(np.c_[Rc, Zc]).contains_points(np.c_[GR.ravel(), GZ.ravel()], radius=1e-9)
    inside = np.r_[inside.reshape(n_g, n_g).ravel(), False]            # last entry: off the grid
    sR, sZ = (n_g - 1) / (r_hi - r_lo), (n_g - 1) / (2.0 * z_hi)
    t_s = np.linspace(0.08, 0.92, 8)
    J, F = np.zeros(n_wall), np.zeros(n_wall)
    for k in range(n_wall):
        dx, dz = Rw[k] - xs, Zw[k] - Zs[:, None]
        d2 = dx * dx + ys * ys + dz * dz
        L2 = np.maximum((xs - Rw[k]) ** 2 + ys * ys, 1e-30)            # chord projected on the midplane
        t = np.clip(Rw[k] * (Rw[k] - xs) / L2, 0.0, 1.0)
        c2 = (Rw[k] + t * (xs - Rw[k])) ** 2 + (t * ys) ** 2            # closest approach to the axis
        cosn = (dx * nR[k] + dz * nZ[k]) / np.sqrt(d2)
        seen = (c2 >= r_blk * r_blk * (1.0 - 1e-9)) & (cosn > 0.0)
        idx = np.nonzero(seen)
        if idx[0].size:                                                # drop rays that leave first
            xi, yi, zi = xs[idx], ys[idx], Zs[idx[0]]
            ok = np.ones(xi.size, dtype=bool)
            for ts in t_s:
                iR = np.rint((np.hypot(xi + ts * (Rw[k] - xi), yi - ts * yi) - r_lo) * sR).astype(np.int64)
                iZ = np.rint((zi + ts * (Zw[k] - zi) + z_hi) * sZ).astype(np.int64)
                cell = np.where((iR >= 0) & (iR < n_g) & (iZ >= 0) & (iZ < n_g), iR * n_g + iZ, n_g * n_g)
                ok &= inside[cell]
            seen[idx[0][~ok], idx[1][~ok]] = False
        J[k] = float(np.sum(np.where(seen, w * cosn / d2, 0.0)))
        F[k] = float(np.sum(np.where(seen, w / d2, 0.0)))
    # closure: both halves of the wall, \oint J 2 pi R dl
    dl = np.hypot(np.diff(Rw), np.diff(Zw))
    total = 2.0 * float(np.sum(0.5 * (J[1:] * Rw[1:] + J[:-1] * Rw[:-1]) * dl)) * 2.0 * np.pi
    y_n = y_th + y_b
    return {"theta_deg": np.degrees(np.arctan2(Zw, Rw - R0)) % 360.0, "R": Rw, "Z": Zw,
            "J": J, "phi": F, "rho": rho, "S": S, "J_avg": y_n / first_wall_area_m2(plasma, gap_over_a),
            "closure": total / y_n if y_n > 0.0 else float("nan")}
