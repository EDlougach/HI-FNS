"""Resolve Stage 2 profile-case equilibrium inputs using BeamPlasma."""

from pathlib import Path

import numpy as np

STAGE2_PROVIDERS = {"geqdsk", "force_balance_1d", "current_fit_1d", "prescribed_current_2d"}


def _inputs(value, required, optional=()):
    if not isinstance(value, dict):
        raise ValueError("Expected an equilibrium_input object")
    missing = required - value.keys()
    extra = value.keys() - required - set(optional)
    if missing or extra:
        raise ValueError(f"Missing fields: {sorted(missing)}. Unknown fields: {sorted(extra)}")


def _number_array(value, name):
    def is_numeric(item):
        if isinstance(item, list):
            return bool(item) and all(is_numeric(part) for part in item)
        return type(item) in (float, int)

    if not is_numeric(value):
        raise ValueError(f"{name} must contain numeric JSON samples")
    array = np.asarray(value, dtype=float)
    if not np.isfinite(array).all():
        raise ValueError(f"{name} must contain finite values")
    return array


def _boundary(plasma, lcfs):
    from beamplasma import MillerBoundary
    from beamplasma.grid import PolygonBoundary

    if lcfs is None:
        return MillerBoundary(plasma.major_radius, plasma.minor_radius, plasma.elongation,
                              plasma.triangularity)
    _inputs(lcfs, {"r_m", "z_m"})
    r, z = (_number_array(lcfs[key], f"lcfs.{key}") for key in ("r_m", "z_m"))
    if r.ndim != 1 or z.shape != r.shape:
        raise ValueError("LCFS R and Z must be aligned 1D arrays")
    return PolygonBoundary(r, z)


def resolve_equilibrium(provider, inputs, plasma, base_dir):
    """Return a resolved provider and JSON-compatible diagnostics."""
    from beamplasma import (GEQDSKEquilibrium, current_fit_equilibrium,
                            force_balance_equilibrium, prescribed_current_equilibrium)

    if provider == "geqdsk":
        _inputs(inputs, {"path", "flux_scale"})
        name = inputs["path"]
        if not isinstance(name, str) or not name.strip():
            raise ValueError("G-EQDSK path must be a nonempty string")
        path = Path(name)
        if not path.is_absolute():
            if base_dir is None:
                raise ValueError("Relative G-EQDSK path requires a case base directory")
            path = Path(base_dir) / path
        eq = GEQDSKEquilibrium.from_file(path, flux_scale=float(_number_array(inputs["flux_scale"], "flux_scale")))
        diagnostics = {
            "source": "imported_geqdsk", "path": str(path.resolve()), "flux_scale": inputs["flux_scale"],
            "signed_current_A": eq.plasma_current_A, "force_balance_enforced": False,
            "axis_flux_Wb_per_rad": eq.psi_axis, "edge_flux_Wb_per_rad": eq.psi_edge,
            "axis_relative_flux_residual": eq.axis_flux_residual,
            "lcfs_max_relative_flux_residual": eq.edge_max_residual,
            "lcfs_rms_relative_flux_residual": eq.edge_rms_residual,
        }
    else:
        current = plasma.plasma_current * plasma.ip_sign
        if provider in ("force_balance_1d", "current_fit_1d"):
            fit = provider == "current_fit_1d"
            fields = ({"shell_edges", "target_j_phi_A_m2", "edge_f_T_m"} if fit else {"f_T_m"})
            required = {"psi_n", "pressure_Pa"} | fields
            _inputs(inputs, required, {"grid_size", "max_iterations", "tolerance", "lcfs"})
            boundary = _boundary(plasma, inputs.get("lcfs"))
            arrays = {key: _number_array(inputs[key], key) for key in required}
            options = {key: inputs[key] for key in ("grid_size", "max_iterations", "tolerance") if key in inputs}
            if fit:
                arrays["edge_f_T_m"] = float(arrays["edge_f_T_m"])
            solver = current_fit_equilibrium if fit else force_balance_equilibrium
            eq = solver(boundary, seed_current_A=current, **arrays, **options)
        else:
            _inputs(inputs, {"r_m", "z_m", "j_phi_A_m2", "normalization"},
                    {"pressure_Pa", "grid_size", "lcfs"})
            boundary = _boundary(plasma, inputs.get("lcfs"))
            r, z, j = (_number_array(inputs[key], key) for key in ("r_m", "z_m", "j_phi_A_m2"))
            pressure = _number_array(inputs["pressure_Pa"], "pressure_Pa") if "pressure_Pa" in inputs else None
            normalization = inputs["normalization"]
            eq = prescribed_current_equilibrium(
                boundary, r, z, j, f_T_m=plasma.bt_sign * plasma.toroidal_field * plasma.major_radius,
                normalization=normalization, target_current_A=current if normalization == "match_total" else None,
                grid_size=inputs.get("grid_size", 129), pressure_Pa=pressure,
            )
        diagnostics = dict(eq.diagnostics)
        diagnostics["boundary_source"] = "polygon" if inputs.get("lcfs") is not None else "miller"
    return eq, {**diagnostics, "axis_m": list(eq.axis), "lcfs_bounds_m": list(eq.boundary.bounds),
                "f_axis_T_m": float(eq.f_at_normalized_flux(0.0)),
                "f_edge_T_m": float(eq.f_at_normalized_flux(1.0))}
