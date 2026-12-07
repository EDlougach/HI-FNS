"""Portable beam profiles and one fixed-boundary equilibrium feedback step."""

from collections import Counter
import json
from pathlib import Path

import numpy as np
from beamplasma import MillerBoundary, current_fit_equilibrium
from hotjass import physics

from operating_point_model import operating_point_model
from scientific_results_export import atomic_output


SCHEMA = "hi-fns.beam-profiles"
VERSION = 1
CURRENT_FRAME = "positive_counterclockwise_viewed_from_above"
PRESSURE = ("p_parallel_Pa", "p_perpendicular_Pa")
CURRENT = ("j_fast_A_m2", "j_nb_A_m2")
ARRAYS = ("rho_volume_edges", "psi_n_edges", "volume_m3", "area_m2", *PRESSURE, *CURRENT, "shielding")
FIT_KEYS = ("psi_n", "pressure_Pa", "shell_edges", "target_j_phi_A_m2", "edge_f_T_m", "seed_current_A")
GC_METHOD_LABELS = {"direct_gc": "Direct GC", "hybrid_gc": "Hybrid GC"}


def _vector(values, length, label):
    values = np.asarray(values, dtype=float)
    if values.shape != (length,) or not np.isfinite(values).all():
        raise ValueError(f"{label} needs {length} finite samples.")
    return values


def _edges(values, label, maximum=4097):
    edges = np.asarray(values, dtype=float)
    if (edges.ndim != 1 or not 2 <= len(edges) <= maximum or edges[0] != 0
            or edges[-1] != 1 or not np.isfinite(edges).all() or np.any(np.diff(edges) <= 0)):
        raise ValueError(f"{label} must increase from 0 to 1.")
    return edges


def _gc_provenance(info):
    if not isinstance(info, dict) or info.get("method") not in tuple(GC_METHOD_LABELS):
        raise ValueError("Invalid GC tracking method.")
    method = info["method"]
    values = info.get("settings")
    if not isinstance(values, dict):
        raise ValueError("Missing GC tracking settings.")
    settings = {}
    for key in ("beamplasma_version", "radial_lookup"):
        if not isinstance(values.get(key), str) or not values[key]:
            raise ValueError(f"Missing GC setting {key}.")
        settings[key] = values[key]
    for key in ("rtol", "atol", "max_step_scale", "birth_step_m", "max_energy_change_fraction"):
        value = values.get(key)
        if value is None and (key == "birth_step_m" or (key == "max_energy_change_fraction" and method == "direct_gc")):
            continue
        if type(value) not in (int, float) or not np.isfinite(value) or value <= 0:
            raise ValueError(f"Invalid GC setting {key}.")
        settings[key] = value
    if settings["max_step_scale"] > 1 or settings.get("max_energy_change_fraction", 1) > 1:
        raise ValueError("GC step scales and energy fractions must be at most 1.")
    for key in ("ray_count", "max_cycles_per_block"):
        value = values.get(key)
        if value is None and (key == "ray_count" or method == "direct_gc"):
            continue
        if type(value) is not int or value < 1:
            raise ValueError(f"Invalid GC setting {key}.")
        settings[key] = value
    tracking = dict(method=method, settings=settings)
    if method == "hybrid_gc":
        for key in ("averaged_markers", "averaged_cycles"):
            count = info.get(key)
            if type(count) is not int or count < 0:
                raise ValueError(f"Invalid Hybrid GC count {key}.")
            tracking[key] = count
        reasons = info.get("fallback_reasons")
        if not isinstance(reasons, dict) or any(
                not isinstance(key, str) or not key or type(count) is not int or count < 1
                for key, count in reasons.items()):
            raise ValueError("Invalid Hybrid GC fallback counts.")
        tracking["fallback_reasons"] = dict(reasons)
    return tracking


def _validated_profiles(raw):
    if not isinstance(raw, dict):
        raise ValueError("Beam profiles must be a JSON object.")
    meta = raw.get("source")
    if (not isinstance(meta, dict) or meta.get("kind") not in ("operating_point", "gc", "fixed_surface")
            or any(not isinstance(meta.get(key), str) for key in ("device", "equilibrium"))
            or meta.get("current_frame") != CURRENT_FRAME):
        raise ValueError("Missing or unsupported beam profile provenance.")
    ip, bt = _vector([meta.get("ip_A"), meta.get("bt_T")], 2, "Source field and current")
    axis = _vector(meta.get("axis_m"), 2, "Source axis")
    if ip == 0 or bt == 0:
        raise ValueError("Source field and current must be nonzero.")
    source = dict(kind=meta["kind"], device=meta["device"], equilibrium=meta["equilibrium"],
                  current_frame=CURRENT_FRAME, ip_A=float(ip), bt_T=float(bt), axis_m=axis.tolist())
    if source["kind"] == "gc":
        if "horizon_s" in meta:
            if "horizon_fraction" in meta:
                raise ValueError("Specify only one GC horizon.")
            horizon = _vector([meta["horizon_s"]], 1, "GC horizon")[0]
            if horizon <= 0:
                raise ValueError("GC horizon in seconds must be positive.")
            source["horizon_s"] = float(horizon)
        else:
            horizon = _vector([meta.get("horizon_fraction")], 1, "GC horizon")[0]
            if not 0 < horizon <= 1:
                raise ValueError("GC horizon fraction must be in (0, 1].")
            source["horizon_fraction"] = float(horizon)
        if "tracking" in meta:
            source["tracking"] = _gc_provenance(meta["tracking"])
    rho = _edges(raw.get("rho_volume_edges"), "Volume-radius edges")
    psi = _vector(raw.get("psi_n_edges"), len(rho), "Normalized-flux edges")
    _edges(psi, "Normalized-flux edges")
    arrays = {key: _vector(raw.get(key), len(rho) - 1, key) for key in ARRAYS[2:]}
    if any(np.any(arrays[key] <= 0) for key in ("volume_m3", "area_m2")):
        raise ValueError("Shell volumes and poloidal areas must be positive.")
    if any(np.any(arrays[key] < 0) for key in PRESSURE) or np.any(
            (arrays["shielding"] < 0) | (arrays["shielding"] > 1)):
        raise ValueError("Pressures must be nonnegative and shielding must be in [0, 1].")
    return dict(source=source, rho_volume_edges=rho, psi_n_edges=psi, **arrays)


def preparation_settings(smoothing, relaxation):
    smoothing, relaxation = float(smoothing), float(relaxation)
    if not (0 <= smoothing <= 1 and 0 <= relaxation <= 1):
        raise ValueError("Smoothing and relaxation must be between 0 and 1.")
    return smoothing, relaxation


def fit_request(request):
    """Validate the bounded solver input used when replaying an accepted run."""
    if not isinstance(request, dict) or set(request) != set(FIT_KEYS):
        raise ValueError("Invalid beam feedback fit input.")
    psi = _edges(request["psi_n"], "Pressure grid", maximum=129)
    shells = _edges(request["shell_edges"], "Current shell edges", maximum=129)
    p = _vector(request["pressure_Pa"], len(psi), "Pressure")
    j = _vector(request["target_j_phi_A_m2"], len(shells) - 1, "Toroidal current")
    edge_f, seed = _vector([request["edge_f_T_m"], request["seed_current_A"]], 2, "Field and current")
    if np.any(p < 0) or edge_f == 0 or seed == 0:
        raise ValueError("Fit needs nonnegative pressure and nonzero field and current.")
    return dict(psi_n=psi.tolist(), pressure_Pa=p.tolist(), shell_edges=shells.tolist(),
                target_j_phi_A_m2=j.tolist(), edge_f_T_m=float(edge_f), seed_current_A=float(seed))


def save_profiles(path, raw, preview=None):
    raw = _validated_profiles(raw)
    export = dict(schema=SCHEMA, version=VERSION,
                  units=dict(pressure="Pa", current_density="A/m²", volume="m³", poloidal_area="m²"),
                  raw={key: value.tolist() if key != "source" else value for key, value in raw.items()})
    if preview is not None:
        export["prepared"] = {
            "target": preview["target"],
            "smoothing_psi_n": preview["smoothing"],
            "relaxation": preview["relaxation"],
            "shell_volume_m3": preview["volume_m3"].tolist(),
            "shell_area_m2": preview["area_m2"].tolist(),
            "thermal_Pa": preview["thermal_Pa"].tolist(),
            "total_Pa": preview["total_Pa"].tolist(),
            "bootstrap_A_m2": preview["bootstrap_A_m2"].tolist(),
            "inductive_A_m2": preview["inductive_A_m2"],
            **{key: values.tolist() for key, values in preview["profiles"].items()},
            "fit": preview["fit"],
        }
    with atomic_output(path) as output:
        output.write((json.dumps(export, indent=2, allow_nan=False, ensure_ascii=False) + "\n").encode("utf-8"))


def load_profiles(path):
    record = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(record, dict) or record.get("schema") != SCHEMA or record.get("version") != VERSION:
        raise ValueError("Unsupported HI-FNS beam profile file.")
    raw = _validated_profiles(record.get("raw"))
    prepared = record.get("prepared")
    settings = None
    if prepared is not None:
        if not isinstance(prepared, dict):
            raise ValueError("Invalid saved preparation settings.")
        settings = preparation_settings(prepared.get("smoothing_psi_n"), prepared.get("relaxation"))
    return raw, settings


def source_metadata(result, kind):
    plasma = result.model.plasma
    return dict(kind=kind, device=result.device, equilibrium=result.equilibrium_name,
                axis_m=list(result.model.equilibrium.axis), current_frame=CURRENT_FRAME,
                ip_A=float(plasma.ip_sign * plasma.plasma_current),
                bt_T=float(plasma.bt_sign * plasma.toroidal_field))


def _rho_grid(model, rho=None, psi=None):
    if psi is None:
        trace = model.trace.edges
        psi = np.interp(rho, model.volume_radius(trace), trace)**2
    else:
        rho = model.volume_radius(np.sqrt(psi))
    volume = model.plasma_volume() * rho**2
    area = model.current_surfaces.enclosed_poloidal_area(rho)
    return dict(rho_volume_edges=rho, psi_n_edges=psi, volume_m3=np.diff(volume), area_m2=np.diff(area))


def _shell_average(profile_rho, values, rho, measure):
    # Integrate the sampled profile over small radial intervals with the
    # measure appropriate to the target quantity.
    samples = rho[:-1, None] + np.diff(rho)[:, None] * np.linspace(0, 1, 17)
    weights = np.diff(measure(samples), axis=1)
    centres = (samples[:, 1:] + samples[:, :-1]) / 2
    return np.sum(np.interp(centres, profile_rho, values) * weights, axis=1) / weights.sum(axis=1)


def operating_point_profiles(result, moments, current):
    if current is None:
        raise ValueError("The operating point has no current-drive profiles.")
    model = result.model
    rho = np.linspace(0, 1, 41)
    geometry = _rho_grid(model, rho=rho)
    volume = lambda x: model.plasma_volume() * x**2
    area = model.current_surfaces.enclosed_poloidal_area
    grid = moments.grids.get("deposition_rho")
    if not any(beam.power_MW > 0 for beam in model.beams):
        pressures = {key: np.zeros(len(rho) - 1) for key in PRESSURE}
    elif grid is None:
        raise ValueError("The operating point has no reconstructed radial fast-ion moments.")
    else:
        centres = grid.coordinates[0].values
        pressures = {}
        for key, quantity in zip(PRESSURE, ("pressure_parallel", "pressure_perpendicular")):
            values = moments.quantities[f"reconstructed.total.profile.{quantity}"].values
            if values is None:
                raise ValueError("The operating point has no reconstructed fast-ion pressure.")
            pressures[key] = _shell_average(centres, values, rho, volume)
    j_fast = np.sum(current.j_fast_per_beam, axis=0) if len(current.j_fast_per_beam) else np.zeros(len(current.rho))
    raw = dict(source=source_metadata(result, "operating_point"), **geometry, **pressures,
               j_fast_A_m2=model.plasma.ip_sign * _shell_average(current.rho, j_fast, rho, area),
               j_nb_A_m2=model.plasma.ip_sign * _shell_average(current.rho, current.j_nb, rho, area),
               shielding=_shell_average(current.rho, current.shielding, rho, area))
    return _validated_profiles(raw)


def tracked_profiles(result, data, current):
    if current is None:
        raise ValueError("The Track operating point has no shielding profile.")
    if not data:
        raise ValueError("The completed Track run has no beam profiles.")
    first = data[0]
    rho = np.asarray(first["radial_edges"])
    horizon_fraction, horizon_s = (first.get(key) for key in ("drift_horizon_fraction", "drift_horizon_s"))
    horizon = horizon_fraction if horizon_fraction is not None else horizon_s
    if horizon is not None and horizon <= 0:
        raise ValueError("A GC run needs a nonzero horizon for profile export.")
    if any("radial_j_phi" not in row or "radial_moments" not in row for row in data):
        raise ValueError("Rerun Track with the updated BeamPlasma worker to export its profiles.")
    if any((row.get("drift_horizon_fraction"), row.get("drift_horizon_s")) != (horizon_fraction, horizon_s)
           or not np.array_equal(row["radial_edges"], rho) for row in data):
        raise ValueError("Track beamlines have mismatched radial grids or tracking settings.")
    density, parallel, perpendicular = sum(row["radial_moments"] for row in data)
    if not np.any(density > 0):
        raise ValueError("The completed Track run has no tracked residence to export.")
    geometry = _rho_grid(result.model, rho=rho)
    if any(not np.allclose(geometry["volume_m3"], row["shell_volume"], rtol=1e-10, atol=0)
           for row in data):
        raise ValueError("Track shell volumes differ from the source equilibrium.")
    j_fast = sum(row["radial_j_phi"] for row in data)
    shielding = np.interp((rho[:-1] + rho[1:]) / 2, current.rho, current.shielding)
    source = source_metadata(result, "fixed_surface" if horizon is None else "gc")
    if horizon is not None:
        if horizon_fraction is not None:
            source["horizon_fraction"] = horizon_fraction
        if horizon_s is not None:
            source["horizon_s"] = horizon_s
        tracked = [row.get("gc_tracking") for row in data]
        if any(info is not None for info in tracked):
            provenance = [_gc_provenance(info) for info in tracked]
            method, settings = (provenance[0][key] for key in ("method", "settings"))
            if any(info["method"] != method or info["settings"] != settings for info in provenance):
                raise ValueError("Track beamlines have mismatched GC methods or numerical settings.")
            totals = dict(method=method, settings=settings)
            if method == "hybrid_gc":
                reasons = Counter()
                for info in provenance:
                    reasons.update(info["fallback_reasons"])
                totals.update(averaged_markers=sum(info["averaged_markers"] for info in provenance),
                              averaged_cycles=sum(info["averaged_cycles"] for info in provenance),
                              fallback_reasons=dict(reasons))
            source["tracking"] = totals
    return _validated_profiles(dict(source=source, **geometry, p_parallel_Pa=parallel, p_perpendicular_Pa=perpendicular,
                                    j_fast_A_m2=j_fast, j_nb_A_m2=j_fast * shielding, shielding=shielding))


def _remap(raw, geometry, key, measure):
    # Transfer the cumulative extensive quantity in normalized flux. The
    # receiving shell's own measure sets its resulting density.
    cumulative = np.r_[0, np.cumsum(raw[key] * raw[measure])]
    return np.diff(np.interp(geometry["psi_n_edges"], raw["psi_n_edges"], cumulative)) / geometry[measure]


def _smooth(values, centres, measure, sigma):
    if sigma == 0:
        return values
    with np.errstate(over="ignore"):
        scaled = (centres[:, None] - centres) / sigma
        weights = np.exp(-0.5 * scaled**2) * measure[:, None]
    weights /= weights.sum(axis=0)
    return weights @ (values * measure) / measure


def prepare_profiles(raw, baseline, result, current, smoothing, relaxation):
    smoothing, relaxation = preparation_settings(smoothing, relaxation)
    model, op = result.model, result.op
    target = source_metadata(result, "operating_point")
    if any(np.sign(raw["source"][key]) != np.sign(target[key]) for key in ("ip_A", "bt_T")):
        raise ValueError("The beam profiles and active equilibrium have different Ip or Bt directions.")
    edges = np.linspace(0, 1, 13)
    centres = (edges[:-1] + edges[1:]) / 2
    geometry = _rho_grid(model, psi=edges)
    profiles = {}
    for key in (*PRESSURE, *CURRENT):
        measure = "volume_m3" if key in PRESSURE else "area_m2"
        proposal = _smooth(_remap(raw, geometry, key, measure), centres, geometry[measure], smoothing)
        profiles[key] = (1 - relaxation) * _remap(baseline, geometry, key, measure) + relaxation * proposal

    rho = geometry["rho_volume_edges"]
    if len(op.rho_profile):
        thermal = _shell_average(
            op.rho_profile,
            np.asarray(op.ne_profile_m3) * op.Te_profile_keV + np.asarray(op.n_fuel_profile_m3) * op.Ti_profile_keV,
            rho, lambda x: model.plasma_volume() * x**2,
        )
    else:
        thermal = np.full_like(centres, op.ne0_m3 * op.Te_keV + op.n_thermal_m3 * op.Ti_keV)
    thermal *= 1e3 * physics.E_CHARGE
    scalar = (profiles[PRESSURE[0]] + 2 * profiles[PRESSURE[1]]) / 3
    total_p = thermal + scalar
    area_weights = geometry["area_m2"]
    bootstrap = model.plasma.ip_sign * _shell_average(
        current.rho, current.j_bs, rho, model.current_surfaces.enclosed_poloidal_area)
    # Match the operating point's bootstrap integral, which uses a finer edge grid.
    bootstrap += (model.plasma.ip_sign * current.I_bs_A - bootstrap @ area_weights) / area_weights.sum()
    requested = result.beam_feedback_fit["seed_current_A"] if result.beam_feedback_fit else target["ip_A"]
    inductive = (requested - (profiles["j_nb_A_m2"] + bootstrap) @ area_weights) / area_weights.sum()
    total_j = profiles["j_nb_A_m2"] + bootstrap + inductive
    equilibrium = model.equilibrium
    edge_f = (float(equilibrium.f_at_normalized_flux(1)) if hasattr(equilibrium, "f_at_normalized_flux")
              else target["bt_T"] * model.plasma.major_radius)
    fit = fit_request(dict(psi_n=np.r_[0, centres, 1], pressure_Pa=np.r_[total_p[0], total_p, total_p[-1]],
                           shell_edges=edges, target_j_phi_A_m2=total_j,
                           edge_f_T_m=edge_f, seed_current_A=requested))
    return dict(target=target, smoothing=smoothing, relaxation=relaxation, profiles=profiles,
                fit=fit, thermal_Pa=thermal, total_Pa=total_p, bootstrap_A_m2=bootstrap,
                inductive_A_m2=inductive, **geometry)


def solve_feedback_model(model, request):
    p = model.plasma
    boundary = MillerBoundary(p.major_radius, p.minor_radius, p.elongation, p.triangularity)
    # A finite R–Z grid moves whole cells across the fit shell edges during
    # iteration. Use a relative flux tolerance suited to that discretization.
    equilibrium = current_fit_equilibrium(boundary, tolerance=1e-3, **request)
    return operating_point_model(model, "current_fit_1d", equilibrium=equilibrium)
