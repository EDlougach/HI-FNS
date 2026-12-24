"""Optional steady momentum transport on a prescribed thermal background."""

from dataclasses import dataclass, fields
import math

import numpy as np


@dataclass(frozen=True)
class BalanceExtensions:
    chi_edge_over_core: float = 1.0
    pinch_multiplier: float = 0.0
    pinch_peak_rho: float = 0.85
    particle_convection: bool = False
    recycling: float = 0.0
    gas_depth_m: float = 0.014
    return_depth_m: float = 0.014
    pellet_fraction: float = 0.0
    layer_fraction: float = 0.0
    layer_depth_m: float = 0.03
    slip_length_m: float = 0.0
    cx_braking_Nm: float = 0.0
    cx_edge_rate_s: float = 0.0
    cx_depth_m: float = 0.03

    def __post_init__(self):
        if type(self.particle_convection) is not bool:
            raise ValueError("Particle convection must be on or off.")
        for field in fields(self):
            if field.name == "particle_convection":
                continue
            value = getattr(self, field.name)
            if type(value) not in (float, int) or not math.isfinite(value):
                raise ValueError(f"{field.name} must be a finite number.")
            if field.name != "cx_braking_Nm" and value < 0:
                raise ValueError(f"{field.name} must be nonnegative.")
        if min(self.chi_edge_over_core, self.gas_depth_m, self.return_depth_m,
               self.layer_depth_m, self.cx_depth_m) <= 0:
            raise ValueError("The edge/core diffusivity ratio and all penetration depths must be positive.")
        if not .25 < self.pinch_peak_rho < .95:
            raise ValueError("Pinch peak radius must lie strictly between 0.25 and 0.95.")
        if self.recycling >= 1:
            raise ValueError("Recycling must be below 1.")
        if max(self.pellet_fraction, self.layer_fraction) > 1:
            raise ValueError("Pellet and layer fractions must be between 0 and 1.")
        if self.cx_braking_Nm and self.cx_edge_rate_s:
            raise ValueError("Choose one thermal CX law. Set either the torque or the drag rate to zero.")
        if not self.particle_convection and (self.recycling or self.layer_fraction or self.pellet_fraction):
            raise ValueError("Recycling, pellets and distributed exhaust require particle convection.")

    @property
    def active(self):
        return self.chi_edge_over_core != 1 or any((
            self.pinch_multiplier, self.particle_convection, self.slip_length_m,
            self.cx_braking_Nm, self.cx_edge_rate_s,
        ))


@dataclass(frozen=True)
class BalanceInputs:
    """Geometry and external sources, independent of the transport closure."""
    major_radius_m: float
    minor_radius_m: float
    ion_mass_kg: float
    particle_time_s: float | None = None
    beam_births_s: np.ndarray | None = None
    edge_mass_density_kg_m3: float | None = None
    enclosed_cx_Nm: np.ndarray | None = None

    def __post_init__(self):
        for value in (self.major_radius_m, self.minor_radius_m, self.ion_mass_kg):
            if not math.isfinite(value) or value <= 0:
                raise ValueError("Rotation requires positive finite radii and ion mass.")
        for value in (self.particle_time_s, self.edge_mass_density_kg_m3):
            if value is not None and (not math.isfinite(value) or value <= 0):
                raise ValueError("Supplied particle time and edge density must be positive and finite.")


def _shape(weights, exponent):
    # Shift before exponentiating so even a very narrow layer integrates to one.
    raw = weights * np.exp(exponent - np.max(exponent))
    return raw / raw.sum()


def particle_flow(settings, inputs, volume, density, depth, rho):
    """Return net face current, shell exits and integrated particle rates."""
    inventory = density * volume / inputs.ion_mass_kg
    if inputs.particle_time_s is None:
        raise ValueError("Particle convection needs a net particle confinement time.")
    beam = np.asarray(inputs.beam_births_s, dtype=float)
    if beam.shape != volume.shape or not np.isfinite(beam).all() or np.any(beam < 0):
        raise ValueError("Supply a nonnegative finite beam particle rate per shell.")
    fresh = inventory.sum() / inputs.particle_time_s
    external = fresh - beam.sum()
    if external < -1e-12 * fresh:
        raise ValueError("Beam supply exceeds net exhaust. Reduce the particle confinement multiplier "
                         "or turn off particle convection.")
    external = max(external, 0.)
    gross = fresh / (1 - settings.recycling)
    gas = external * (1 - settings.pellet_fraction) * _shape(volume, -depth / settings.gas_depth_m)
    pellets = external * settings.pellet_fraction * _shape(volume, -0.5 * ((rho - .971) / .012)**2)
    recycled = gross * settings.recycling * _shape(volume, -depth / settings.return_depth_m)
    exits = gross * settings.layer_fraction * _shape(inventory, -depth / settings.layer_depth_m)
    current = np.cumsum(beam + gas + pellets + recycled - exits)
    boundary = gross * (1 - settings.layer_fraction)
    if abs(current[-1] - boundary) > 1e-10 * gross:
        raise ArithmeticError("Thermal particle sources and exhaust do not balance.")
    current[-1] = boundary
    rates = dict(net_particle_time_s=inputs.particle_time_s,
                 gross_particle_time_s=inputs.particle_time_s * (1 - settings.recycling),
                 fresh_s=fresh, beam_s=beam.sum(), gas_s=gas.sum(), pellet_s=pellets.sum(),
                 recycled_s=recycled.sum(), gross_s=gross, layer_s=exits.sum(), boundary_s=boundary)
    return current, exits, rates


class BalanceTerms:
    """Precompute the coefficients that do not change during the χ inversion."""

    def __init__(self, geometry, grid, density, settings, inputs):
        volume = np.asarray(geometry["shell_volume_m3"])
        lever = np.asarray(geometry["shell_mean_R2_m2"])
        area_metric = np.asarray(geometry["face_advection_geometry_m4"])[1:]
        x = np.cumsum(volume) / volume.sum()
        x[-1] = 1.
        rho = np.sqrt(x)
        centre_rho = np.sqrt((np.r_[0., x[:-1]] + x) / 2)
        depth = inputs.minor_radius_m * (1 - centre_rho)
        ratio = settings.chi_edge_over_core
        self.shape = 2 * ((1 - x) + ratio * x) / (1 + ratio)
        self.core_shape = 2 / (1 + ratio)
        self.diffusion = grid.operator(density).left * self.shape
        face_density = np.interp(grid.edges[1:], grid.centres, density)
        pinch_number = np.interp(rho, [0., .25, settings.pinch_peak_rho, .95, 1.], [0., 1., 5., 0., 0.])
        self.velocity = -settings.pinch_multiplier * pinch_number * self.shape / inputs.major_radius_m
        self.pinch = area_metric * face_density * self.velocity
        self.slip = 0.
        if settings.slip_length_m:
            edge_density = inputs.edge_mass_density_kg_m3 or density[-1]
            self.slip = edge_density * area_metric[-1] * self.shape[-1] / settings.slip_length_m

        self.rates = {}
        self.current = np.zeros_like(volume)
        self.exits = np.zeros_like(volume)
        if settings.particle_convection:
            self.current, loss, self.rates = particle_flow(
                settings, inputs, volume, density, depth, centre_rho)
            self.exits = inputs.ion_mass_kg * lever * loss
        self.advection = inputs.ion_mass_kg * np.interp(grid.edges[1:], grid.centres, lever) * self.current

        if inputs.enclosed_cx_Nm is not None:
            if settings.cx_braking_Nm or settings.cx_edge_rate_s:
                raise ValueError("A supplied CX profile replaces both desktop thermal CX laws.")
            cx = np.asarray(inputs.enclosed_cx_Nm, dtype=float)
            if cx.shape != grid.edges.shape or cx[0] != 0 or not np.isfinite(cx).all():
                raise ValueError("Supply finite enclosed CX torque on every face, starting at zero.")
            self.cx = np.diff(cx)
        else:
            self.cx = settings.cx_braking_Nm * _shape(volume * density, -depth / settings.cx_depth_m)
        self.drag = grid.inertia(density) * settings.cx_edge_rate_s * np.exp(-depth / settings.cx_depth_m)
