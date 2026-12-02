"""Steady-state H/D/T bookkeeping for a solved ScientificResult.

The beam ledger uses particle-loss fractions and leaves the solver's power
ledger intact. Reaction powers and neutron rates follow the hotjass v0.9.0
channel conventions. This diagnostic requires no solver or GUI imports.
"""

from dataclasses import dataclass, replace
from math import fsum, isfinite, ulp
from types import MappingProxyType
from typing import Mapping

from scientific_results import BeamComponent, Quantity, ScientificResult


FUEL = ("H", "D", "T")
ATOMS_PER_SECOND = "nuclei s^-1"
REACTIONS_PER_SECOND = "reactions s^-1"
THROUGHPUT = "Pa m^3 s^-1"
# Exact SI constants. Reaction energies use the hotjass definitions.
_E_CHARGE = 1.602176634e-19
_K_B = 1.380649e-23
_Q_DT = 17.6e6 * _E_CHARGE
_Q_DD_N = 3.269e6 * _E_CHARGE
_Q_DD_P = 4.033e6 * _E_CHARGE
_CHANNELS = ("thermal", "beam_target", "beam_beam")
_STAGES = (
    "injected", "captured", "shine_through", "prompt_loss", "post_prompt",
    "cx_loss", "confined_birth", "delayed_loss", "surviving_supply",
)


@dataclass(frozen=True)
class ParticleBalanceSettings:
    confinement_multiplier: float = 2.0
    gas_temperature_K: float = 273.15

    def __post_init__(self):
        if not isfinite(self.confinement_multiplier) or not 0.01 <= self.confinement_multiplier <= 1000:
            raise ValueError("Particle confinement multiplier must be finite and between 0.01 and 1000.")
        if not isfinite(self.gas_temperature_K) or self.gas_temperature_K <= 0:
            raise ValueError("Gas-equivalent temperature must be finite and positive.")


@dataclass(frozen=True)
class ParticleBalanceResult:
    snapshot: ScientificResult
    settings: ParticleBalanceSettings
    confinement_time: Quantity
    components: Mapping[str, Mapping[str, Quantity]]
    beamlines: Mapping[str, Mapping[str, Quantity]]
    reactions: Mapping[str, Mapping[str, Quantity]]
    species: Mapping[str, Mapping[str, Quantity]]


def _missing(key, unit, source, status, reason, applicability="not_assessed", applicability_reason=None):
    return Quantity(key, unit, None, source, "unavailable", availability=status, reason=reason,
                    applicability=applicability, applicability_reason=applicability_reason)


def _read(result, key, unit, *, index=None, array=False):
    """Read a scalar or one indexed sample with the native availability metadata."""
    q = result.quantities.get(key)
    if q is None:
        status = "infeasible" if result.feasible is False else "not_computed"
        reason = result.infeasible_reason if result.feasible is False else None
        return _missing(key, unit, key, status, reason or "The solved snapshot did not report this quantity.")
    values, status = q.values, q.availability
    if array and values is not None:
        if index is None or index >= len(values):
            values, status = None, "unavailable"
        else:
            values = values[index]
            if q.sample_status is not None:
                status = q.sample_status[index]
            elif values is not None and status == "partial":
                status = "available"
    if values is not None and not isfinite(values):
        values, status = None, "non_finite"
    if values is None or status != "available":
        return _missing(key, unit, q.source, status if status != "available" else "unavailable",
                        q.reason or "No usable sample was reported.", q.applicability, q.applicability_reason)
    return replace(q, unit=unit, values=values, dimensions=(), grid_ids=(), sample_status=None)


def _value(key, unit, value, source):
    return Quantity(key, unit, value, source, "derived")


def _calculate(key, unit, source, operation, *terms, approximate=False):
    flags = [(q.applicability, q.applicability_reason) for q in terms if q.applicability != "not_applicable"]
    applicability, explanation = ("not_assessed", None)
    for flag in ("outside_range", "not_assessed", "within_range"):
        if any(state == flag for state, _ in flags):
            applicability = flag
            explanation = next((why for state, why in flags if state == flag and why), None)
            break
    if terms and not flags:
        applicability = "not_applicable"
    for q in terms:
        if q.values is None:
            return _missing(key, unit, source, q.availability, f"{q.id}: {q.reason}", applicability, explanation)
    try:
        value = operation(*(q.values for q in terms))
    except ValueError as exc:
        return _missing(key, unit, source, "unavailable", str(exc), applicability, explanation)
    except OverflowError:
        value = float("inf")
    if not isfinite(value):
        return _missing(key, unit, source, "non_finite", "The calculation was non-finite.", applicability, explanation)
    provenance = "approximate" if approximate or any(q.provenance == "approximate" for q in terms) else "derived"
    return Quantity(key, unit, value, source, provenance, applicability=applicability,
                    applicability_reason=explanation)


def _positive(value):
    if value <= 0:
        raise ValueError("A positive energy, temperature or confinement time is required.")
    return value


def _nonnegative(value):
    if value < 0:
        raise ValueError("This input must be nonnegative.")
    return value


def _fraction(value):
    if not 0 <= value <= 1:
        raise ValueError("A loss or capture fraction is outside [0, 1].")
    return value


def _subtract(total, part):
    return total - part


def _component(result, part: BeamComponent):
    def read(key, unit):
        return _read(result, f"component.{key}", unit, index=part.source_index, array=True)

    def calc(key, source, operation, *inputs, approximate=False):
        return _calculate(key, ATOMS_PER_SECOND, source, operation, *inputs, approximate=approximate)

    row = {}
    row["injected"] = calc("injected", "Component power / injection energy",
                           lambda p, e: _nonnegative(p) / _positive(e * (1e3 * _E_CHARGE)),
                           read("nbi_injected", "W"), read("injection_energy", "keV"))
    row["captured"] = calc("captured", "Injected × capture fraction", lambda s, f: s * _fraction(f),
                           row["injected"], read("capture_fraction", "1"))
    row["shine_through"] = calc("shine_through", "Injected − captured", _subtract,
                                row["injected"], row["captured"])
    row["prompt_loss"] = calc("prompt_loss", "Captured × prompt loss fraction", lambda s, f: s * _fraction(f),
                               row["captured"], read("prompt_loss_fraction", "1"))
    row["post_prompt"] = calc("post_prompt", "Captured − prompt loss", _subtract,
                              row["captured"], row["prompt_loss"])
    row["cx_loss"] = calc("cx_loss", "Post-prompt × CX particle loss fraction", lambda s, f: s * _fraction(f),
                           row["post_prompt"], read("cx_particle_loss_fraction", "1"))
    row["confined_birth"] = calc("confined_birth", "Post-prompt − CX particle loss", _subtract,
                                 row["post_prompt"], row["cx_loss"])
    delayed = read("delayed_particle_loss_fraction", "1")
    delayed_disabled = result.models.get("delayed_orbit") == "off"
    if delayed.values is None and delayed.availability == "not_applicable" and delayed_disabled:
        delayed = _value(delayed.id, "1", 0.0, "Delayed orbit loss is disabled in the solved model.")
    row["delayed_loss"] = calc("delayed_loss", "Particle-ledger births × solved delayed particle loss fraction",
                                lambda s, f: s * _fraction(f), row["confined_birth"], delayed, approximate=not delayed_disabled)
    row["surviving_supply"] = calc("surviving_supply", "Particle-ledger births − delayed particle loss",
                                    _subtract, row["confined_birth"], row["delayed_loss"])
    return _with_beam_closure(row)


def _with_beam_closure(row):
    row["nbi_closure"] = _calculate(
        "nbi_closure", ATOMS_PER_SECOND, "Injection − shine-through − prompt − CX − delayed − surviving supply",
        lambda injected, *outputs: fsum((injected, *(-v for v in outputs))),
        *(row[key] for key in ("injected", "shine_through", "prompt_loss", "cx_loss",
                                "delayed_loss", "surviving_supply")),
    )
    return row


def _group_components(parts, components):
    return _with_beam_closure({
        key: _calculate(key, ATOMS_PER_SECOND, "Sum of matching energy components",
                        lambda *rates: fsum(rates), *(components[part.id][key] for part in parts))
        for key in _STAGES
    })


def _rate_difference(total, part, uncertainty=0.0):
    """Keep positive differences; admit a negative zero only within round-off."""
    total, part = _nonnegative(total), _nonnegative(part)
    difference = total - part
    if difference < 0:
        if -difference > uncertainty + 8 * max(ulp(total), ulp(part)):
            raise ValueError("Inconsistent channel power and neutron rate give a negative D–D branch.")
        return 0.0
    return difference


def _reactions(result, channel):
    dt_power = _read(result, f"fusion.dt_{channel}_power", "W")
    dd_power = _read(result, f"fusion.dd_{channel}_power", "W")
    neutrons = _read(result, f"neutron.{channel}_rate", "s^-1")
    dt = _calculate("dt", REACTIONS_PER_SECOND, "Channel D–T power / D–T reaction energy",
                    lambda p: _nonnegative(p) / _Q_DT, dt_power)
    dd_n = _calculate("dd_n", REACTIONS_PER_SECOND, "Channel neutron rate − D–T reaction rate",
                      _rate_difference, neutrons, dt)

    def dd_protons(power, n, neutron_total, dt_rate):
        # The subtraction used for the neutron branch also limits the
        # precision of the proton branch inferred from the remaining power.
        uncertainty = 8 * max(ulp(neutron_total), ulp(dt_rate)) * _Q_DD_N
        return _rate_difference(power, n * _Q_DD_N, uncertainty) / _Q_DD_P

    dd_p = _calculate("dd_p", REACTIONS_PER_SECOND, "(Channel D–D power − neutron-branch power) / proton-branch energy",
                      dd_protons, dd_power, dd_n, neutrons, dt)
    if dd_power.applicability == "outside_range" and dd_n.applicability != "outside_range":
        # D–D neutrons inherit the D–D fit flag even though power is not used.
        dd_n = replace(dd_n, applicability=dd_power.applicability, applicability_reason=dd_power.applicability_reason)
    return {"dt": dt, "dd_n": dd_n, "dd_p": dd_p}


def _beam_target_split(dt, beam_by_species, inventories, native_birth_powers):
    """Resolve the projectile only if the solved inputs identify one candidate."""
    if dt.values is None or dt.values == 0:
        return (replace(dt, id="dt_d_on_t"), replace(dt, id="dt_t_on_d"))
    candidates = []
    for projectile, target in (("D", "T"), ("T", "D")):
        rate = beam_by_species[projectile]["injected"].values
        inventory = inventories[target].values
        # These events came from the native fast-ion populations. A native
        # zero birth power rules out the projectile even if it was injected.
        if rate != 0 and inventory != 0 and native_birth_powers[projectile].values != 0:
            candidates.append((projectile, rate is not None and inventory is not None))
    ids = ("dt_d_on_t", "dt_t_on_d")
    source = "D–T beam-target rate and solved projectile and target inventories"
    if len(candidates) == 1 and candidates[0][1]:
        return tuple(replace(dt, id=key, source=source, values=dt.values if projectile == candidates[0][0] else 0.0)
                     for key, projectile in zip(ids, ("D", "T")))
    reason = ("The solved beam-target total does not identify separate D-on-T and T-on-D event rates."
              if candidates else "Nonzero D–T beam-target rate has no identified projectile and target pair.")
    return tuple(_missing(key, REACTIONS_PER_SECOND, source, "unavailable", reason,
                          dt.applicability, dt.applicability_reason) for key in ids)


def _reaction_debits(reactions, isotope):
    def debit(key, *terms):
        return _calculate(key, ATOMS_PER_SECOND, "Channel event rates × reactant counts",
                          lambda *rates: fsum(rate * weight for rate, (_, weight) in zip(rates, terms)),
                          *(q for q, _ in terms))

    thermal, bt, bb = (reactions[channel] for channel in _CHANNELS)
    dt = tuple((channel["dt"], 1) for channel in (thermal, bt, bb)) if isotope != "H" else ()
    dd = tuple((channel[branch], 2) for channel in (thermal, bt, bb) for branch in ("dd_n", "dd_p"))
    total = debit("fusion_consumption", *dt, *(dd if isotope == "D" else ()))
    if isotope == "H":
        return total, debit("fast_fusion_debit"), debit("thermal_fusion_debit")
    fast_dt = bt["dt_d_on_t" if isotope == "D" else "dt_t_on_d"]
    target_dt = bt["dt_t_on_d" if isotope == "D" else "dt_d_on_t"]
    fast_dd = ((bt["dd_n"], 1), (bt["dd_p"], 1), (bb["dd_n"], 2), (bb["dd_p"], 2))
    thermal_dd = ((thermal["dd_n"], 2), (thermal["dd_p"], 2), (bt["dd_n"], 1), (bt["dd_p"], 1))
    fast = debit("fast_fusion_debit", (fast_dt, 1), (bb["dt"], 1), *(fast_dd if isotope == "D" else ()))
    bulk = debit("thermal_fusion_debit", (thermal["dt"], 1), (target_dt, 1),
                 *(thermal_dd if isotope == "D" else ()))
    return total, fast, bulk


def _species_row(isotope, inventory, tau_p, beam_row, reactions, settings):
    row = dict(beam_row, inventory=inventory)

    def rate(key, source, operation, *terms, approximate=False):
        row[key] = _calculate(key, ATOMS_PER_SECOND, source, operation, *terms, approximate=approximate)
        return row[key]

    total, fast, bulk = _reaction_debits(reactions, isotope)
    row.update((q.id, q) for q in (total, fast, bulk))
    survivors = row["surviving_supply"]
    thermalization = rate("thermalization", "Surviving beam supply − fast fusion debit", _subtract, survivors, fast)
    if thermalization.values is not None and thermalization.values < 0:
        row["thermalization"] = replace(thermalization, applicability="outside_range",
                                        applicability_reason="Reported fast burn exceeds estimated surviving supply.")

    exhaust = rate("effective_exhaust", "Inventory / effective particle confinement time",
                   lambda n, t: _nonnegative(n) / _positive(t), inventory, tau_p, approximate=True)
    demand = rate("external_demand", "Effective exhaust + total fusion consumption − surviving supply",
                  lambda l, b, u: fsum((l, b, -u)), exhaust, total, survivors)
    fuel = rate("fuelling", "Positive portion of external demand", lambda x: max(x, 0.0), demand)
    removal = rate("additional_removal", "Negative portion of external demand, as a positive removal rate",
                   lambda x: max(-x, 0.0), demand)
    rate("species_closure", "Surviving supply + fuelling − removal − exhaust − total fusion consumption",
         lambda u, f, r, l, b: fsum((u, f, -r, -l, -b)), survivors, fuel, removal, exhaust, total)
    for label, amount in (("fuelling", fuel), ("removal", removal)):
        molecular = f"{label}_diatomic_molecular_rate"
        row[molecular] = _calculate(molecular, "molecules s^-1", "Two nuclei per diatomic molecule",
                                     lambda n: n / 2, amount)
        suffix = f"{label}_gas_equivalent"
        row[suffix] = _calculate(suffix, THROUGHPUT, "Diatomic ideal-gas equivalent (nuclei/s × k_B × T_gas / 2)",
                                 lambda n: n * (_K_B * settings.gas_temperature_K / 2), amount)
    return MappingProxyType(row)


def calculate_particle_balance(
    result: ScientificResult, settings: ParticleBalanceSettings = ParticleBalanceSettings(),
) -> ParticleBalanceResult:
    """Evaluate the snapshot at fixed inventory, omitting retention of fusion products.

    Flat-profile cases use the same scalar inputs as profiled cases. A scan
    contributes only its solved operating-point snapshot, never interpolated
    points. The gas equivalents do not estimate equipment throughput.
    """
    species_grid = result.grids.get("species")
    axis = species_grid.coordinates[0].values if species_grid is not None else ()
    inventories, native_birth_powers = {}, {}
    for isotope in FUEL:
        index = axis.index(isotope) if isotope in axis else None
        inventory = _read(result, "species.thermal_inventory", "nuclei", index=index, array=True)
        if result.feasible is False:
            inventory = _missing(inventory.id, inventory.unit, inventory.source, "infeasible",
                                 result.infeasible_reason or "The snapshot is infeasible.")
        inventories[isotope] = inventory
        native_birth_powers[isotope] = _read(result, "species.confined_birth", "W", index=index, array=True)

    tau_e = _read(result, "confinement.electron_energy_time", "s")
    tau_p = _calculate("effective_confinement_time", "s", "Multiplier × solved electron energy confinement time",
                       lambda t: _positive(t) * settings.confinement_multiplier, tau_e, approximate=True)
    parts = result.beam_components
    components = {part.id: MappingProxyType(_component(result, part)) for part in parts}
    beamlines = {line.id: MappingProxyType(_group_components(
        tuple(part for part in parts if part.beamline_id == line.id), components)) for line in result.beamlines}
    beam_by_species = {isotope: _group_components(tuple(part for part in parts if part.species == isotope), components)
                       for isotope in FUEL}
    reactions = {channel: _reactions(result, channel) for channel in _CHANNELS}
    bt = reactions["beam_target"]
    split = _beam_target_split(bt["dt"], beam_by_species, inventories, native_birth_powers)
    bt.update((q.id, q) for q in split)
    for row in reactions.values():
        row["dd_triton_production"] = _calculate(
            "dd_triton_production", ATOMS_PER_SECOND, "One triton produced per D–D proton-branch event; retention unspecified",
            lambda p: p, row["dd_p"],
        )
    species = {s: _species_row(s, inventories[s], tau_p, beam_by_species[s], reactions, settings) for s in FUEL}
    return ParticleBalanceResult(result, settings, tau_p, MappingProxyType(components), MappingProxyType(beamlines),
                                 MappingProxyType({channel: MappingProxyType(row) for channel, row in reactions.items()}),
                                 MappingProxyType(species))
