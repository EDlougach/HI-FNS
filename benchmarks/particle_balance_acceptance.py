"""Headless particle balance and comparison with the HOT-JASS Balance view.

Set HOT_JASS_REFERENCE to a reference checkout or use the sibling HOT-Jass_web.
Only the reference diagnostic and its helpers are loaded, without Panel.
"""

from dataclasses import FrozenInstanceError, replace
import ast
from math import fsum, ulp
import os
from pathlib import Path
import subprocess
import sys
import unittest

from benchmarks.nbi_out_acceptance import reference_writer
from benchmarks.preset_scan import MACHINES, ROOT, assignments, desktop_model, load_functions
from hotjass import physics
from hotjass_results import from_hotjass
from particle_balance import ParticleBalanceSettings, calculate_particle_balance
from scientific_results import BeamComponent, Quantity


CHANNELS = ("thermal", "beam_target", "beam_beam")
Q_N = physics.E_DDN_MEV * 1e6 * physics.E_CHARGE
Q_P = physics.E_DDP_MEV * 1e6 * physics.E_CHARGE


def preset(name):
    return desktop_model(ROOT / "hi_fns_app.py", name)


def reaction_fields(event_rates):
    for channel, (dt, dd_n, dd_p) in zip(CHANNELS, event_rates):
        yield Quantity(f"fusion.dt_{channel}_power", "W", dt * physics.E_FUSION_J, "test", "direct")
        yield Quantity(f"fusion.dd_{channel}_power", "W", dd_n * Q_N + dd_p * Q_P, "test", "direct")
        yield Quantity(f"neutron.{channel}_rate", "s^-1", dt + dd_n, "test", "direct")


class ParticleBalanceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        model = preset("TCV")
        cls.science = from_hotjass(model, model.operating_point())

    def fixture(self, event_rates, species=("D", "T"), inventories=(0.0, 1000.0, 1000.0)):
        fields = {q.id: q for q in reaction_fields(event_rates)}
        for key, units, value in (
            ("species.thermal_inventory", "1", inventories),
            ("confinement.electron_energy_time", "s", 1.0),
            ("component.nbi_injected", "W", (200 * 1e3 * physics.E_CHARGE,) * len(species)),
            ("component.injection_energy", "keV", (1.0,) * len(species)),
            ("component.capture_fraction", "1", (1.0,) * len(species)),
            ("component.prompt_loss_fraction", "1", (0.0,) * len(species)),
            ("component.cx_particle_loss_fraction", "1", (0.0,) * len(species)),
            ("component.delayed_particle_loss_fraction", "1", (0.0,) * len(species)),
        ):
            fields[key] = Quantity(key, units, value, "test fixture", "direct")
        components = tuple(BeamComponent(f"component.{i+1}", f"beamline.{i+1}", i, sp, 1)
                           for i, sp in enumerate(species))
        return replace(self.science, quantities=fields, beam_components=components)

    def test_import_needs_no_solver_and_settings_are_frozen(self):
        subprocess.run(
            [sys.executable, "-B", "-S", "-c",
             "from particle_balance import ParticleBalanceSettings; print(ParticleBalanceSettings())"],
            cwd=Path(__file__).absolute().parents[1], check=True, stdout=subprocess.DEVNULL,
        )
        with self.assertRaises(FrozenInstanceError):
            ParticleBalanceSettings().gas_temperature_K = 300
        for settings in (dict(confinement_multiplier=0), dict(confinement_multiplier=1001),
                         dict(confinement_multiplier=float("nan")), dict(gas_temperature_K=0),
                         dict(gas_temperature_K=float("inf"))):
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                ParticleBalanceSettings(**settings)

    def test_all_reaction_channels_and_dd_branches(self):
        cases = ((17.0, 11.0, 23.0), (19.0, 13.0, 29.0), (31.0, 2.0, 5.0))
        result = calculate_particle_balance(self.fixture(cases))
        for channel, (dt, dd_n, dd_p) in zip(CHANNELS, cases):
            with self.subTest(channel=channel):
                for key, expected in (("dt", dt), ("dd_n", dd_n), ("dd_p", dd_p), ("dd_triton_production", dd_p)):
                    self.assertAlmostEqual(result.reactions[channel][key].values, expected)
        d, t = result.species["D"], result.species["T"]
        self.assertAlmostEqual(d["fusion_consumption"].values, 67 + 2 * 83)
        self.assertAlmostEqual(t["fusion_consumption"].values, 67)
        self.assertAlmostEqual(result.species["H"]["fusion_consumption"].values, 0)
        self.assertAlmostEqual(d["effective_exhaust"].values, 500)
        self.assertAlmostEqual(d["external_demand"].values, 533.0)
        self.assertAlmostEqual(t["external_demand"].values, 367.0)
        for sp in (d, t):
            for key in ("fast_fusion_debit", "thermal_fusion_debit", "thermalization"):
                self.assertIsNone(sp[key].values)
                self.assertIn("does not identify", sp[key].reason)
            self.assertAlmostEqual(sp["species_closure"].values, 0.0)

    def test_separate_fast_and_thermal_debits_when_identifiable(self):
        cases = ((17.0, 11.0, 23.0), (19.0, 13.0, 29.0), (0.0, 2.0, 5.0))
        for species, inventories in ((("D", "D"), (0.0, 1000.0, 1000.0)),
                                     (("D", "T"), (0.0, 0.0, 1000.0))):
            with self.subTest(species=species, inventories=inventories):
                result = calculate_particle_balance(self.fixture(cases, species, inventories))
                self.assertAlmostEqual(result.reactions["beam_target"]["dt_d_on_t"].values, 19.0)
                self.assertEqual(result.reactions["beam_target"]["dt_t_on_d"].values, 0.0)
                d, t = result.species["D"], result.species["T"]
                self.assertAlmostEqual(d["fast_fusion_debit"].values, 75.0)
                self.assertAlmostEqual(d["thermal_fusion_debit"].values, 127.0)
                self.assertAlmostEqual(d["fusion_consumption"].values, 202.0)
                self.assertAlmostEqual(t["fast_fusion_debit"].values, 0.0)
                self.assertAlmostEqual(t["thermal_fusion_debit"].values, 36.0)
                self.assertAlmostEqual(d["thermalization"].values, d["surviving_supply"].values - 75.0)

    def test_mixed_injection_with_one_native_birth_population(self):
        point = self.fixture(((0, 0, 0), (19, 0, 0), (0, 0, 0)))
        power = Quantity("species.confined_birth", "W", (0.0, 0.1, 0.0), "test fixture", "derived")
        result = calculate_particle_balance(replace(point, quantities={**point.quantities, power.id: power}))
        self.assertAlmostEqual(result.reactions["beam_target"]["dt_d_on_t"].values, 19.0)
        self.assertEqual(result.reactions["beam_target"]["dt_t_on_d"].values, 0.0)

    def test_zero_thermal_fraction_oversupply_and_gas_equivalent(self):
        point = self.fixture(((0, 0, 0),) * 3, ("H",), (0.0, 1000.0, 0.0))
        for temperature in (273.15, 320.0):
            settings = ParticleBalanceSettings(4.0, temperature)
            result = calculate_particle_balance(point, settings)
            self.assertIs(result.snapshot, point)
            self.assertIs(result.settings, settings)
            self.assertEqual(result.confinement_time.values, 4)
            h, d = (result.species[sp] for sp in ("H", "D"))
            self.assertEqual(h["effective_exhaust"].values, 0)
            self.assertAlmostEqual(h["external_demand"].values, -200)
            self.assertEqual(h["fuelling"].values, 0)
            self.assertAlmostEqual(h["additional_removal"].values, 200)
            self.assertAlmostEqual(h["removal_diatomic_molecular_rate"].values, 100)
            self.assertEqual(d["external_demand"].values, 250)
            self.assertEqual(d["additional_removal"].values, 0)
            self.assertAlmostEqual(h["removal_gas_equivalent"].values / (1.380649e-23 * temperature), 100)
            self.assertAlmostEqual(d["fuelling_gas_equivalent"].values / (1.380649e-23 * temperature), 125)
            self.assertEqual(h["species_closure"].values, 0)
            self.assertEqual(d["species_closure"].values, 0)

    def test_zero_power_and_absent_beams(self):
        rates = ((0, 0, 0),) * 3
        point = self.fixture(rates, ("H",), (1000.0, 0.0, 0.0))
        fields = dict(point.quantities)
        fields["component.nbi_injected"] = replace(fields["component.nbi_injected"], values=(0.0,))
        point = replace(point, quantities=fields)
        for snapshot in (point, self.fixture(rates, (), (1000.0, 0.0, 0.0))):
            result = calculate_particle_balance(snapshot)
            self.assertEqual(result.species["H"]["surviving_supply"].values, 0.0)
            self.assertEqual(result.species["H"]["external_demand"].values, 500.0)
            self.assertEqual(result.species["D"]["external_demand"].values, 0.0)

    def test_roundoff_inconsistent_and_out_of_range_reactions(self):
        point = self.fixture(((64.0, 0, 0),) * 3)
        fields = dict(point.quantities)
        neutrons, dd_power = "neutron.thermal_rate", "fusion.dd_thermal_power"
        fields[neutrons] = replace(fields[neutrons], values=64.0 + 1e-14)
        fields[dd_power] = replace(fields[dd_power], applicability="outside_range", applicability_reason="fit range")
        result = calculate_particle_balance(replace(point, quantities=fields))
        self.assertEqual(result.reactions["thermal"]["dd_p"].values, 0.0)
        self.assertGreater(result.reactions["thermal"]["dd_n"].values, 0.0)
        self.assertEqual(result.reactions["thermal"]["dd_n"].applicability, "outside_range")
        self.assertEqual(result.species["D"]["external_demand"].applicability, "outside_range")
        for value in (62.0, 66.0):
            fields[neutrons] = replace(fields[neutrons], values=value)
            result = calculate_particle_balance(replace(point, quantities=fields))
            self.assertIsNone(result.reactions["thermal"]["dd_p"].values)
            self.assertIn("negative D–D branch", result.reactions["thermal"]["dd_p"].reason)
            self.assertIsNone(result.species["D"]["external_demand"].values)
            self.assertIsNotNone(result.species["T"]["external_demand"].values)

    def test_missing_and_nonfinite_never_closure_as_zero(self):
        point = self.fixture(((0, 0, 0),) * 3)
        fields = dict(point.quantities)
        cx = "component.cx_particle_loss_fraction"
        fields[cx] = replace(fields[cx], values=(None, 0.0), sample_status=("non_finite", "available"),
                             availability="partial")
        result = calculate_particle_balance(replace(point, quantities=fields))
        self.assertEqual(result.species["D"]["external_demand"].availability, "non_finite")
        self.assertIsNone(result.species["D"]["species_closure"].values)
        self.assertEqual(result.species["T"]["external_demand"].values, 300.0)

        fields = dict(point.quantities)
        del fields["component.delayed_particle_loss_fraction"]
        result = calculate_particle_balance(replace(point, quantities=fields, models={"delayed_orbit": "pitch_scattering"}))
        self.assertEqual(result.species["T"]["surviving_supply"].availability, "not_computed")
        self.assertIsNone(result.species["T"]["external_demand"].values)

        fields = dict(point.quantities)
        fields["fusion.dd_thermal_power"] = replace(fields["fusion.dd_thermal_power"], values=float("nan"))
        result = calculate_particle_balance(replace(point, quantities=fields))
        self.assertIsNone(result.reactions["thermal"]["dd_triton_production"].values)
        self.assertEqual(result.species["D"]["external_demand"].availability, "non_finite")
        self.assertEqual(result.species["T"]["external_demand"].values, 300.0)

        fields["confinement.electron_energy_time"] = replace(fields["confinement.electron_energy_time"], values=0)
        result = calculate_particle_balance(replace(point, quantities=fields))
        self.assertIsNone(result.confinement_time.values)
        self.assertIsNone(result.species["H"]["external_demand"].values)

    def test_infeasible_and_flat_snapshots(self):
        model = preset("PONTE")
        point = model.operating_point(n_e=1e19)
        self.assertFalse(point.feasible)
        result = calculate_particle_balance(from_hotjass(model, point))
        for row in result.species.values():
            self.assertEqual(row["inventory"].availability, "infeasible")
            self.assertEqual(row["external_demand"].availability, "infeasible")
            self.assertIsNone(row["external_demand"].values)
        self.assertGreater(result.species["D"]["injected"].values, 0.0)
        self.assertIsNone(result.reactions["thermal"]["dt"].values)
        model.plasma.profile_averaging = False
        point = model.operating_point()
        self.assertTrue(point.feasible)
        self.assertFalse(point.rho_profile)
        result = calculate_particle_balance(from_hotjass(model, point))
        self.assertIsNotNone(result.species["D"]["external_demand"].values)

    def test_six_presets_and_multi_energy_particle_closure(self):
        worst_beam, worst_species = 0.0, 0.0
        for name, mode in (*((name, "preset") for name, _ in MACHINES), ("PONTE", "custom")):
            with self.subTest(name=name, mode=mode):
                model = preset(name)
                if mode == "custom":
                    model.plasma.cx_model = "manual_n0"
                    model.plasma.cx_n0_over_ne = 1e-7
                    model.plasma.delayed_loss_factor = 1.0
                    model.plasma.enable_beam_beam = True
                    model.beams[0].energy_fractions = (0.2, 0.5, 0.3)
                    model.beams[1].species, model.beams[1].power_MW = "T", 1.0
                    model.beams[1].co_current = False
                point = model.operating_point()
                self.assertTrue(point.feasible)
                science = from_hotjass(model, point)
                result = calculate_particle_balance(science)
                for beamrow in result.components.values():
                    residual = abs(beamrow["nbi_closure"].values)
                    rate = beamrow["injected"].values
                    worst_beam = max(worst_beam, residual)
                    self.assertLessEqual(residual, 4e-16 * rate)
                for row in result.species.values():
                    residual = abs(row["species_closure"].values)
                    scale = max(row[key].values for key in ("injected", "effective_exhaust", "fusion_consumption"))
                    worst_species = max(worst_species, residual)
                    self.assertLessEqual(residual, 4e-16 * scale)
                if mode == "custom":
                    self.assertGreater(point.pf_bb_dt_w, 0.0)
                    self.assertEqual(len(result.components), 4)
                    self.assertIsNone(result.reactions["beam_target"]["dt_d_on_t"].values)
                    self.assertGreater(result.species["D"]["delayed_loss"].values, 0)
                    self.assertNotEqual(science.quantities["species.birth_rate_surviving_delayed_loss"].values[1],
                                        result.species["D"]["surviving_supply"].values)
                    for j, (component_id, (_, beam)) in enumerate(zip(result.components, model.beam_components())):
                        q = result.components[component_id]
                        injected = beam.power_MW * 1e6 / (beam.beam_energy_keV * 1e3 * physics.E_CHARGE)
                        post_prompt = injected * point.f_capture[j] * (1 - point.f_orbit_loss[j])
                        cx = post_prompt * point.cx_f_particle[j]
                        survived = (post_prompt - cx) * (1 - point.f_delayed_loss_N[j])
                        self.assertAlmostEqual(q["surviving_supply"].values / survived, 1.0)
                        self.assertAlmostEqual(q["cx_loss"].values / cx, 1.0)
                    self.assertAlmostEqual(result.beamlines["beamline.1"]["injected"].values /
                                           sum(result.components[f"component.{i}"]["injected"].values
                                               for i in range(1, 4)), 1.0)
        print(f"Six presets and custom: max absolute closure {worst_beam:.9g} nuclei/s (component), "
              f"{worst_species:.9g} nuclei/s (species), both within 4e-16 relative.", flush=True)


class HOTJASSParticleComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(os.environ.get("HOT_JASS_REFERENCE", ROOT.parent / "HOT-Jass_web")) / "app.py"
        nodes = ast.parse(path.read_bytes(), filename=str(path)).body
        scope = reference_writer(path)
        constants = assignments(nodes)
        for key in ("FUEL_SPECIES", "_ATOMS_PER_PA_M3"):
            scope[key] = eval(compile(ast.Expression(constants[key]), str(path), "eval"), scope)
        scope["_plasma_val"] = lambda key, default: {"taup_over_tauE": 2.0}[key]
        load_functions(nodes, ("_fuel_mix", "_useful_beam_rates", "_particle_balance"), scope, path)
        cls.reference = staticmethod(scope["_particle_balance"])

    def test_matching_manual_cx_without_fusion(self):
        model = preset("TCV")
        model.plasma.hydrogen_fraction, model.plasma.deuterium_fraction, model.plasma.tritium_fraction = 1, 0, 0
        model.plasma.delayed_loss_factor = 1.0
        for beam in model.beams:
            beam.species = "H"
        point = model.operating_point()
        self.assertTrue(point.feasible)
        result = calculate_particle_balance(from_hotjass(model, point))
        web = self.reference(point, model, model.plasma_volume())
        self.assertEqual(result.confinement_time.values, web["tau_p"])
        for sp, row in result.species.items():
            for ours, theirs in (("inventory", "n"), ("effective_exhaust", "loss"), ("surviving_supply", "s_beam"),
                                 ("thermalization", "therm"), ("external_demand", "ext")):
                self.assertAlmostEqual(row[ours].values, web[theirs][sp], delta=abs(web[theirs][sp]) * 2e-15)
        self.assertAlmostEqual(sum(row["fuelling_gas_equivalent"].values for row in result.species.values()),
                               web["ext_total_pam3"])
        print("HOT-JASS pure H with manual CX and delayed loss: common particle and gas quantities agree.", flush=True)

    def test_differences_are_cx_number_and_additional_fusion_channels(self):
        model = preset("PONTE")
        model.plasma.cx_model = "manual_n0"
        model.plasma.cx_n0_over_ne = 1e-7
        model.plasma.delayed_loss_factor = 1.0
        model.plasma.enable_beam_beam = True
        model.beams[1].species, model.beams[1].power_MW = "T", 1.0
        model.beams[1].co_current = False
        point = model.operating_point()
        self.assertTrue(point.feasible)
        result = calculate_particle_balance(from_hotjass(model, point))
        web = self.reference(point, model, model.plasma_volume())
        for sp, row in result.species.items():
            legacy_terms = (web["s_beam"][sp], -web["therm"][sp], web["sink"][sp])
            legacy_fusion = fsum(legacy_terms)
            additional_fusion = row["fusion_consumption"].values - legacy_fusion
            expected_fusion = 0 if sp == "H" else result.reactions["beam_beam"]["dt"].values
            if sp == "D":
                expected_fusion += 2 * sum(result.reactions[c][b].values for c in CHANNELS for b in ("dd_n", "dd_p"))
            fusion_roundoff = 8 * max(ulp(value) for value in (*legacy_terms, row["fusion_consumption"].values))
            self.assertAlmostEqual(additional_fusion, expected_fusion, delta=fusion_roundoff)
            supply_diff = web["s_beam"][sp] - row["surviving_supply"].values
            demand_diff = row["external_demand"].values - web["ext"][sp]
            self.assertAlmostEqual(demand_diff, supply_diff + additional_fusion, delta=2e6)
            if sp != "H":
                self.assertGreater(supply_diff, 0.0)
                print(f"{sp}: demand difference {demand_diff:.9g} nuclei/s = "
                      f"CX supply difference {supply_diff:.9g} + additional fusion {additional_fusion:.9g}", flush=True)
