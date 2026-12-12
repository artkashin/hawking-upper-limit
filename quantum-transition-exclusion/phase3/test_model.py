from dataclasses import replace
from math import isclose, pi, tan
import unittest

import numpy as np

from phase2.units import PlanckUnits

from .experiments import benchmark
from .model import (
    JOULES_PER_EV,
    REFERENCE_AGE,
    REFERENCE_SURVIVAL,
    distinct_massless_recoil_width,
    four_body_phase_space,
    identical_two_body_width,
    mixing_at_width_target,
    survival_probability,
    two_body_recoil,
    width_for_survival,
)


class ScalarEndpointTests(unittest.TestCase):
    def setUp(self) -> None:
        self.model = benchmark()

    def test_strict_pair_production_threshold(self) -> None:
        boundary = 2 * self.model.remnant_mass
        for parent_mass in (boundary - 0.01, boundary):
            with self.subTest(parent_mass=parent_mass):
                model = replace(self.model, parent_mass=parent_mass)
                widths = model.parent_widths()
                self.assertEqual(widths.two_remnants, 0)
                self.assertEqual(widths.two_remnants_and_light_pair, 0)
                self.assertGreater(widths.light_pair, 0)
                self.assertIsNone(two_body_recoil(parent_mass, model.remnant_mass))
                closed_phase = four_body_phase_space(parent_mass, model.remnant_mass)
                self.assertEqual(closed_phase.volume, 0)
                with self.assertRaises(ValueError):
                    closed_phase.energy_spectrum(np.array([0.3, 0.4]))
        widths = replace(self.model, parent_mass=boundary + 1e-8).parent_widths()
        self.assertGreater(widths.two_remnants, 0)
        self.assertGreater(widths.two_remnants_and_light_pair, 0)

    def test_massless_phase_space_normalization(self) -> None:
        measured = four_body_phase_space(1.0, 0.0, 64).volume
        self.assertTrue(isclose(measured, 1 / (24*(4*pi)**5), rel_tol=1e-10))

    def test_phase_space_scales_with_fourth_power(self) -> None:
        m, M = self.model.remnant_mass, self.model.parent_mass
        base = four_body_phase_space(M, m, 32).volume
        scaled = four_body_phase_space(3*M, 3*m, 32).volume
        self.assertTrue(isclose(scaled, 3**4 * base, rel_tol=1e-13))

    def test_recoil_spectrum_and_energy_bookkeeping(self) -> None:
        m, M = self.model.remnant_mass, self.model.parent_mass
        energy, momentum = two_body_recoil(M, m)
        self.assertAlmostEqual(energy**2 - momentum**2, m**2)
        self.assertAlmostEqual(2*energy, M)
        phase = four_body_phase_space(M, m)
        self.assertTrue(np.all(phase.pair_energy < M))
        energies = np.linspace(m, energy, 51)
        bins = phase.energy_spectrum(energies)
        self.assertTrue(np.all(bins >= 0))
        self.assertAlmostEqual(float(bins.sum()), 1)
        self.assertGreater(phase.mean_energy(), m)
        self.assertLess(phase.mean_energy(), energy)

    def test_state_with_open_pair_kinematics_and_zero_production(self) -> None:
        control = replace(self.model, pair_coupling=0, contact=0)
        self.assertEqual(control.parent_widths().remnant_branching, 0)
        self.assertEqual(control.remnant_width(), 0)
        self.assertGreater(self.model.parent_widths().remnant_branching, 0)
        self.assertEqual(self.model.remnant_width(), 0)

    def test_total_rate_and_identical_factors(self) -> None:
        widths = self.model.parent_widths()
        self.assertTrue(isclose(widths.two_remnants,
                                identical_two_body_width(self.model.parent_mass,
                                                         self.model.remnant_mass,
                                                         self.model.pair_coupling)))
        volume = four_body_phase_space(self.model.parent_mass, self.model.remnant_mass).volume
        expected = self.model.contact**2 * volume / (4 * 2 * self.model.parent_mass)
        self.assertTrue(isclose(widths.two_remnants_and_light_pair, expected))
        self.assertTrue(isclose(widths.remnant_branching,
                                (widths.two_remnants+expected)/widths.total))

    def test_mixing_inherits_the_visible_width(self) -> None:
        model = replace(self.model, mixing=0.01)
        expected = model.parent_mass / model.remnant_mass * tan(model.mixing)**2
        self.assertTrue(isclose(model.mixed_light_pair_width_ratio(), expected))
        self.assertGreater(model.off_diagonal_mass_squared, 0)
        self.assertTrue(isclose(replace(model, mixing=-0.01).remnant_width(),
                                model.remnant_width()))

    def test_visible_coupling_changes_both_quantities(self) -> None:
        base = replace(self.model, mixing=0.01)
        larger = replace(base, visible_coupling=2 * base.visible_coupling)
        self.assertTrue(isclose(larger.remnant_width(), 4 * base.remnant_width()))
        self.assertLess(larger.parent_widths().remnant_branching,
                        base.parent_widths().remnant_branching)

    def test_lighter_odd_daughter_opens_a_distinct_channel(self) -> None:
        parent = self.model.remnant_mass
        self.assertGreater(distinct_massless_recoil_width(parent, 0.30, 0.02), 0)
        self.assertEqual(distinct_massless_recoil_width(parent, 0.40, 0.02), 0)
        self.assertEqual(distinct_massless_recoil_width(parent, parent, 0.02), 0)

    def test_90_percent_reference_elapsed_proper_time(self) -> None:
        units = PlanckUnits()
        hbar = units.hbar / JOULES_PER_EV
        e_pl = units.energy / JOULES_PER_EV
        target = width_for_survival(REFERENCE_SURVIVAL, REFERENCE_AGE, hbar)
        angle = mixing_at_width_target(target, self.model.remnant_mass,
                                       self.model.visible_coupling, e_pl)
        self.assertIsNotNone(angle)
        model = replace(self.model, mixing=angle)
        self.assertAlmostEqual(survival_probability(model.remnant_width()*e_pl, REFERENCE_AGE, hbar),
                               0.9)


if __name__ == "__main__":
    unittest.main()
