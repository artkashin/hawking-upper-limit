from math import exp, isclose, isfinite
import unittest

from scipy.integrate import quad

from .curved_pulse import MetricPulse
from .experiments import pulse_parent
from .greybody import scalar_transmission
from .hawking_bounds import (
    capture_angular_momentum,
    log_finite_emission_bound,
    log_instantaneous_finite_bound,
    log_polynomial_emission_bound,
    log_ray_emission,
)


class CurvedPreparationTests(unittest.TestCase):
    def test_constant_metric_and_massless_limit(self) -> None:
        self.assertEqual(MetricPulse(2, 2, 1).log_occupation(0.7, 0), -float("inf"))
        self.assertEqual(MetricPulse(1, 2, 1).produced_density(0).log_number, -float("inf"))

    def test_mode_equation_and_analytic_count(self) -> None:
        pulse = MetricPulse(1.0, 2.0, 1)
        numeric = pulse.ode_occupation(0.92, 0.6)
        self.assertTrue(isclose(numeric.count, exp(pulse.log_occupation(0.92, 0.6)),
                                rel_tol=1e-8))
        self.assertLess(abs(numeric.wronskian_error), 1e-8)

    def test_reverse_profile_occupation_and_curvature_scaling(self) -> None:
        expanding = MetricPulse(1, 2, 0.8)
        contracting = MetricPulse(2, 1, 0.8)
        self.assertAlmostEqual(expanding.log_occupation(0.9, 0.6),
                               contracting.log_occupation(0.9, 0.6))
        slower = MetricPulse(1, 2, 1.6)
        self.assertAlmostEqual(expanding.curvature_scale(0.35),
                               2*slower.curvature_scale(0.7))
        self.assertEqual(MetricPulse(1, 1, 1).curvature_scale(0), 0)

    def test_feeddown_hierarchy_changes_with_pulse_time(self) -> None:
        model = pulse_parent()
        rapid = MetricPulse(1, 2, 0.4)
        slow = MetricPulse(1, 2, 3)
        birth = 2*model.parent_widths().remnant_branching
        def ratio(pulse: MetricPulse) -> float:
            return birth*exp(pulse.produced_density(model.parent_mass).log_number
                             - pulse.produced_density(model.remnant_mass).log_number)
        self.assertGreater(ratio(rapid), 1)
        self.assertLess(ratio(slow), 1e-4)


class HawkingComparisonTests(unittest.TestCase):
    def test_finite_cap_includes_entire_higher_mass_history(self) -> None:
        species, coefficient, bound = 0.025, 1e-6, 10.0
        count, _ = quad(
            lambda mass: exp(log_instantaneous_finite_bound(mass, species, 3))
            * mass*mass/coefficient, bound, float("inf"),
        )
        self.assertGreater(count, 0)
        self.assertLess(count, exp(log_finite_emission_bound(bound, species, coefficient, 3)))

    def test_very_small_positive_mass_thermal_integral(self) -> None:
        self.assertTrue(isfinite(log_instantaneous_finite_bound(10, 1e-20, 0)))

    def test_luminosity_coefficient_inverse_scaling(self) -> None:
        first = log_finite_emission_bound(10, 0.35, 1e-6, 2)
        second = log_finite_emission_bound(10, 0.35, 2e-6, 2)
        self.assertAlmostEqual(exp(first-second), 2)

    def test_ray_limits_and_conditional_bound(self) -> None:
        self.assertAlmostEqual(capture_angular_momentum(1), 4)
        self.assertTrue(isclose(capture_angular_momentum(1e4)/1e4, 3*3**0.5, rel_tol=1e-8))
        for species in (0.35, 0.919):
            with self.subTest(species=species):
                estimated = log_ray_emission(10, species, 1e-6)
                capped = log_polynomial_emission_bound(10, species, 1e-6, 27)
                self.assertLess(estimated, capped)

    def test_wave_leakage_past_geometric_orbit(self) -> None:
        mass = 3.5
        frequency = 3.539788735772974
        self.assertGreater(14.5, mass*capture_angular_momentum(frequency/mass))
        observed = scalar_transmission(mass, frequency, 14)
        self.assertTrue(0.10 < observed.transmission < 0.25)
        self.assertAlmostEqual(observed.transmission + observed.reflected_fraction, 1, places=6)
        with self.assertRaises(ValueError):
            scalar_transmission(mass, mass, 0)


if __name__ == "__main__":
    unittest.main()
