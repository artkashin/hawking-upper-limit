from fractions import Fraction as F
from math import isclose, pi
import unittest

from experiments import Momentum

from .formation import Channel, scattering_matrix, unitarity_error
from .mass_models import (
    LadderState,
    coherent_transfer_fraction,
    coherent_transfer_window,
    evaporating_mass,
    full_release_powers,
    interval_crossings,
    log_width_suppressed,
)
from .spectral import Lead, continuum_weight, lower_pole, pole_with_open_channel
from .units import PlanckUnits, two_body_recoil


class Phase2Tests(unittest.TestCase):
    def test_exact_recoil_and_closed_equal_mass_channel(self) -> None:
        daughter, photon = two_body_recoil(F(1), F(999, 1000))
        self.assertEqual(daughter + photon, Momentum(F(1)))
        self.assertEqual(daughter.mass_squared(), F(999, 1000)**2)
        self.assertEqual(photon.mass_squared(), 0)
        with self.assertRaises(ValueError):
            two_body_recoil(F(1), F(1))

    def test_capture_is_unitary_and_respects_support(self) -> None:
        channels = (Channel("in", 0.0, 0.1), Channel("remnant+X", 1.5, 0.2))
        self.assertEqual(scattering_matrix(0, 1.8, channels), {})
        self.assertNotIn(("remnant+X", "in"), scattering_matrix(1.5, 1.8, channels))
        matrix = scattering_matrix(1.8, 1.8, channels)
        self.assertLess(unitarity_error(matrix), 1e-14)
        self.assertGreater(abs(matrix["remnant+X", "in"])**2, 0)
        self.assertEqual(matrix["remnant+X", "in"], matrix["in", "remnant+X"])

    def test_bound_pole_spectral_weight_and_new_width(self) -> None:
        lead = Lead(2, 0.6, 0.4)
        boundary = lead.lower + lead.coupling**2 / lead.hopping
        self.assertIsNone(lower_pole(boundary, lead))
        self.assertIsNone(lower_pole(2.4, lead))
        bound = lower_pole(1.6, lead)
        assert bound is not None
        self.assertAlmostEqual(bound.doorway_weight + continuum_weight(1.6, lead, 1024), 1)
        open_channel = Lead(0, 0.8, 0.02)
        pole = pole_with_open_channel(1.6, lead, open_channel, bound)
        width = -2 * pole.imag
        perturbative = 2*pi*bound.doorway_weight*open_channel.coupling**2 * (
            open_channel.surface_density(bound.energy))
        self.assertGreater(width, 0)
        self.assertTrue(isclose(width, perturbative, rel_tol=0.001))

    def test_continuous_loss_and_discrete_missing_same_type_channel(self) -> None:
        self.assertAlmostEqual(evaporating_mass(1, 1/6, 1)**3, 0.5)
        self.assertEqual(evaporating_mass(1, 1/6, 2), 0)
        self.assertEqual(LadderState(0.8, ()).radiative_channels(), ())
        self.assertEqual(len(LadderState(1.6, (1.2, 0.8)).radiative_channels()), 2)
        self.assertLess(log_width_suppressed(0.5, 4), log_width_suppressed(1, 4))

    def test_bounded_gate_and_equality(self) -> None:
        roots = interval_crossings(0.4)
        assert roots is not None
        self.assertAlmostEqual(roots[0], 0.5)
        self.assertAlmostEqual(roots[1], 2)
        self.assertIsNone(interval_crossings(0.5))
        self.assertEqual(full_release_powers(0.5)["crossing"], full_release_powers(2)["crossing"])
        self.assertGreater(full_release_powers(1)["competing times 1 + M²"], 0.4)

    def test_coherent_duration_depends_on_coupling_and_planck_scaling(self) -> None:
        fast = coherent_transfer_window(1)
        slow = coherent_transfer_window(0.01)
        self.assertAlmostEqual(slow[1] - slow[0], 100*(fast[1] - fast[0]))
        self.assertAlmostEqual(coherent_transfer_fraction(0.01, slow[2]), 1)
        units = PlanckUnits()
        self.assertLess(20e-9 / units.mass, 1)
        self.assertGreater(2 * 20e-9 / units.mass, 1)


if __name__ == "__main__":
    unittest.main()
