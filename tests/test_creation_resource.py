import unittest

import numpy as np
from scipy.constants import G, c, hbar

from models.creation_resource import (
    PLANCK_MASS_KG,
    hawking_action,
    log_resource_ratio,
    opposite_photon_collision_invariant,
    qubit_transition_probability,
)


class CreationResourceTests(unittest.TestCase):
    def test_scaling_direction_and_equality(self):
        mass = np.array([0.5, 1, 2])
        for p, q, signs in [(1, 1, [1, 0, -1]), (-1, 1, [0, 0, 0]),
                            (-2, 1, [-1, 0, 1])]:
            with self.subTest(p=p, q=q):
                ratio = log_resource_ratio(mass, 1, 1, p, q)
                np.testing.assert_array_equal(np.sign(ratio), signs)

    def test_inverse_energy_crossing_matches_si(self):
        # The coefficient is illustrative and chosen without reference to a target mass.
        coefficient = 9
        mass = np.array([0.5, 3, 10]) * PLANCK_MASS_KG
        direct_ratio = (coefficient * hbar * c**3 / (G * mass)) / (mass * c**2)
        scaled_ratio = np.exp(log_resource_ratio(mass / PLANCK_MASS_KG, coefficient, 1, 1, 1))
        np.testing.assert_allclose(direct_ratio, scaled_ratio)
        self.assertAlmostEqual(direct_ratio[1], 1)

    def test_action_and_small_transition(self):
        mass = np.array([1e-3, 1, 300]) * PLANCK_MASS_KG
        action = (mass * c**2) * (4 * G * mass / c**3) / hbar
        np.testing.assert_allclose(hawking_action(mass / PLANCK_MASS_KG), action)
        small_angle = 1e-8
        probability = qubit_transition_probability(small_angle)
        self.assertGreater(probability, 0)
        self.assertAlmostEqual(probability / small_angle**2, 1)
        self.assertAlmostEqual(qubit_transition_probability(np.pi / 2), 1)

    def test_opposite_photons_boost_consistency(self):
        np.testing.assert_allclose(opposite_photon_collision_invariant(2, 3, [-20, 0, 20]), 24)

    def test_invalid_budget_values(self):
        with self.assertRaises(ValueError):
            log_resource_ratio(0, 1, 1, 1, 1)
        with self.assertRaises(ValueError):
            log_resource_ratio(1, -1, 1, 1, 1)


if __name__ == "__main__":
    unittest.main()
