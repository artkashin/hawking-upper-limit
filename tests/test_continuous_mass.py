import unittest

import numpy as np
from scipy.integrate import quad

from models.continuous_mass import (
    finite_surface_mode,
    flat_activation,
    isolated_zero_amplitude,
    leading_soft_factor,
    mass_packet,
    matching_spectral_moments,
    packet_overlap,
    pair_phase_space,
    scattering_matrix,
    surface_mode,
    surface_potential,
    threshold_weight,
)


class ContinuousMassTests(unittest.TestCase):
    def test_atomless_packet_and_mass_window_survive_dephasing(self):
        for momentum in (0, 2):
            for time in (0, 3.2, 2*np.pi):
                density = lambda mass: abs(mass_packet(mass, time, momentum=momentum))**2
                self.assertAlmostEqual(quad(density, 1, 2)[0], 1)
                self.assertAlmostEqual(quad(density, 1.2, 1.6)[0], 0.4)
                np.testing.assert_array_equal(mass_packet(np.array([0.9, 2.1]), time), [0, 0])
                self.assertAlmostEqual(quad(density, 1.5, 1.5)[0], 0)
        for time in (0, 1, np.pi, 2*np.pi, 20):
            exact = np.exp(-1.5j*time) * np.sinc(time/(2*np.pi))
            np.testing.assert_allclose(packet_overlap(time), exact, atol=1e-13)

    def test_equal_kl_and_two_particle_spectral_weights(self):
        for mass in (0.5, 1.0, 1.5):
            for scale in (0.1, 0.5, 1.0, 2.0):
                direct, pair = matching_spectral_moments(scale, mass)
                self.assertGreater(pair, 0.0)
                np.testing.assert_allclose(direct, pair, atol=4e-14, rtol=3e-10)

    def test_analytic_and_nonanalytic_zeros(self):
        np.testing.assert_array_equal(isolated_zero_amplitude([1, 2]), [0, 0])
        self.assertNotEqual(isolated_zero_amplitude(1.5), 0)
        self.assertEqual(flat_activation(2.0, 2.0), 0)
        self.assertGreater(flat_activation(2.1, 2.0), 0)
        eps = 10.0 ** -np.arange(2, 7)
        np.testing.assert_array_equal(threshold_weight(2 - eps, 2), 0)
        np.testing.assert_allclose(threshold_weight(2 + eps, 2)**2, eps, rtol=2e-10)

    def test_two_body_phase_space_and_cayley_probabilities(self):
        self.assertEqual(pair_phase_space(2, 1.5, 0.5), 0)
        self.assertGreater(pair_phase_space(np.nextafter(2.0, 3.0), 1.5, 0.5), 0)
        self.assertAlmostEqual(pair_phase_space(2, 1, 0), 0.75)
        for energy in (1.01, 1.5, 2, 2.000001, 2.03, 3, 10):
            mat = scattering_matrix(energy)
            np.testing.assert_allclose(mat.conj().T @ mat, np.eye(len(mat)), atol=1e-14)
            np.testing.assert_allclose(mat.T, mat, atol=1e-14)
            self.assertGreater(abs(mat[0, 0] - 1), 0)
            if energy <= 2:
                self.assertEqual(mat.shape, (1, 1))
            else:
                x = 0.6**2 * pair_phase_space(energy, 1, 0) * pair_phase_space(energy, 1.5, 0.5)
                d = 0.25 * pair_phase_space(energy, 1, 0)
                self.assertGreater(abs(mat[1, 0]), 0)
                self.assertAlmostEqual(abs(mat[1, 0])**2, 4*x / ((1 + x)**2 + d**2))

    def test_soft_factor_scales_without_creating_a_hard_amplitude(self):
        omega = np.array([0.1, 0.01, 0.001])
        factor = leading_soft_factor(omega)
        np.testing.assert_allclose(factor*omega, -2)
        np.testing.assert_array_equal(factor*0j, np.zeros(len(omega)))
        self.assertTrue(np.all(abs(factor * (0.2 + 0.1j)) > 0))
        np.testing.assert_array_equal(leading_soft_factor(omega, momentum=0), np.zeros(len(omega)))

    def test_surface_branch_recursion_and_slab_refinement(self):
        for momentum in (2*np.pi/3, np.pi):
            energy, weight, root = surface_mode(momentum)
            self.assertLess(energy, 2)
            self.assertAlmostEqual(4 + surface_potential(momentum) + root, energy)
            self.assertAlmostEqual(4 + 1/root + root, energy)
            self.assertAlmostEqual(np.sum(weight * root ** (2*np.arange(128))), 1)
            coarse = finite_surface_mode(momentum, 16)
            refined = finite_surface_mode(momentum, 64)
            self.assertLess(abs(refined[0] - energy), abs(coarse[0] - energy))
            np.testing.assert_allclose(refined, [energy, weight], atol=1e-10, rtol=0)
        for momentum in (np.pi/3, np.pi/2):
            self.assertIsNone(surface_mode(momentum))
            coarse = finite_surface_mode(momentum, 32)
            refined = finite_surface_mode(momentum, 128)
            self.assertGreater(refined[0], 2)
            self.assertLess(refined[0], coarse[0])
            self.assertLess(refined[1], coarse[1])
