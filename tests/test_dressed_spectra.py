import unittest

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from models.dressed_spectra import (
    ExponentialBand,
    dark_resonance,
    discretized_bare_survival,
    flat_band_defect,
    hartree_branch_bare,
    phase11_bare_survival,
    pulse_population,
    removable_node_bare,
    removable_node_sample,
)
from models.geometry_configurations import friedrichs_bound_state


class DressedSpectraTests(unittest.TestCase):
    def test_independent_integral_reproduces_analytic_phase11(self):
        band = ExponentialBand(1, 0.16, 0.5)
        self.assertAlmostEqual(band.edge_shift(), 0.16 * np.sqrt(np.pi))
        for bare in (0.9, 1.24, 1.282):
            with self.subTest(bare=bare):
                np.testing.assert_allclose(band.below_band_state(bare),
                                           friedrichs_bound_state(bare, 1, 0.4), rtol=2e-8)
        self.assertIsNone(band.below_band_state(1 + band.edge_shift()))

    def test_gapless_and_normalizable_threshold(self):
        gapless = ExponentialBand(0, 0.16, 0.5)
        self.assertLess(gapless.below_band_state(0.1)[0], 0)
        self.assertIsNone(gapless.below_band_state(0.4))
        super_ohmic = ExponentialBand(1, 0.16, 2)
        np.testing.assert_allclose(super_ohmic.below_band_state(1.16), (1, 1 / 1.16))
        self.assertIsNone(super_ohmic.below_band_state(1.16001))
        self.assertTrue(np.isinf(ExponentialBand(1, 0.16, 1).norm_at_edge()))
        with self.assertRaises(ValueError):
            ExponentialBand(1, 0.16, -1)

    def test_integral_regulators_and_separated_bands(self):
        band = ExponentialBand(1, 0.16, -0.5)
        gap = 0.13
        fine = band.shift(gap, low=1e-8, high=25)
        coarse = band.shift(gap, low=1e-4, high=12)
        exact = band.shift(gap)
        self.assertGreater(fine, coarse)
        self.assertLess(abs(fine - exact), 3e-4)
        self.assertTrue(np.isinf(band.edge_shift()))
        bands = ((0, 1, 0.15), (2, 3, 0.15))
        self.assertLess(flat_band_defect(1 + 1e-8, 0.5, bands), 0)
        self.assertGreater(flat_band_defect(2 - 1e-8, 0.5, bands), 0)

    def test_exact_node_requires_full_equation(self):
        node, g = 0.8, 0.4
        bare = removable_node_bare(node, g)
        integral, _ = quad(lambda x: g * (x-node) * np.exp(-x/2)
                           * removable_node_sample(x, node, g), 0, np.inf)
        self.assertAlmostEqual(bare + integral, node)
        changed_node = node - 0.01 / g
        self.assertNotAlmostEqual(bare, removable_node_bare(changed_node, g))

    def test_independent_channel_and_mixing_destroy_shared_dark_state(self):
        self.assertEqual(dark_resonance(1.3, 0.8, 0.4, 0), 0.8)
        width = -2 * dark_resonance(1.3, 0.8, 0.4, 0.002).imag
        wider = -2 * dark_resonance(1.3, 0.8, 0.4, 0.004).imag
        self.assertGreater(width, 0)
        self.assertAlmostEqual(wider / width, 4, places=2)
        self.assertLess(dark_resonance(1.3, 0.8, 0.4, 0, 0.01).imag, 0)

    def test_hartree_feedback_allows_two_stationary_gaps(self):
        band = ExponentialBand(1, 0.16, 0.5)
        self.assertLess(hartree_branch_bare(band, 1e-5, 0.08), 1 + band.edge_shift())
        target = 1.0 + band.edge_shift() + 0.001
        func = lambda a: hartree_branch_bare(band, a, 0.3) - target
        self.assertLess(brentq(func, 1e-8, 0.01), brentq(func, 0.01, 1))

    def test_survival_and_reactivation_with_same_post_pulse_hamiltonian(self):
        band = ExponentialBand(1, 0.16, 0.5)
        times = np.array([0.0, 3.0, 12.0])
        exact = phase11_bare_survival(times, 1.48, 1, 0.4)
        np.testing.assert_allclose(exact[0], 1, atol=1e-8)
        self.assertLess(abs(exact[-1]), abs(exact[1]))
        coarse = discretized_bare_survival(times, 1.48, band, 60, 12)
        fine = discretized_bare_survival(times, 1.48, band, 180, 12)
        self.assertLess(np.linalg.norm(fine - exact), np.linalg.norm(coarse - exact))
        active = pulse_population(times, np.pi / 4, 1.48, 1, 0.4)
        self.assertAlmostEqual(active[0], 0, places=8)
        self.assertGreater(active[-1], 0.2)
        np.testing.assert_allclose(pulse_population(times, 0, 1.48, 1, 0.4), 0)


if __name__ == "__main__":
    unittest.main()
