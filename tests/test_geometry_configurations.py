import unittest

import numpy as np
from scipy.integrate import quad

from models.geometry_configurations import (
    friedrichs_bound_state,
    friedrichs_continuum_density,
    dirichlet_modes,
    gaussian_energy,
    outgoing_waveguide_flux,
    pitchfork_flow,
    schrodinger_poisson_ground_state,
    schwarzschild_maxwell_scattering,
)


class GeometryConfigurationTests(unittest.TestCase):
    def test_cavity_has_gap_that_depends_on_length(self):
        result = dirichlet_modes(2, 3)
        np.testing.assert_allclose(result, [np.pi / 2, np.pi, 3 * np.pi / 2])
        np.testing.assert_allclose(dirichlet_modes(4, 3), result / 2)

    def test_waveguide_threshold_and_gapless_alternative(self):
        self.assertEqual(outgoing_waveguide_flux(0.9, 1), 0)
        self.assertEqual(outgoing_waveguide_flux(1, 1), 0)
        self.assertGreater(outgoing_waveguide_flux(1 + 1e-8, 1), 0)
        self.assertAlmostEqual(outgoing_waveguide_flux(1 + 1e-8, 1) / np.sqrt(1e-8), 1 / np.sqrt(2))
        self.assertGreater(outgoing_waveguide_flux(0.001, 0), 0)

    def test_pitchfork_branch_and_stability(self):
        for p in [0.1, 2.0]:
            np.testing.assert_allclose(pitchfork_flow(p, np.array([-np.sqrt(p), np.sqrt(p)])), 0,
                                       atol=1e-14)
        self.assertLess(pitchfork_flow(-1, 0.01), 0)
        self.assertGreater(pitchfork_flow(1, 0.01), 0)

    def test_gaussian_minimum(self):
        mass = 0.5
        width = 3 * np.sqrt(2 * np.pi) / (2 * mass)
        minimum = gaussian_energy(width, mass)
        self.assertLess(minimum, 0)
        self.assertLess(minimum, gaussian_energy(width * 0.8, mass))
        self.assertLess(minimum, gaussian_energy(width * 1.2, mass))

    def test_self_gravity_convergence_and_virial(self):
        coarse = schrodinger_poisson_ground_state(30, 250)
        fine = schrodinger_poisson_ground_state(30, 500)
        self.assertLess(fine.eigenvalue, 0)
        finer = schrodinger_poisson_ground_state(30, 1000)
        coarse_change = abs(fine.eigenvalue - coarse.eigenvalue)
        fine_change = abs(finer.eigenvalue - fine.eigenvalue)
        self.assertLess(fine_change, 0.3 * coarse_change)
        self.assertLess(fine_change, 3e-5)
        self.assertLess(fine.relative_residual, 1e-9)
        self.assertAlmostEqual(fine.eigenvalue, fine.kinetic_energy + 2 * fine.gravitational_energy,
                               places=8)
        self.assertLess(abs(2 * fine.kinetic_energy + fine.gravitational_energy), 1e-4)
        self.assertAlmostEqual(np.sum(fine.radial_mass_density) * 30 / 500, 1)

    def test_maxwell_scattering_positive_and_refines(self):
        for w in [0.06, 0.3]:
            with self.subTest(w=w):
                result = schwarzschild_maxwell_scattering(w)
                refined = schwarzschild_maxwell_scattering(w, outer_phase=120,
                                                          tolerance=5e-10)
                self.assertGreater(result.transmission, 0)
                self.assertLess(result.transmission, 1)
                self.assertLess(result.flux_defect, 2e-8)
                self.assertLess(abs(result.transmission / refined.transmission - 1), 3e-4)

    def test_dressed_bound_state_disappears_at_continuum_edge(self):
        edge, coupling = 1.0, 0.4
        crossing = edge + coupling**2 * np.sqrt(np.pi)
        self.assertIsNone(friedrichs_bound_state(crossing, edge, coupling))
        shallow = friedrichs_bound_state(np.nextafter(crossing, -np.inf), edge, coupling)
        self.assertIsNotNone(shallow)
        self.assertGreater(shallow[1], 0)
        self.assertLess(shallow[1], 1e-12)
        for shift in (-0.3, 0.3):
            with self.subTest(shift=shift):
                bare = crossing + shift
                bound = friedrichs_bound_state(bare, edge, coupling)
                if shift < 0:
                    pole, residue = bound
                    self.assertLess(pole, edge)
                    self.assertGreater(residue, 0)
                else:
                    self.assertIsNone(bound)
                    residue = 0
                continuum, _ = quad(
                    lambda x: friedrichs_continuum_density(x, bare, edge, coupling), 0, np.inf
                )
                self.assertAlmostEqual(continuum + residue, 1, places=8)


if __name__ == "__main__":
    unittest.main()
