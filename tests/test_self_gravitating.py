import unittest

import numpy as np
from scipy.integrate import quad

from models.geometry_configurations import gaussian_energy
from models.self_gravitating import (
    boundary_oscillator_mode,
    evolve_width,
    outgoing_field_flux,
    solve_boson_star,
    width_energy,
    width_equilibria,
)


class SelfGravitatingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        previous = None
        cls.stars = {}
        for field in (0.008, 0.02, 0.05, 0.09, 0.113787362885, 0.16, 0.191667256808,
                      0.23, 0.26, 0.300894057985):
            previous = solve_boson_star(field, previous=previous)
            cls.stars[field] = previous

    def test_kaup_mass_and_two_configurations(self):
        peak = self.stars[0.191667256808]
        one = self.stars[0.113787362885]
        two = self.stars[0.300894057985]
        self.assertAlmostEqual(peak.mass, 0.633, delta=3e-6)
        self.assertGreater(peak.mass, max(one.mass, two.mass))
        self.assertAlmostEqual(one.mass, 0.6, delta=4e-7)
        self.assertAlmostEqual(two.mass, 0.6, delta=4e-7)
        self.assertGreater(one.radius_99, two.radius_99 + 4)
        self.assertGreater(two.max_compactness, one.max_compactness)
        self.assertNotAlmostEqual(two.charge, one.charge)
        self.assertGreater(1 - peak.frequency, 0.14)

    def test_ekg_mass_integral_and_boundary_refinement(self):
        star = self.stars[0.191667256808]

        def energy_density(r):
            f, derivative, ratio, u = star.profile.sol(r)
            return r**2*((1+np.exp(2*u))*f*f + (1-2*ratio)*derivative**2)

        independent = quad(energy_density, 0, star.outer_radius, epsabs=8e-11)[0]
        self.assertAlmostEqual(independent, star.mass, delta=2e-8)
        self.assertAlmostEqual(star.radius_99*star.profile.sol(star.radius_99)[2], 0.99*star.mass, places=10)
        refined = solve_boson_star(star.central_field, previous=star, outer_radius=1.5*star.outer_radius,
                                   tolerance=3e-10, tail="dirichlet")
        self.assertAlmostEqual(refined.mass, star.mass, delta=3e-8)
        self.assertAlmostEqual(refined.charge, star.charge, delta=3e-8)
        self.assertAlmostEqual(refined.frequency, star.frequency, delta=3e-8)
        self.assertLess(refined.rms_residual, star.rms_residual)

    def test_first_law_and_joint_turn(self):
        peak = self.stars[0.191667256808]
        for centre in (peak, self.stars[0.113787362885], self.stars[0.300894057985]):
            delta = 1e-4
            low, high = (solve_boson_star(centre.central_field + offset, previous=centre,
                                        outer_radius=1.25*centre.outer_radius, tolerance=6e-10)
                         for offset in (-delta, delta))
            dm = (high.mass - low.mass)/(2*delta)
            dq = (high.charge - low.charge)/(2*delta)
            self.assertAlmostEqual(dm, centre.frequency*dq, delta=3e-6)
            if centre is peak:
                self.assertLess(abs(dm), 2e-5)
                self.assertLess(abs(dq), 2e-5)

    def test_dilution_and_newtonian_scale(self):
        small = self.stars[0.008]
        larger = self.stars[0.02]
        self.assertLess(small.mass, larger.mass)
        self.assertGreater(small.radius_99, larger.radius_99)
        self.assertLess(small.max_compactness, larger.max_compactness)
        parent, daughter = self.stars[0.113787362885], self.stars[0.09]
        loss = parent.mass - daughter.mass
        # G = mu = 1, so a unit of escaping free scalar charge costs a unit of energy.
        self.assertGreater(loss, 0)
        self.assertLess(loss, parent.charge - daughter.charge)
        reference = 1.5*np.sqrt(2*np.pi)
        for scale in (0.01, 0.1, 0.5):
            result = gaussian_energy(reference/scale, scale)
            self.assertAlmostEqual(result, scale**3 * gaussian_energy(reference, 1))
            self.assertLess(result, 0)

    def test_coupled_instability_stays_below_radiative_band(self):
        gap, coupling = 1.3, 0.4
        threshold = coupling**2/gap
        eigenvalues = []
        for bare in (threshold-0.1, threshold, threshold+0.1, 3.0):
            eigen, decay, weight = boundary_oscillator_mode(bare, coupling, gap)
            self.assertAlmostEqual(eigen + coupling**2/decay, bare, places=12)
            self.assertAlmostEqual(eigen + decay**2, gap**2, places=12)
            self.assertGreater(weight, 0)
            self.assertLess(weight, 1)
            self.assertLess(eigen, gap**2)
            eigenvalues.append(eigen)
        self.assertLess(eigenvalues[0], 0)
        self.assertAlmostEqual(eigenvalues[1], 0, places=13)
        self.assertGreater(eigenvalues[2], 0)
        self.assertTrue(np.all(np.diff(eigenvalues) > 0))
        np.testing.assert_array_equal(outgoing_field_flux([0.1, 1.0, gap], gap), [0, 0, 0])
        self.assertGreater(outgoing_field_flux(np.nextafter(gap, 2), gap), 0)

    def test_reduced_nonlinear_outcomes_share_one_energy_law(self):
        inner, outer = width_equilibria()
        for start, speed, focus in ((0.97*inner, 0, True), (1.03*inner, 0, False),
                                    (1.05*outer, 0, False), (outer, 0.9, False)):
            sol = evolve_width(start, speed)
            self.assertEqual(sol.status == 1, focus)
            radius, speed_grid = sol.sol(np.linspace(0, sol.t[-1], 101))
            energy = width_energy(radius) + speed_grid**2/2
            np.testing.assert_allclose(energy, energy[0], rtol=0, atol=1e-8)
            if speed > 0:
                self.assertTrue(np.all(speed_grid > 0))
            elif not focus:
                self.assertLess(energy[0], 0)
                self.assertTrue(np.any(speed_grid < 0))
