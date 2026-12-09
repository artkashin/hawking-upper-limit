import unittest

import numpy as np
from scipy.integrate import quad, simpson
import sympy as sp

from models.nonstationary import (SCENARIOS, RayMap, beta, logistic_beta_squared,
                                  logistic_map, prescribed_map, soft_coefficient)
from models.peeling_balance import COEFFICIENT, evolve


class NonstationaryChecks(unittest.TestCase):
    def test_schwarzian_identity(self):
        u = sp.symbols("u")
        p = sp.Function("p")(u)
        kappa = -p.diff(u, 2)/p.diff(u)
        schwarzian = p.diff(u, 3)/p.diff(u) - sp.Rational(3, 2)*kappa**2
        self.assertEqual(sp.simplify(-2*schwarzian-kappa**2-2*kappa.diff(u)), 0)

    def test_affine_vacuum(self):
        u = np.linspace(-4, 4, 1001)
        ray = RayMap(u, 2*u, np.full_like(u, 2.), np.zeros_like(u), np.zeros_like(u))
        np.testing.assert_array_equal(beta(ray, .3, [.02, .5, 5]), 0)
        np.testing.assert_array_equal(ray.flux, 0)

    def test_logistic_exact_bogoliubov(self):
        ray = logistic_map(np.linspace(-28, 28, 12001), 1., .4, 1.4)
        incoming = np.array([.008, .3, 2., 8.])
        for w in (.01, .3, 1.):
            numeric = abs(beta(ray, w, incoming))**2
            exact = logistic_beta_squared(w, incoming, 1., .4, 1.4)
            np.testing.assert_allclose(numeric, exact, rtol=1e-5, atol=1e-20)

    def test_integrated_flux_for_compact_acceleration(self):
        for name in SCENARIOS:
            ray = prescribed_map(name, 240)
            self.assertTrue(np.all(ray.slope > 0))
            energy = simpson(ray.flux, x=ray.u)
            self.assertAlmostEqual(energy, simpson(ray.kappa**2, x=ray.u)/(48*np.pi), delta=2e-9)
            self.assertGreater(energy, 0)

    def test_mobius_zero_flux_interval_nonzero_global_beta(self):
        ray = prescribed_map("mobius_segment", 240)
        region = (ray.u >= 1) & (ray.u <= 3)
        self.assertLess(np.max(abs(ray.flux[region])), 1e-16)
        np.testing.assert_allclose(ray.epsilon[region], .5)
        self.assertGreater(abs(beta(ray, .4, [.3])[0]), 1e-3)

    def test_soft_coefficient_integral(self):
        a,b = 1., .35
        expected, _ = quad(lambda t: (a-b)**2*t/((1+a*t)*(1+b*t))**2, 0, np.inf)
        self.assertAlmostEqual(soft_coefficient(a,b), expected/(4*np.pi**2), places=13)
        self.assertEqual(soft_coefficient(1,1), 0)

    def test_balance_closures(self):
        u,k,_,_,_,flux,_,_,residual = evolve("linear", 1., 40., coupling=.2)
        np.testing.assert_allclose(k, 1/(1+COEFFICIENT*u/(.2+2*COEFFICIENT)), rtol=1e-9)
        self.assertTrue(np.all(flux > 0))
        self.assertLess(np.max(np.abs(residual)), 1e-9)
        _,k,_,_,_,flux,_,_,residual = evolve("inverse", .4, 60., coupling=.01)
        self.assertGreater(k[-1], k[0])
        self.assertLess(abs(.01/k[-1]**2/(2*COEFFICIENT)-1.02), 1e-8)
        self.assertTrue(np.all(flux > 0))
        self.assertLess(np.max(np.abs(residual)), 1e-8)
        u,k,_,_,_,flux,_,_,_ = evolve("flat_zero_flux", 1., 20.)
        np.testing.assert_allclose(k, 2/(u+2), rtol=1e-8)
        np.testing.assert_array_equal(flux, 0)


if __name__ == "__main__":
    unittest.main()
