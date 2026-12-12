"""Independent normalization, scaling, quadrature and crossing checks for Phase 23."""
import unittest

import numpy as np
from scipy.integrate import quad, solve_ivp

from models.stress_noise import (SPECTRAL, angular_mode, chiral_corr, conditional_escape, crossing_bounds,
                                 far_photons, first_passage, frequency_nodes,
                                 oscillator_control, relative_noise, response,
                                 screen_variance, slope_laws, sphere_variance)


class StressNoiseTests(unittest.TestCase):
    def test_return_condition_against_joint_counts(self):
        from math import comb
        for b in (0, 1, 10):
            x, t = .1, .32
            r = np.exp(-4*np.pi*x)
            weights = [(1-r)*r**(b+k)*comb(b+k, k)*t**k*(1-t)**b for k in range(90)]
            reference = sum(weights[1:])/sum(weights)
            self.assertAlmostEqual(conditional_escape(x, t, b), reference)
        self.assertGreater(conditional_escape(x, t, 10), conditional_escape(x, t, 1))

    def test_exact_shape_one_and_cantelli(self):
        for width in (.3, 1., 3.):
            p = slope_laws(24, width)
            self.assertAlmostEqual(p["exact"], np.exp(-1-width**2/2))
            self.assertLess(p["exact"], p["cantelli"])
            self.assertGreater(p["forbidden_gaussian_mass"], 0)

    def test_chiral_moments_and_anticorrelation(self):
        k, p = frequency_nodes(.7)
        self.assertAlmostEqual(sum(p), 1.)
        self.assertAlmostEqual(p@k**2, 4/.7**2)
        lag = np.arange(6)*.7
        corr = chiral_corr(lag, .7)
        for t, c in zip(lag, corr):
            exact = quad(lambda x: x**3*np.exp(-x*x/2)*np.cos(t*x/.7)/2, 0, np.inf)[0]
            self.assertAlmostEqual(c, exact, places=10)
        self.assertLess(corr[1], -.2)
        self.assertLess(corr[2], -.3)
        eig = np.linalg.eigvalsh(chiral_corr(lag[:, None]-lag, .7))
        self.assertGreater(min(eig), 0)

    def test_causal_integral_against_ode(self):
        t = np.linspace(0, 4, 101)
        modes, _ = response(t, .5)
        k, p = frequency_nodes(.5)
        j = np.argmin(abs(k-4))
        ref = solve_ivp(lambda s, y: np.exp(-s)*np.cos(s*k[j]), (0, 4), [0.],
                        t_eval=t, rtol=1e-11, atol=1e-13)
        np.testing.assert_allclose(modes[:, j].real/np.sqrt(p[j]), ref.y[0], atol=1e-10)

    def test_response_variance_in_time_domain(self):
        t = .7
        w = .5
        a, _ = response(t, w)
        # Integrate e^(-s-s') times the covariance over the square by lag.
        ref = quad(lambda d: (np.exp(-d)-np.exp(d-2*t))*chiral_corr(d, w), 0, t)[0]
        self.assertAlmostEqual(np.linalg.norm(a)**2, ref, places=11)

    def test_rice_refinement(self):
        for w in (.5, .75, 1.):
            base = crossing_bounds(2400, w, .05)
            fine = crossing_bounds(2400, w, .05, time_order=512, order=144)
            self.assertTrue(0 < base["fixed_end"] <= base["lower"] <= base["upper"] < 1)
            self.assertAlmostEqual(base["upper"]/fine["upper"], 1., places=8)
        self.assertLess(base["upper"], 3e-9)
        self.assertGreater(base["lower"], 2e-9)

    def test_first_passage_nested_samples(self):
        margins = [.01, .05, .2]
        hits, _, _ = first_passage(2400, .5, margins, samples=8192, steps=128)
        self.assertTrue(np.all(np.diff(hits, axis=1) >= 0))
        self.assertTrue(np.all(np.diff(hits, axis=0) <= 0))
        self.assertTrue(.05 < hits[1, -1]/8192 < .1)

    def test_same_kernel_opposite_support(self):
        n = 240
        r = relative_noise(n, 1.)
        for p in (1., .25):
            result = oscillator_control(n, 1., .05, p)
            self.assertTrue(result["respects_lower_support"])
            self.assertAlmostEqual(p*result["peak"]**2/2, 1.)
            if p == 1.:
                self.assertLess(r*result["peak"], 1.)
                self.assertGreater(result["guaranteed_margin"], 0.)
                self.assertEqual(result["fixed_time_tail"], 0.)
            else:
                self.assertTrue(.065 < result["fixed_time_tail"] < .067)
                # Independent open set of frequencies and phases with S(0.3)<0.
                self.assertGreater((r*result["peak"]*np.cos(.4)-1)*(-np.expm1(-.3)), .05)

    def test_screen_integral_against_cartesian(self):
        for g in (.15, 2.):
            def marginal(y):
                return y**4*np.exp(-y*y)*quad(
                    lambda x: np.exp(-x*x)*(-np.expm1(-4*g*x*y)), 0, 10)[0]
            ref = quad(marginal, 0, 10)[0]
            obtained = screen_variance(1., 1., np.sqrt(g))*g/(4*np.pi*SPECTRAL)
            self.assertAlmostEqual(obtained, ref, places=10)

    def test_double_null_and_thin_limits(self):
        a, b, w = .5, .9, .7
        self.assertAlmostEqual(screen_variance(a, b, w)/screen_variance(2*a, 2*b, 2*w), 256)
        self.assertAlmostEqual(screen_variance(1e-6, 1., 1.)*1e-6/(4*np.pi*SPECTRAL),
                               3*np.pi/16, places=6)
        self.assertAlmostEqual(screen_variance(1., 1., .0001)/(4*np.pi*SPECTRAL), 2., places=6)

    def test_angular_quadrupole_direct_integral(self):
        for q, x in [(.2, 0.), (.5, 6.), (1., 12.)]:
            def weight(mu):
                return ((mu-q)**2-(1-q*q)*(1-mu**2)/2)*np.exp(1j*mu*x)/2
            integral = quad(weight, -1, 1, complex_func=True)[0]
            self.assertAlmostEqual(angular_mode(q, x), integral, places=11)

    def test_sphere_limits_and_scaling(self):
        f = 8*np.pi*SPECTRAL
        self.assertAlmostEqual(sphere_variance(0, 1., 64)/f, 16/21)
        self.assertLess(abs(32**2*sphere_variance(32, 1.)/f-1.6), .002)
        self.assertAlmostEqual(sphere_variance(4, 1.)/sphere_variance(8, 2.), 256.)

    def test_photon_mean_variance_and_quiet_window(self):
        table = np.loadtxt("results/phase4/greybody.csv", delimiter=",", skiprows=1)
        low, high = far_photons(table, panels=4), far_photons(table, panels=16)
        self.assertAlmostEqual(high["power"], 3.36395e-5, places=9)
        self.assertGreater(high["variance_rate"], high["shot"])
        self.assertTrue(0 < high["zero_exponent"] < high["rate"])
        for name in high:
            self.assertAlmostEqual(low[name]/high[name], 1., places=7)

    def test_domain_errors(self):
        for func, args in [(frequency_nodes, (0.,)), (screen_variance, (0., 1., 1.)),
                           (sphere_variance, (-1., 1.)), (slope_laws, (0., 1.)),
                           (oscillator_control, (240, 1., .05, 0.)),
                           (crossing_bounds, (240, .5, 0.))]:
            with self.assertRaises(ValueError):
                func(*args)


if __name__ == "__main__":
    unittest.main()
