"""Independent identities, domain checks and convergence for Phase 22."""
import unittest

import numpy as np
from sympy import Rational, symbols

from models.counterstream import (FITS, Packet, capture_threshold, certificate, optical_budget,
                                  outgoing_history, potential, projection, shell_crossing,
                                  stress, thermal_channels)


class CounterstreamTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = np.loadtxt("results/phase4/greybody.csv", delimiter=",", skiprows=1)

    def test_exact_conservation_and_regular_horizon(self):
        z = symbols("z")
        for values in FITS.values():
            a = [Rational(str(x)) for x in values]
            rho, P, p, f, q = stress(z, a)
            self.assertEqual((-rho+P+2*p-a[0]*z**4*(1-z)).expand(), 0)
            self.assertEqual((-z*(1-z)*P.diff(z)+z*(rho-P)/2-2*(1-z)*p).expand(), 0)
            self.assertGreater(f, 0)
            self.assertEqual((q+4*f).subs(z, 1), 0)
            self.assertEqual(q.diff(z).subs(z, 1), 0)

    def test_sign_certificates(self):
        for name in FITS:
            cert = certificate(name)
            radial = list(map(Rational, cert["minus_Q_over_z"]))
            tangent = list(map(Rational, cert["minus_tangent_inner"]))
            self.assertGreaterEqual(min(radial), 0)
            self.assertGreater(radial[-1], 0)
            self.assertGreater(min(tangent), 0)
            if name == "Maxwell-2018":
                self.assertGreater(min(radial), 9)
                self.assertGreater(min(tangent), 2)

    def test_angular_domain_is_essential(self):
        a = FITS["Maxwell-2018"]
        z = np.linspace(2/3, 1, 200)[:, None]
        s = np.linspace(0, 1, 91)
        self.assertLess(projection(z, s, a).max(), -2)
        self.assertGreater(projection(2/30, 0., a), 0)
        np.testing.assert_allclose(projection(z, 1., a), stress(z, a)[-1])

    def test_affine_scaling(self):
        for name in FITS:
            first = optical_budget(name, 2/3, 100)
            self.assertLess(first, 0)
            self.assertAlmostEqual(first/optical_budget(name, 2/3, 300), 9)
            self.assertLess(optical_budget(name, .9, 100), first)

    def test_barrier_peak(self):
        q = 1.5+np.log(.5)
        for ell in [1, 2]:
            peak = potential(q, ell)
            self.assertAlmostEqual(peak, 4*ell*(ell+1)/27)
            self.assertTrue(np.all(potential(q+np.array([-1., 1.]), ell) < peak))

    def test_time_domain_and_independent_frequency_domain(self):
        packet = Packet()
        forecast = packet.forecast(self.table)
        errors = []
        for h in (.2, .1):
            wave = packet.wave(h)
            t = wave["time"]
            inner, outer = np.trapezoid(wave["signed"], t, axis=0)
            back = np.trapezoid(wave["returning"], t)
            self.assertLess(wave["energy_error"], 1e-10)
            self.assertAlmostEqual(inner, outer, places=7)
            self.assertAlmostEqual(outer+back, 1., places=4)
            self.assertTrue(.7 < back < .8)
            errors.append(abs(outer-forecast))
        self.assertLess(errors[1], 2e-4)
        self.assertGreater(errors[0]/errors[1], 3.5)

    def test_multipole_subtraction_does_not_converge(self):
        a, b = thermal_channels(1, self.table)
        c, d = thermal_channels(9, self.table)
        self.assertAlmostEqual(c/a, 33.)
        self.assertTrue(1 < d/b < 1.03)
        self.assertAlmostEqual(d, 3.364e-5, places=8)

    def test_crossing_four_wedges(self):
        m, o, i = 8., 1., 1.
        for r in (17., 18., 19., 21.):
            x = shell_crossing(m, o, i, r)
            self.assertAlmostEqual((r-2*m)*(r-2*x["after"]), (r-2*(m-o))*(r-2*(m+i)))
            self.assertEqual(x["trapped"], r < 18.)
            self.assertEqual(x["outgoing_jump"] > 0, r > 18.)
            self.assertEqual(x["exterior"], 9.)

    def test_positive_control_linear_limit_and_delay(self):
        t = np.linspace(0., 12., 601)
        f = np.ones_like(t)
        fraction = 1e-5
        for delay in (0., 4.):
            expected = 2*np.exp(-delay/2)*(1-np.exp(-6))/12
            out = capture_threshold(t, f, fraction, delay)
            self.assertAlmostEqual(out["linear"]/fraction, expected, places=9)
            self.assertAlmostEqual(out["threshold"]/fraction, expected, places=5)

    def test_capture_forward_bracket(self):
        t = np.linspace(0., 12., 601)
        f = np.exp(-(t-6)**2)
        fraction = .02
        result = capture_threshold(t, f, fraction)
        crit = result["threshold"]
        self.assertTrue(result["linear"] < crit < result["upper"])
        self.assertTrue(0 < crit < fraction)
        self.assertIsNotNone(outgoing_history(t, f, fraction, .9*crit)["hit"])
        outer = outgoing_history(t, f, fraction, 1.1*crit)
        self.assertIsNone(outer["hit"])
        self.assertGreater(outer["end_gap"], fraction)

    def test_control_domains(self):
        with self.assertRaises(ValueError):
            shell_crossing(8., 1., 1., 16.)
        with self.assertRaises(ValueError):
            optical_budget("Maxwell-2018", 1., 100.)
        with self.assertRaises(ValueError):
            capture_threshold(np.arange(4), -np.ones(4), .01)
        with self.assertRaises(ValueError):
            thermal_channels(0, self.table)


if __name__ == "__main__":
    unittest.main()
