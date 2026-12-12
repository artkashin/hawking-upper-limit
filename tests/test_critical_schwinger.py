import unittest

import numpy as np
from scipy.integrate import quad

from models.critical_schwinger import (
    constant_logs, curvature_shell, deep_coefficient, flrw_beta, log_mode,
    match_scalar, pulse_mode, scales_si, stationary,
)


class PairSupportTests(unittest.TestCase):
    def test_constant_statistics_and_log_tail(self):
        for spin in (True, False):
            mean, vacuum = constant_logs(2, spin)
            self.assertEqual(vacuum > mean, spin)
            self.assertAlmostEqual(np.exp(mean), (1+spin)*4*np.exp(-np.pi/2)/(2*np.pi)**3)
            self.assertLess(constant_logs(.001, spin)[0], -3000)

    def test_support_is_not_underflow(self):
        for spin in (False, True):
            for a in (.99, 1):
                rate = stationary(a, 1, spin)
                self.assertFalse(rate.open_channel)
                self.assertTrue(np.isneginf(rate.log_pairs))
            tail = stationary(1.05, 500, spin)
            self.assertTrue(tail.open_channel)
            self.assertTrue(np.isfinite(tail.log_pairs) and tail.log_pairs < -750)
            self.assertEqual(stationary(1.8, 1, spin).log_vacuum_decay >
                             stationary(1.8, 1, spin).log_pairs, spin)

    def test_deep_critical(self):
        for width in (.3, 1., 3.):
            for spin in (True, False):
                delta = 1e-7
                actual = stationary(1+delta, width, spin).log_pairs
                self.assertAlmostEqual(actual, stationary(1+delta, width, spin, 80).log_pairs, 10)
                self.assertAlmostEqual(np.exp(actual)/delta**3/deep_coefficient(width, spin),
                                       1., delta=4e-6)

    def test_scalar_matching(self):
        for w in (-.17, 0, .17):
            for width in (.3, 1):
                p, q = np.sqrt((1.5+np.array([w, -w]))**2-1.01)
                analytic = np.exp(log_mode(p, q, 1.5, width, False))
                self.assertAlmostEqual(match_scalar(1.5, width, w, .1)/analytic, 1., places=8)
        for profile in ("sauter", "linear", "smooth"):
            self.assertEqual(match_scalar(1.5, 1, .5, 0, profile), 0)
            self.assertEqual(match_scalar(1.5, 1, 0, 1.2, profile), 0)

    def test_temporal_sauter(self):
        slow, fast = (.15, 6), (.03, .4)
        counts = []
        for field, tau in (slow, fast):
            exact = (np.sinh(np.pi*field*tau**2)/np.sinh(np.pi*tau*np.hypot(1, field*tau)))**2
            counts.append(pulse_mode([(field, tau)]))
            self.assertAlmostEqual(counts[-1]/exact, 1., places=6)
        self.assertGreater(pulse_mode([slow, fast]), sum(counts))

    def test_cosmological_matching(self):
        for change, mass in [(1, 0), (0, 1), (1, 1)]:
            exact, actual = flrw_beta(.4, mass, change, .6)
            self.assertEqual(exact > 0, bool(mass*change))
            self.assertAlmostEqual(actual, exact, 12)

    def test_escape_ansatz(self):
        self.assertEqual(curvature_shell(2), 0.)
        self.assertAlmostEqual(quad(curvature_shell, 2, np.inf)[0], 2059/(170100*np.pi**2), 12)

    def test_units(self):
        scales = scales_si()
        self.assertAlmostEqual(scales["schwinger_at_planck_W"]/scales["planck_W"], 1.)
        self.assertAlmostEqual(scales["planck_microgram"], 21.76434, places=4)
        self.assertAlmostEqual(scales["twenty_microgram_J"]/1e9, 1.79751, places=5)
