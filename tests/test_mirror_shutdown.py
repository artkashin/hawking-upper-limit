import unittest
from math import pi
import numpy as np
from models.mirror_shutdown import (K, vacuum, integrate_vacuum, kernel,
                                    response, transparent, induced, formal_pole,
                                    internal)
from models.micro_waves import scales, spin2, RING
from models.semiclassical import M_PLANCK


class MirrorTests(unittest.TestCase):
    def test_exact_balance_and_ode(self):
        for m in (.01, 1., 100.):
            for b in (.01, .5, .99):
                t, (w, a, e, u, v) = integrate_vacuum(m, -b*m/K)
                W, acc, f, dressed = vacuum(m, -b*m/K, t)
                np.testing.assert_allclose(w, W, rtol=1e-9)
                np.testing.assert_allclose(a, acc, rtol=1e-9)
                np.testing.assert_allclose((e+dressed)/m, 1-b, atol=1e-10)
                self.assertTrue(np.all(f > 0))
                self.assertGreater(v[-1], 0.)

    def test_branches(self):
        self.assertEqual(vacuum(K, -1., 5)[2], 0)
        self.assertEqual(vacuum(K, 0., 1)[0], 1)
        self.assertLess(vacuum(K, -1.01, 1)[3], 0)
        with self.assertRaises(ValueError):
            vacuum(K, .1, 3)

    def test_kernel_vs_complex_log(self):
        for omega in (.1, 1., 10.):
            rates, masses = kernel(omega, 128)
            for s in omega*np.array([1.e-6, .2, 1j, .7+2j, 100]):
                self.assertAlmostEqual(masses@(s/(s+rates)), response(s, omega), 11)
            self.assertAlmostEqual(response(1e-7*omega, omega)/(1e-7*omega), 2*K, 7)

    def test_poles(self):
        for omega in (.25, 1., 4.):
            mu = induced(omega)
            self.assertIsNone(formal_pole(2*mu, omega))
            self.assertIsNone(formal_pole(mu, omega))
            for ratio in (.1, .5, .99):
                pole = formal_pole(mu*ratio, omega)
                self.assertAlmostEqual(response(pole, omega)/mu, ratio, 10)
            with self.assertRaises(ValueError):
                transparent(.5*mu, omega)

    def test_passive_pulse(self):
        d = transparent(300, 1., n=16)
        np.testing.assert_allclose(d['work'], d['loss']+d['stored'], atol=3e-15)
        self.assertGreater(d['loss'][-1], 0)
        self.assertLess(d['power'][-1], 1e-13*d['power'][200])
        self.assertAlmostEqual(d['momentum'][-1], .3, 10)
        self.assertAlmostEqual(d['v'][-1], .001, 12)
        self.assertGreater(d['loss'][-1], d['loss'][200])

    def test_conversion_and_exits(self):
        np.testing.assert_allclose(internal(pi/2), [0, 1, 0, 0], atol=1e-14)
        np.testing.assert_allclose(internal(pi), [1, 0, 0, 0], atol=1e-14)
        p = internal(pi, radiation=.01, fragments=.02)
        self.assertAlmostEqual(p.sum(), 1)
        self.assertGreater(p[2], 0)
        self.assertAlmostEqual(p[3], 2*p[2])
        self.assertEqual(internal(pi, fragments=.01)[2], 0)

    def test_wave_scaling(self):
        r, f, length, frac = scales(100*M_PLANCK)
        self.assertAlmostEqual(length/r, pi/RING)
        self.assertAlmostEqual(frac*100**2, RING)
        self.assertAlmostEqual(scales(1.)[1]/scales(2.)[1], 2.)

    def test_spin_two(self):
        soft = spin2(.001)[0]
        self.assertAlmostEqual(np.log2(spin2(.002)[0]/soft), 6, delta=.01)
        t, r = spin2(2*RING)
        self.assertLess(abs(1-r-t), 1e-7)
        self.assertTrue(.3 < t < .7)
