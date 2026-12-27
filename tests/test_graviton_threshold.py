"""Phase 25 checks of exact recoil, the tidal model and its scope."""
from fractions import Fraction
from math import pi, sqrt
from functools import partial
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import beta
from sympy import Rational, exp, simplify, symbols
from sympy.physics.wigner import clebsch_gordan

from models.graviton_threshold import (
    DELTA, DISTANCE, ENDPOINT, kerr_control, charged_shape, coefficient, contact_width,
    cut_fraction, cycle, dressed_channels, endpoint_exact, even_witness,
    grid, mass_scan, mixing, radial_sum, return_control, rigorous_coefficient,
    spectrum, sturm)


class GravitonTests(unittest.TestCase):
    def test_kerr_is_conditional(self):
        for j in (2, 3, 4):
            edge = (j*(j+1))**.25
            self.assertEqual(kerr_control(.99*edge, j), 0.)
            m = 1.01*edge
            e = kerr_control(m, j)
            self.assertGreater(e, 0)
            self.assertAlmostEqual((m-e)**2-e**2, edge**2)

    def test_singlet(self):
        cg = [clebsch_gordan(2, 2, 0, m, -m, 0) for m in range(-2, 3)]
        self.assertEqual(cg, cg[::-1])
        self.assertEqual(sum(x*x for x in cg), 1)
        self.assertEqual(clebsch_gordan(0, 2, 0, 0, 0, 0), 0)

    def test_contact_and_recoil(self):
        self.assertAlmostEqual(contact_width(1, 1)*512*pi**3, 1/30)
        self.assertAlmostEqual(contact_width(1, 1e-6)/contact_width(1, 1e-7)/1e11, 1., 5)
        self.assertEqual(contact_width(1, 0), 0.)
        for f in (.1, .6, .9):
            def integrand(t):
                return t**4*sqrt((f*f-t)*((2-f)**2-t))
            width = quad(integrand, 0., f*f, epsabs=1e-30)[0]/(512*pi**3)
            self.assertAlmostEqual(width/contact_width(1, f), 1., 9)

    def test_floor_against_dalitz(self):
        # Integrate s^4 over the allowed daughter Dalitz triangle using E1.
        f = .4
        edge = f*(2-f)
        for floor in (.03, .15, .19, .199):
            def ds(e1):
                hi = (edge-2*e1)/(2-4*e1)
                lo = max(floor, edge/2-e1)
                if hi <= lo:
                    return 0.
                return ((2*(hi+e1)-edge)**5-(2*(lo+e1)-edge)**5)/10
            upper = (edge-2*floor)/(2-4*floor)
            norm = contact_width(1., f)*512*pi**3
            val = quad(ds, floor, upper, points=[edge/2-floor], epsabs=1e-20)[0]
            self.assertAlmostEqual(4*val/norm, cut_fraction(floor, f), 9)
        self.assertEqual(cut_fraction(f/2, f), 0.)

    def test_many(self):
        for count in (2, 4, 6, 128, 1024):
            k = even_witness(.25, .6, count)
            np.testing.assert_allclose(k.sum(axis=0), [.15, 0, 0, 0], atol=1e-15)
            np.testing.assert_allclose(k[:, 0], np.linalg.norm(k[:, 1:], axis=1))

    def test_exact_endpoint(self):
        r = symbols("r", positive=True)
        for shift, trial, rhs in [
                (Rational(1, 2), r**3+Rational(2, 3)*r**4, 2*r**3),
                (Rational(1, 8), -16*r**3-Rational(8, 3)*r**4-Rational(2, 3)*r**5,
                 r**3*(2-r))]:
            factor = exp(-r*(2*shift)**Rational(1, 2))
            u = trial*factor
            self.assertEqual(simplify(-u.diff(r, 2)/2+(3/r**2-1/r+shift)*u-rhs*factor), 0)
        self.assertEqual(endpoint_exact(), Fraction(-2375680, 2187))
        self.assertAlmostEqual(float(endpoint_exact())*sqrt(2), ENDPOINT)
        self.assertAlmostEqual(radial_sum(0), ENDPOINT, 8)

    def test_independent_solvers(self):
        for x in (0., .05, DELTA/2, DELTA):
            self.assertLess(abs(sturm(x)/grid(x)-1), 2e-6)
            self.assertAlmostEqual(spectrum(x), spectrum(DELTA-x), 14)
        val = coefficient()
        self.assertGreater(val, rigorous_coefficient())
        self.assertGreater(rigorous_coefficient(), 0.)
        self.assertLess(abs(coefficient(solver=partial(grid, step=.025))/val-1), 2e-6)
        with self.assertRaises(ValueError):
            sturm(-DISTANCE)

    def test_levels_and_cycles(self):
        d, g = .004, .001
        shift, p = mixing(d, g)
        levels, vectors = np.linalg.eigh([[-d, g], [g, 0]])
        self.assertAlmostEqual(shift, -levels[0])
        self.assertAlmostEqual(p, vectors[1, 0]**2)
        period = 2*pi/(levels[1]-levels[0])
        self.assertAlmostEqual(cycle(d, g, period/2), .2)
        self.assertLess(cycle(d, g, period), 1e-27)
        c = dressed_channels(d, g)
        self.assertAlmostEqual(c[0, 0]/coefficient(shift, p), 1.)
        self.assertGreater(c[0, 0], rigorous_coefficient(shift, p, .003))
        self.assertGreater(rigorous_coefficient(shift, p, .003), 0.)
        self.assertTrue((c > 0).all())
        with self.assertRaises(ValueError):
            dressed_channels(.004, .2)

    def test_rare_return_and_scaling(self):
        c = dressed_channels(.004, .001)
        def escaped(m):
            return return_control(m, .004, .001, c, 1)[0]
        self.assertGreater(escaped(.01), 0)
        self.assertAlmostEqual(escaped(.1)/escaped(.05)/2**20, 1.)
        self.assertAlmostEqual(mass_scan(.1, 1)[-1]/mass_scan(.05, 1)[-1]/2**25, 1.)
        self.assertEqual(return_control(.5, .004, 0., dressed_channels(.004, 0.), 10)[0], 0.)

    def test_charged_shape(self):
        for p in (3, 5):
            for e in (1.e-6, .001):
                ref = e**(2*p+3.5)*beta(p+1, p+1)*beta(1.5, 2*p+3)
                self.assertAlmostEqual(charged_shape(e, p)/ref, 1., 11)
