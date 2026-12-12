import unittest

import numpy as np
from scipy.integrate import quad

from models.evaporating_rays import (
    Collapse, crossing, greybody_table, radiating_exterior, weak_area,
)
from models.photon_budget import POWER_COEFF


class EvaporationTests(unittest.TestCase):
    def test_crossing(self):
        g = greybody_table()
        root = crossing(np.sqrt(2*POWER_COEFF), g)
        self.assertAlmostEqual(root["canonical"], 1.)
        self.assertIsNone(root["integrated"])
        self.assertGreater(root["radiation"]["schwarzschild"], 1.)
        self.assertLess(root["radiation"]["recoil"], 1e-18)
        large = crossing(10., g)
        self.assertAlmostEqual(large["integrated"]/large["canonical"], 1, delta=1e-6)
        self.assertGreater(large["drift"]["recoil"], large["radiation"]["recoil"])

    def test_inverse(self):
        g = np.geomspace(1e-7, 1e6, 51)
        A = weak_area(g, 4)
        np.testing.assert_allclose(A-4-4*np.log(A/4), g, rtol=2e-9, atol=1e-14)
        with self.assertRaises(ValueError):
            weak_area(0., 1.)

    def test_initial_vacuum_and_constraints(self):
        c = Collapse()
        self.assertAlmostEqual(c.geometry(.5, -50.), 25)
        # H_Xy = -1 and H_XX = a/X² away from the impulse
        def H(x, y):
            A = c.geometry(x, y)
            return A-c.a*np.log(A)
        x, y, h = 2., -16., .001
        self.assertAlmostEqual((H(x+h, y+h)-H(x-h, y+h)-H(x+h, y-h)+H(x-h, y-h))
                               /(4*h*h), -1, places=6)
        self.assertAlmostEqual((H(x+h, y)-2*H(x, y)+H(x-h, y))/h**2, c.a/x**2, places=6)

    def test_dilaton_expansions(self):
        c = Collapse()
        for u in (2., 4., 7.):
            ray = c.tube(u, np.array([.5, 1., 2., 10.]))
            np.testing.assert_array_equal(np.sign(ray["plus"]), [-1, 0, 1, 1])
            self.assertLess(max(ray["minus"]), 0)
            self.assertLess(ray["Tvv"][1], 0)
        self.assertLess(c.tube(5., 1.)["area"], c.tube(2., 1.)["area"])

    def test_outgoing_balance(self):
        for c in (Collapse(), Collapse(((1., 8.), (1.5, 4.)))):
            stop = c.end-.5
            integral = quad(lambda t: c.radiation(t)[0], -np.inf, stop)[0]
            self.assertAlmostEqual(c.radiation(stop)[1]+integral, c.mass, places=9)
            self.assertAlmostEqual(c.radiation(c.end-1e-8)[1],
                                   -c.a*(1-np.exp(-c.mass/c.a)), places=6)
            self.assertGreater(c.tube(2., 1.)["local"], c.radiation(2.)[0])
            self.assertLess(abs(c.tube(2., 1e5)["local"]-c.radiation(2.)[0]), .0002)

    def test_convergence(self):
        c = Collapse()
        errors = []
        for n in (32, 64):
            u = np.linspace(.1, c.end-.5, n+1)
            rk = c.advance_tube(u, 1.)
            errors.append(max(abs(rk[:, 0]-c.tube(u, 1.)["area"])))
        self.assertLess(errors[-1], errors[0]/10)
        self.assertLess(max(abs(c.evolve(u, 2, 20, 128)-c.tube(u, 20)["area"])), .001)

    def test_exterior_energy(self):
        m, t = 100., 1400.
        r = np.linspace(300., 2000., 200)
        d = radiating_exterior(r, t, m, duration=800.)
        self.assertTrue(np.all(np.diff(d["enclosed"]) >= 0))
        self.assertTrue(np.all(d["plus"] > 0) and np.all(d["minus"] < 0))
        shell = quad(lambda x: radiating_exterior(x, t, m, duration=800.)["flux"],
                     300., 2000., points=[600, 1400])[0]
        self.assertAlmostEqual(shell, d["emitted"][0], places=14)
        self.assertAlmostEqual(shell+d["enclosed"][0], m, places=12)

    def test_no_terminal_extrapolation(self):
        c = Collapse()
        with self.assertRaises(ValueError):
            c.radiation(c.end)
        with self.assertRaises(ValueError):
            c.tube(-3., 1.)
        with self.assertRaises(ValueError):
            Collapse(((1., 1.), (5., 2.)))
