import unittest

import numpy as np
from scipy.integrate import simpson

from models.recollapse import (
    Conversion, discharge, dust_shell, homogeneous_flow, leakage_logs, open_center,
    pair_budget, roberts,
)


class RecollapseTests(unittest.TestCase):
    def test_spectral_flow(self):
        times = np.linspace(0, 2*np.pi, 81)
        data = homogeneous_flow(times)
        np.testing.assert_allclose(data["electric"]**2/2+data["matter"], .5)
        np.testing.assert_allclose(data["current"], np.sin(times), atol=1e-14)
        self.assertAlmostEqual(data["pairs"][20], 1/(2*np.sqrt(np.pi)))
        self.assertAlmostEqual(data["pairs"][-1], 0.)

    def test_screening_and_images(self):
        times = np.linspace(0, 60, 601)
        target = open_center(times)
        small = discharge(times, length=40)
        large = discharge(times)
        np.testing.assert_allclose(large["total"], np.sqrt(np.pi), atol=2e-14, rtol=0)
        np.testing.assert_allclose(large["center"], target, atol=1e-11)
        self.assertGreater(np.max(abs(small["center"]-target)), .05)
        self.assertLess(min(large["field"]), .01)
        self.assertAlmostEqual(large["interior"][0]-large["interior"][-1],
                               simpson(large["flux"], x=times), delta=2e-5)

    def test_multiplicity(self):
        for count in (1, 2, 3):
            p = pair_budget(10, 3, count, 1, 1, .2)
            self.assertAlmostEqual(2*count*np.hypot(p, 1)+3+1-.2, 10)
        self.assertIsNone(pair_budget(10, 3, 4, 1, 1, .2))
        self.assertEqual(pair_budget(6, 0, 3, 1, 0, 0), 0)

    def test_shell_branches(self):
        for mu in (.9, 1.15):
            speed, turn = dust_shell(1, mu, 3)
            self.assertAlmostEqual(mu*np.hypot(speed, 1)-mu**2/6, 1)
            if mu > 1:
                self.assertGreater(turn, 3)
                self.assertAlmostEqual(mu-mu**2/(2*turn), 1)
            else:
                self.assertIsNone(turn)
        with self.assertRaises(ValueError):
            dust_shell(1, 1.15, 5)

    def test_trapping(self):
        for p, u, trapped in [(.8, -.32, False), (1.2, -.6, False), (1.2, -.32, True)]:
            r, mass, a, b = roberts(p, u, 1)
            self.assertAlmostEqual(1-2*mass/r, -r**2*a*b)
            self.assertEqual(a < 0 and b < 0, trapped)
        p = 1.2
        radius, mass, a, _ = roberts(p, 1-p*p, 1)
        self.assertAlmostEqual(mass, p*np.sqrt(p**2-1)/4)
        self.assertAlmostEqual(radius, 2*mass)
        self.assertEqual(a, 0)

    def test_infinite_spectrum(self):
        times = np.linspace(0, 20, 101)
        for model, count in [(Conversion(), 0), (Conversion(.48, .18, (0., .32)), 2),
                             (Conversion(couplings=(.35, .35)), 1)]:
            amps, atoms = model.spectral(times)
            self.assertEqual(len(atoms), count)
            np.testing.assert_allclose(amps, model.finite(times, 96)["local"], atol=1e-10, rtol=0)
            if count == 2:
                self.assertTrue(0 < atoms[0][0] < atoms[1][0] < 1)
                self.assertTrue(.99 < sum(w for _, w in atoms) < 1)
        self.assertLess(Conversion().resonance()[1], 0)

    def test_energy_and_boundary(self):
        times = np.linspace(0, 36, 721)
        model = Conversion()
        data = model.finite(times, 96)
        np.testing.assert_allclose(data["norm"], 1., atol=1e-11, rtol=0)
        np.testing.assert_allclose(data["energy"], 3., atol=1e-10, rtol=0)
        self.assertAlmostEqual(data["outside"][-1], simpson(data["current"], x=times), places=8)
        short = model.finite(times, 16, cut=6)
        self.assertGreater(np.max(abs(short["local"]-data["local"])), .8)

    def test_dark_eigenvector(self):
        times = np.linspace(0, 8, 41)
        dark = np.array([1., -1.])/np.sqrt(2)
        data = Conversion(couplings=(.35, .35)).finite(times, 60, initial=dark)
        np.testing.assert_allclose(data["local"], np.exp(-2.65j*times[:, None])*dark, atol=1e-12)
        np.testing.assert_allclose(data["current"], 0, atol=1e-14)

    def test_leakage(self):
        n = np.arange(1., 1001)
        np.testing.assert_allclose(np.exp(leakage_logs(1/(n+1)**2)), (n+2)/(2*(n+1)))
        np.testing.assert_allclose(np.exp(leakage_logs(1/(n+1))), 1/(n+1))
        self.assertTrue(np.isneginf(leakage_logs([0, 1])[-1]))
        self.assertTrue(np.isfinite(leakage_logs(n*0+.99)[-1]))
        with self.assertRaises(ValueError):
            leakage_logs([-1])
