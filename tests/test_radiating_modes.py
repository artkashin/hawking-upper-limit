import unittest

import numpy as np

from models.radiating_modes import core, harmonics, outgoing_ratio, potential, time_check


class RadialModes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s = core(90, .15)
        cls.modes = cls.s.spectrum(3)

    def test_self_consistency_and_virial(self):
        s = self.s
        self.assertAlmostEqual(s.h*(s.u@s.u), 1)
        self.assertLess(s.residual, 1e-11)
        self.assertAlmostEqual(s.field[-1]*s.r[-1], -1.)
        self.assertTrue(np.all(np.diff(s.field) >= -1e-12))
        kinetic = .5*np.sum(np.diff(np.r_[0., s.u, 0.])**2)/s.h
        grav = .5*s.h*s.field@(s.u*s.u)
        self.assertAlmostEqual(s.energy, kinetic+2*grav, places=10)
        self.assertLess(abs(2*kinetic+grav), 1e-4)

    def test_spectrum_and_phase(self):
        s = self.s
        for (omega, a, b), target in zip(self.modes, (.290, .513, .585)):
            self.assertAlmostEqual(.692*omega/abs(s.energy), target, delta=.001)
            self.assertLess(abs(s.u@(a+b)), 1e-8)
            self.assertAlmostEqual(s.h*(a+b)@(a+b), 1.)
            self.assertGreater(np.max(abs(b)), .001)
            v = potential(s.r, s.u*(a+b))
            for vec, freq in [(a, omega), (b, -omega)]:
                error = (-.5*np.diff(np.r_[0., vec, 0.], 2)/s.h**2
                         +(s.field-s.energy-freq)*vec+v*s.u)
                self.assertLess(max(abs(error)), 2e-7)

    def test_perturbative_current(self):
        for mode, order in zip(self.modes, (3, 2)):
            terms = harmonics(self.s, mode)
            self.assertEqual(len(terms), order-1)
            for term in terms[:-1]:
                self.assertEqual(term["flux"], 0.)
                self.assertLess(term["energy"], 0.)
            last = terms[-1]
            self.assertGreater(last["energy"], 0.)
            self.assertGreater(last["flux"], 1e-5)
            self.assertAlmostEqual(last["flux"], last["work"], 10)
            self.assertLess(last["residual"], 1e-9)
            self.assertLess(max(abs(last["current"][self.s.r > 40]/last["flux"]-1)), 1e-6)

    def test_cut_and_step_sensitivity(self):
        coarse = core(72, .3, width=6)
        for fine, rough in zip(self.modes[:2], coarse.spectrum()):
            flux = harmonics(self.s, fine)[-1]["flux"]
            far = harmonics(self.s, fine, 24)[-1]["flux"]
            self.assertLess(abs(flux/far-1), .001)
            self.assertLess(abs(fine[0]/rough[0]-1), .01)
            self.assertGreater(harmonics(coarse, rough)[-1]["flux"], 0.)

    def test_boundary_sign(self):
        self.assertGreater(outgoing_ratio(self.s.r, .1).imag, 0)
        self.assertLess(abs(outgoing_ratio(self.s.r, -.1)), 1.)
        with self.assertRaises(ValueError):
            outgoing_ratio(self.s.r, 0.)

    def test_short_time_conservation(self):
        _, history, prediction = time_check(self.s, self.modes[0], radius=120, periods=.25)
        self.assertLess(max(abs(history[:, 1]-1)), 1e-10)
        self.assertLess(max(abs(history[:, 2]-history[0, 2])), 1e-7)
        self.assertLess(max(abs(history[:, 0]-prediction)), .0002)
