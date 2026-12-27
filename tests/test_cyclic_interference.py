"""Phase 26. Check exact symmetry, outgoing poles, two-graviton overlaps and cuts."""
import unittest
from math import pi, factorial
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from sympy import Matrix, symbols

from models.cyclic_interference import (
    B, V, G, T, chain, cross_level, doublet_pair, evolve, fixed_residual,
    invariant_dim, leading_width, lindblad, local, one_minus_sinc, oscillation,
    outgoing, pulse_floor, resonance, small_separation, spatial_residual,
    spectral_residual, tidal_vector, tt_weight)
from models.graviton_threshold import PREF, grid


class CyclicTests(unittest.TestCase):
    def test_exact_observability(self):
        v, g, e, b, d = symbols("v g e b d")
        h = Matrix([[d, g, 0], [g, -d, e], [0, e, b]])
        l = Matrix([[0, 0, v]])
        o = Matrix.vstack(l, l*h, l*h*h)
        self.assertEqual(o.det().expand(), -v**3*e**2*g)
        self.assertEqual(o.subs(e, 0).rank(), 1)
        self.assertEqual(invariant_dim(local(), [[0, 0, V], [0, 0, 1j]]), 2)
        self.assertEqual(invariant_dim(local(), [[0, 0, V], [0, .05, 0]]), 0)

    def test_lab_basis_two_identical_ports(self):
        u = np.eye(3)
        u[1:, 1:] = np.array([[1, 1], [-1, 1]])/np.sqrt(2)
        h = u@local()@u.T
        c = np.array([1., 0, 0])
        for t in (0., T/8, T/2, T, 3*T):
            a = expm(-1j*h*t)@c
            self.assertAlmostEqual(abs(a[1]+a[2]), 0.)
            self.assertAlmostEqual(2*abs(a[1])**2, np.sin(G*t)**2)
        self.assertAlmostEqual(abs((expm(-1j*h*T/2)@c)[1]), 1/np.sqrt(2))

    def test_unitary_lead(self):
        t, p, a, _ = chain(0., 128, end=3*T)
        np.testing.assert_allclose(p[:, 1], np.sin(t*G)**2, atol=1e-12)
        self.assertEqual(max(a), 0.)
        _, p, a, e = chain(.04, 128, end=3*T)
        _, _, far, _ = chain(.04, 256, end=3*T)
        np.testing.assert_allclose(far, a, atol=1e-11)
        self.assertGreater(a[-1], .01)
        self.assertLess(np.ptp(e), 1e-12)
        np.testing.assert_allclose(p.sum(axis=1)+a, 1., atol=1e-12)

    def test_poles(self):
        for sign in (-1, 1):
            for eps in (.0001, .01, .1):
                z = resonance(eps, sign)
                m = z*np.eye(3)-local(eps)
                m[2, 2] -= V**2*outgoing(z)
                self.assertLess(abs(np.linalg.det(m)), 1e-14)
                self.assertLess(z.imag, 0.)
            self.assertAlmostEqual(-2*resonance(.0001, sign).imag/1e-8,
                                   leading_width(sign), delta=2e-6)

    def test_phase_and_which_path(self):
        for r in (0., .3, 1.):
            a = np.array([1., 0])
            b = np.array([r, np.sqrt(1-r*r)])
            for angle in (.0, .7, pi):
                val = np.linalg.norm(a-b*np.exp(1j*angle))**2/2
                self.assertAlmostEqual(val, fixed_residual(angle, r))
            self.assertAlmostEqual(spectral_residual(a, b), 1-r, delta=1e-13)
        self.assertAlmostEqual(spectral_residual(a, 1j*a), 0., delta=1e-14)

    def test_exponential_and_probability(self):
        for param in ({}, {'error':.01}, {'kappa':.001}, {'direct':.001}):
            gen = lindblad(**param)
            self.assertLess(max(abs(gen[[0, 4, 8, 9]].sum(axis=0))), 1e-15)
            p = np.array([evolve(gen, n*T) for n in (1, 10, 100, 1000)])
            self.assertLess(max(abs(p.sum(axis=1)-1)), 1e-11)
            if param:
                self.assertTrue(np.all(np.diff(p[:, 3]) > 0))
            else:
                self.assertEqual(max(abs(p[:, 3])), 0.)

    def test_delay_integral(self):
        for k in (2, 8):
            def density(x):
                return x**(k-1)*np.exp(-x)/factorial(k-1)
            for delay in (.2, 2*pi):
                value = sum((1, 1j)[j]*quad(density, 0, np.inf, weight=f, wvar=delay/k)[0]
                            for j, f in enumerate(('cos', 'sin')))
                self.assertAlmostEqual(pulse_floor(delay, k), 1-abs(value), places=8)

    def test_polarization_trace(self):
        def tensors(v, w):
            return [(np.outer(v, v)-np.outer(w, w))/np.sqrt(2),
                    (np.outer(v, w)+np.outer(w, v))/np.sqrt(2)]
        a = tensors([1, 0, 0], [0, 1, 0])
        for x in np.linspace(-1, 1, 17):
            b = tensors([x, 0, np.sqrt(1-x**2)], [0, 1, 0])
            self.assertAlmostEqual(sum(np.sum(s*t)**2 for s in a for t in b), tt_weight(x))

    def test_spatial_resolution(self):
        data = tidal_vector()
        self.assertEqual(spatial_residual(0., data), 0)
        self.assertAlmostEqual(spatial_residual(1e-8, data)/1e-16, small_separation(data))
        self.assertAlmostEqual(one_minus_sinc(1.e-10)/1.e-20, 1/6)
        for z in (.1, 1., 10.):
            self.assertGreater(spatial_residual(z, data), 0.)
            self.assertLess(spatial_residual(z, data), 2.)

    def test_frequency_overlap(self):
        for method in ({}, {'solver': grid}):
            a = tidal_vector(**method)[1]
            b = tidal_vector(.01, **method)[1]
            self.assertEqual(spectral_residual(a, a), 0.)
            self.assertAlmostEqual(spectral_residual(a, b), 1.58874e-5, delta=1.e-10)

    def test_pair_transition_from_cycle(self):
        for d in (0., .1, .7):
            h = local(detuning=d)[:2, :2]
            e, u = np.linalg.eigh(h)
            gap, contrast, sq = oscillation(d)
            self.assertAlmostEqual(abs(u[1, 0]*u[1, 1])**2, sq)
            self.assertAlmostEqual(contrast, 4*sq)
            self.assertAlmostEqual(cross_level(d, G, 1, 1), 0.)
            self.assertEqual(doublet_pair(1., 1., qd=-1., detuning=d), 0.)
            self.assertGreater(doublet_pair(1., 1.0001, detuning=d), 0.)
            def amp(x):
                return 1/(1+x)+1/(1+gap-x)
            q = quad(lambda x: (x*(gap-x))**5*amp(x)**2, 0, gap)[0]
            self.assertAlmostEqual(doublet_pair(1., 1., qc=0., detuning=d)/(PREF*sq*q), 1., 10)
