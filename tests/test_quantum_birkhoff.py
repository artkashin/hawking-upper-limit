"""Checks on the Phase 27 observables, response order and four-body continuum."""
import unittest
from itertools import permutations
from math import pi
import numpy as np
from scipy.spatial.transform import Rotation
from models.quantum_birkhoff import (
    GAP, H, K, DIRICHLET, PRE, brute_tensor, factorized, four_amplitudes,
    four_width, ladder, lens_shape, output_density, pair_bridge, phase_distance,
    projected_channel, ray_integral, relational_clock, response_span,
    response_word, scalar_defect, simplex, tensor_norm, width_bounds)


class BirkhoffTests(unittest.TestCase):
    def test_deflection(self):
        for lam in (4, 8, 13):
            for impact in (1.01, 1.5, 2., 10.):
                self.assertAlmostEqual(lens_shape(lam, impact), ray_integral(lam, impact), 12)
        self.assertGreater(lens_shape(4, 2), lens_shape(8, 2))
        a = (lens_shape(4, 500)-lens_shape(8, 500))*500**2
        self.assertAlmostEqual(a, 2/6.5-2/10.5, 5)

    def test_so3_covariance(self):
        # Orthonormal real traceless symmetric tensors.
        basis = [np.diag([1., -1., 0.])/np.sqrt(2), np.diag([1., 1., -2.])/np.sqrt(6)]
        for i, j in ((0, 1), (0, 2), (1, 2)):
            b = np.zeros((3, 3))
            b[i, j] = b[j, i] = 1/np.sqrt(2)
            basis.append(b)
        r = Rotation.from_rotvec([.31, -.72, .11]).as_matrix()
        d = np.array([[np.sum(x*(r@y@r.T)) for y in basis] for x in basis])
        e, q = ladder(4)
        u = np.eye(len(e))
        u[1:6, 1:6] = u[7:12, 7:12] = d
        np.testing.assert_allclose(u@np.diag(e)@u.T, np.diag(e), atol=1e-14)
        for i in range(5):
            np.testing.assert_allclose(u@q[i]@u.T, np.einsum('j,jkl->kl', d[:, i], q), atol=1e-14)

    def test_response_order(self):
        for n in range(2, 21, 2):
            e, q = ladder(n)
            self.assertEqual(response_span(e, q)[0], n)
            self.assertEqual(response_word(e, q, [1]*n, np.zeros(n))[0, 1], 1)
        self.assertEqual(response_span(*factorized()), (None, 6))

    def test_frequency_degeneracy_and_breaking(self):
        e, q = ladder(4)
        for t in (0., .1, 2., 7.):
            for i in range(5):
                m = response_word(e, q, [i, i], [.2, t])
                np.testing.assert_allclose(m, np.eye(2)*np.exp(-1j*H*(t-.2)), atol=1e-14)
        e[1:6] += .1
        self.assertEqual(response_span(e, q)[0], 2)
        with self.assertRaises(ValueError):
            response_span(e+.003, q)

    def test_fourth_moment(self):
        e, q = ladder(4)
        u = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
        for n in range(1, 4):
            self.assertLess(scalar_defect(response_word(e, q, [0]*n, np.arange(n)*.32)), 1.e-14)
        m = response_word(e, q, [0]*4, np.zeros(4))
        np.testing.assert_allclose(u@m@u.T, np.diag([3., 1.]), atol=1e-14)

    def test_dirichlet(self):
        y, w = simplex(6)
        np.testing.assert_allclose(y.sum(axis=1), 1.)
        np.testing.assert_allclose(w@y, .25)
        self.assertAlmostEqual(w @ (y[:, 1]*y[:, 3]), 6**2/(24*25))
        self.assertAlmostEqual(w @ y[:, 2]**2, 6*7/(24*25))

    def test_ordered_bound_state_propagators(self):
        # Evaluate the full matrix product without using the pairing formula.
        e, q = ladder(4)
        w = GAP*np.array([.05, .2, .3, .45])
        coef = four_amplitudes(w)
        for indices, expected in [([1, 1, 2, 2], coef[0]), ([1, 2, 1, 2], coef[1]),
                                  ([1, 2, 2, 1], coef[2]), ([1]*4, sum(coef)),
                                  ([0, 1, 2, 3], 0.)]:
            amplitude = 0.
            for perm in permutations(range(4)):
                state = np.eye(len(e))[0]
                energy = e[0]
                for i in perm[:3]:
                    energy -= w[i]
                    state = (q[indices[i]] @ state)/(e-energy)
                amplitude += (q[indices[perm[3]]] @ state)[-1]
            self.assertAlmostEqual(amplitude, expected, 12)

    def test_bose_sum(self):
        z = GAP*np.array([.08, .11, .38, .43])
        ref = brute_tensor(z)
        for perm in permutations(z):
            self.assertAlmostEqual(tensor_norm(four_amplitudes(perm))/ref, 1., 13)

    def test_positive_width(self):
        for gap in (.01, .1, .7, 1.4):
            lo, hi = width_bounds(gap)
            value = four_width(gap)
            self.assertGreater(lo, 0)
            self.assertLess(lo, value)
            self.assertLess(value, hi)
            self.assertAlmostEqual(value/four_width(gap, order=22), 1., 11)
        soft = PRE*DIRICHLET*105*(8/(H*H*K))**2
        self.assertAlmostEqual(four_width(1e-6)/(1e-6**23*soft), 1., 5)
        self.assertGreater(pair_bridge(), 0.)
        with self.assertRaises(ValueError):
            four_width(H)

    def test_packet_readout(self):
        for p in (0., .0001, .25, 1.):
            for sign in (-1, 1):
                rho = output_density(p, sign)
                np.testing.assert_allclose(projected_channel(p, 0 if sign == 1 else pi), rho, atol=1e-15)
                self.assertAlmostEqual(np.trace(rho), 1.)
                self.assertGreaterEqual(np.linalg.eigvalsh(rho)[0], -1e-15)
                self.assertAlmostEqual(rho[1, 1], p/2)
            self.assertAlmostEqual(phase_distance(p), np.sqrt(p))
            self.assertEqual(phase_distance(p, 0.), 0)

    def test_relational_clock(self):
        for angle in (.0, .35, pi/2, pi):
            prob, compact = relational_clock(angle)
            self.assertAlmostEqual(prob, .5)
            self.assertAlmostEqual(compact, np.cos(angle/2)**2)
            self.assertAlmostEqual(compact+relational_clock(angle, -1)[1], 1.)
