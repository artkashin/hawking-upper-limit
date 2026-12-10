import unittest

import numpy as np
from scipy.integrate import simpson

from models.geometric_sectors import (
    axial_flux_moments,
    oscillator_response,
    outgoing_vaidya,
    reactivation_evolution,
    reactivation_hamiltonian,
    two_body_cm,
)


class GeometricSectorTests(unittest.TestCase):
    def test_vaidya_balance_and_convergence(self):
        errors = []
        for intervals in (8, 16, 32, 64):
            u = np.linspace(0, 1, intervals + 1)
            mass, flux = outgoing_vaidya(u)
            assert np.all(np.diff(mass) <= 0)
            assert np.all(flux >= 0)
            errors.append(abs(simpson(flux, x=u) - (mass[0] - mass[-1])))
        np.testing.assert_allclose(np.array(errors[:-1]) / errors[1:], 16, rtol=1e-8)
        np.testing.assert_array_equal(outgoing_vaidya([-1, 2]), [[2, 0.75], [0, 0]])


    def test_charges_angular_moments_and_quadrature_order(self):
        for order in (12, 24, 48):
            sphere, beams = axial_flux_moments(8, order)
            np.testing.assert_allclose(sphere, [1] + [0] * 8, atol=1e-13)
            np.testing.assert_array_equal(beams, [1, 0, 1, 0, 1, 0, 1, 0, 1])


    def test_conservative_response_and_regulator_scaling(self):
        eta = np.array([1e-4, 1e-6, 1e-8])
        np.testing.assert_allclose(oscillator_response(0, 1, 1, eta).real, 2, rtol=1.1e-8)
        subgap = oscillator_response(0.5, 1, 1, eta).imag
        assert np.all(subgap > 0)
        np.testing.assert_allclose(subgap / eta, 1 / 0.5**2 - 1 / 1.5**2, rtol=5e-8)


    def test_reactivation_reversible_and_unitary_in_one_model(self):
        coupling = 0.1
        free = np.diag([1, 2, 2, 2])
        h = reactivation_hamiltonian(coupling)
        np.testing.assert_array_equal(h, h.T)
        np.testing.assert_array_equal(h @ free, free @ h)
        theta = np.linspace(0, np.pi, 11)
        for angle in theta:
            time = angle / (np.sqrt(2) * coupling)
            u = reactivation_evolution(time, coupling)
            np.testing.assert_allclose(u.T.conj() @ u, np.eye(4), atol=1e-14)
            np.testing.assert_allclose(abs(u[:, 0])**2, [1, 0, 0, 0], atol=1e-14)
            amplitude = [0, (1 + np.cos(angle)) / 2, -1j * np.sin(angle) / np.sqrt(2), (np.cos(angle) - 1) / 2]
            np.testing.assert_allclose(np.exp(2j * time) * u[:, 1], amplitude, atol=1e-14)
            np.testing.assert_allclose(u[1, 3], u[3, 1], atol=1e-14)


    def test_recoil_ledger(self):
        for mass, expected in ((1.0, (5/4, 3/4)), (0.5, (17/16, 15/16)), (1e-3, None)):
            body, photon = two_body_cm(2.0, mass)
            assert body + photon == 2.0
            np.testing.assert_allclose(body**2 - photon**2, mass**2, atol=1e-15)
            if expected is not None:
                assert (body, photon) == expected

    def test_outgoing_vaidya_einstein_tensor(self):
        import sympy as sp

        u, r, theta, phi = sp.symbols("u r theta phi", real=True)
        coordinates = (u, r, theta, phi)
        mass = sp.Function("m")(u)
        metric = sp.diag(0, 0, r**2, r**2 * sp.sin(theta)**2)
        metric[0, 0] = -(1 - 2*mass/r)
        metric[0, 1] = metric[1, 0] = -1
        inverse = metric.inv()
        indices = range(4)

        def connection(upper, left, right):
            return sp.simplify(sum(inverse[upper, k] * (
                sp.diff(metric[k, right], coordinates[left])
                + sp.diff(metric[k, left], coordinates[right])
                - sp.diff(metric[left, right], coordinates[k])
            ) for k in indices) / 2)

        gamma = {(i, j, k): connection(i, j, k) for i in indices for j in indices for k in indices}

        def ricci_component(i, j):
            return sp.simplify(sum(
                sp.diff(gamma[k, i, j], coordinates[k])
                - sp.diff(gamma[k, i, k], coordinates[j])
                + sum(gamma[k, k, l] * gamma[l, i, j]
                      - gamma[k, j, l] * gamma[l, i, k] for l in indices)
                for k in indices
            ))

        ricci = sp.Matrix(4, 4, ricci_component)
        self.assertEqual(sp.simplify(sp.trace(inverse * ricci)), 0)
        expected = sp.zeros(4)
        expected[0, 0] = -2 * sp.diff(mass, u) / r**2
        self.assertEqual(ricci, expected)
