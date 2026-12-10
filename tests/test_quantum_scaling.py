import unittest

import numpy as np
import sympy as sp

from models.quantum_scaling import (
    action_dilation,
    cubic_light_ring,
    cubic_metric,
    cubic_test_field_observables,
    cubic_validity,
    cutoff_binding_integral,
    cutoff_matched_coupling,
    distance_critical_mass,
    euclidean_propagator,
    improved_horizons,
    improved_metric,
    mass_and_geometry_measure,
    matched_metric_profiles,
    matched_response,
    naive_cubic_f_roots,
    odd_defect_slope,
    physical_log,
    two_center_edge,
    two_center_eigenvalues,
)


class QuantumScalingTests(unittest.TestCase):
    def test_action_and_log_scales(self):
        for scale in (0.25, 1, 4, 8):
            v, eh, four, six = action_dilation(scale)
            self.assertEqual(eh, v/scale**2)
            self.assertEqual(four, v/scale**4)
            self.assertEqual(six, v/scale**6)
            for q in (0.2, 1, 5):
                _, _, total = physical_log(q, scale, 0.6, 0.04, reference=2)
                self.assertAlmostEqual(total, 0.6 + 0.08*np.log(q/2), places=14)

    def test_cubic_bookkeeping_curvature_and_light_ring(self):
        x = sp.symbols("x", positive=True)
        e = sp.symbols("e", real=True)
        f = 1 - 1/x + e/x**7
        g = 1 - 1/x + e*(54*x-49)/(5*x**7)
        components = [
            (g*sp.diff(f, x, 2)/f-g*sp.diff(f, x)**2/(2*f**2)+sp.diff(f, x)*sp.diff(g, x)/(2*f), 1),
            (g*sp.diff(f, x)/(x*f), 2),
            (sp.diff(g, x)/x, 2),
            ((1-g)/x**2, 4),
        ]
        k0 = sp.simplify(sum(weight*t.subs(e, 0)**2 for t, weight in components))
        k1 = sp.factor(sum(2*weight*t.subs(e, 0)*sp.diff(t, e).subs(e, 0) for t, weight in components))
        self.assertEqual(k0, 12/x**6)
        self.assertEqual(sp.simplify(k1 + 72*(24*x-25)/(5*x**12)), 0)
        potential = 2*f/x**2 + sp.diff(f*g, x)/(2*x)
        eps, radius = 0.0007, 1.8
        values = cubic_test_field_observables(radius, eps)
        linear = (potential.subs(e, 0) + e*sp.diff(potential, e).subs(e, 0)).subs({x: radius, e: eps})
        self.assertAlmostEqual(values[3], float(linear), places=14)
        ring_at_zero = sp.Rational(3, 2)
        ring_condition = x*sp.diff(f, x)-2*f
        displacement = -(sp.diff(ring_condition, e)/sp.diff(ring_condition, x)).subs({x: ring_at_zero, e: 0})
        self.assertEqual(displacement, -sp.Rational(32, 81))
        self.assertAlmostEqual(cubic_light_ring(eps)[0], 1.5 + float(displacement)*eps)
        surface_product = sp.diff(f, x)*sp.diff(g, x)
        linear_kappa = (sp.diff(surface_product, e)-sp.diff(surface_product, x)).subs({x: 1, e: 0})/2
        self.assertEqual(linear_kappa, sp.Rational(2, 5))

    def test_controlled_root_and_naive_double_root_mismatch(self):
        v, d, vm, dm, curvature = cubic_validity(20)
        self.assertLess(v, vm)
        self.assertLess(d, dm)
        self.assertLess(curvature, 0.01)
        for sign in (-1, 1):
            e = sign*5*np.pi/20**4
            f, g = cubic_metric([0.75, 1.25], e)
            self.assertTrue(np.all(np.array([f[0], g[0]]) < 0))
            self.assertTrue(np.all(np.array([f[1], g[1]]) > 0))
            small = abs(e)
            residual = np.array(cubic_metric(1-e, e))
            self.assertLess(max(abs(residual)), 10*small**2)
        edge = (6/7)**6/7
        f, g = cubic_metric(6/7, edge)
        self.assertAlmostEqual(f, 0)
        self.assertAlmostEqual(g, -9/35)
        self.assertEqual(len(naive_cubic_f_roots(0.9*edge)), 2)
        self.assertEqual(len(naive_cubic_f_roots(1.02*edge)), 0)

    def test_same_running_different_horizons(self):
        prescription = ["areal", "distance", "curvature", "saturating"]
        for p in (0.7, 2.2, 2.5, 2.8, 8):
            at_reference = [improved_metric(p, p, k) for k in prescription]
            np.testing.assert_allclose(at_reference, [at_reference[0]]*4, atol=1e-14)
            for kind in prescription:
                for root in improved_horizons(p, kind):
                    self.assertAlmostEqual(improved_metric(root, p, kind), 0, places=12)
        x = 70
        areal, saturated = (improved_metric(x, 2.5, kind) for kind in ("areal", "saturating"))
        self.assertAlmostEqual(x**3*(areal - (1-2.5/x)), x**3*(saturated - (1-2.5/x)), delta=0.005)
        self.assertEqual([len(improved_horizons(2.5, k)) for k in prescription], [2, 2, 0, 1])
        p, radius = distance_critical_mass(4.5)
        self.assertAlmostEqual(improved_metric(radius, p, "distance"), 0, places=12)
        for p in (0.1, 0.4, 1.9):
            self.assertEqual(len(improved_horizons(p, "saturating")), 1)

    def test_matched_responses_and_negative_residue_control(self):
        for z in (0.01, 0.1, 1, 2):
            exact, series = euclidean_propagator(z)
            self.assertAlmostEqual(exact, 1/z - 1/(z+1))
            self.assertAlmostEqual((series-exact)/exact, z**3, places=12)
        np.testing.assert_allclose(matched_response(0), [1, 1])
        self.assertAlmostEqual(matched_response(1)[1] - matched_response(1)[0], 1/48)
        for z in (0.001, 0.002, 0.004):
            left, right = matched_response(z)
            self.assertAlmostEqual((right-left)/z**2, 1/12, delta=0.0007)
        for x in (0.005, 0.01):
            regular, singular = matched_metric_profiles(x, 0.1)
            self.assertGreater(regular, 0)
            self.assertLess(singular, 0)
        for x in (10, 30):
            regular, singular = matched_metric_profiles(x, 1)
            self.assertAlmostEqual((regular-singular)*x**7, (x**2/(1+x**2))**3, places=4)

    def test_contact_renormalization_and_spectral_edge(self):
        for cutoff in (1, 10, 100, 1000):
            self.assertAlmostEqual(cutoff_matched_coupling(cutoff, 0.32)*
                                   cutoff_binding_integral(cutoff, 0.32), 1, places=12)
        for scale in (0.32, 1, 2):
            edge = two_center_edge(scale)
            for r in (0.99, 1.0, 1.001, 2):
                even, odd = two_center_eigenvalues(r*edge, scale)
                self.assertLess(even, -scale**2)
                self.assertEqual(odd is None, r <= 1)
                if odd is not None:
                    self.assertGreater(odd, -scale**2)
                    self.assertGreater(odd_defect_slope(np.sqrt(-odd), r*edge), 0)
            y = two_center_eigenvalues(1.05*edge, scale)[1]
            target = two_center_eigenvalues(1.05*two_center_edge(1), 1)[1]
            self.assertAlmostEqual(y/scale**2, target, places=12)

    def test_discrete_geometry_and_atomless_mass(self):
        weights = [0.6, 0.4]
        np.testing.assert_allclose(mass_and_geometry_measure(1, 2, weights, 1, 2), weights)
        np.testing.assert_array_equal(mass_and_geometry_measure(1, 2, weights, 1.3, 1.3), [0, 0])
        measure = mass_and_geometry_measure(1, 2, weights, 1.2, 1.6)
        np.testing.assert_allclose(measure, [0.24, 0.16])
