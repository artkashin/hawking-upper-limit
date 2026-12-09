import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import gamma
import sympy as sp

from models import backreaction as back, dispersion, modes
from models.dimensions import EXPRESSIONS
from models import semiclassical as sc


class PhysicsChecks(unittest.TestCase):
    def test_dimensions(self):
        for name, (value, target) in EXPRESSIONS.items():
            with self.subTest(name=name):
                self.assertEqual(sp.simplify(value/target), 1)

    def test_schwarzschild_planck_radius_and_scaling(self):
        a = sc.schwarzschild(sc.M_PLANCK/2)
        b = sc.schwarzschild(sc.M_PLANCK)
        self.assertAlmostEqual(a["radius_m"]/sc.L_PLANCK, 1)
        self.assertAlmostEqual(a["peeling_time_s"]/sc.T_PLANCK, 2)
        for key, power in (("radius_m", 1), ("kappa_per_s", -1), ("temperature_K", -1),
                           ("kretschmann_per_m4", -4), ("lifetime_proxy_s", 3)):
            self.assertAlmostEqual(b[key]/a[key], 2**power)
        with self.assertRaises(ValueError):
            sc.schwarzschild(0)

    def test_bogoliubov_ratio_via_regulated_mellin_transform(self):
        for x in (0.03, 0.5, 2):
            s = 1 + x*1j
            # Integral of y^(s-1) exp[-(epsilon +/- i)y] from 0 to infinity.
            positive = gamma(s) / (1e-10 + 1j)**s
            negative = gamma(s) / (1e-10 - 1j)**s
            self.assertAlmostEqual(2*np.log(abs(negative/positive)),
                                   modes.bogoliubov_log_ratio(x), places=8)

    def test_affine_precursor_for_soft_frequency(self):
        offset = 13
        early = modes.affine_log_frequency(1, 1, 0)
        self.assertAlmostEqual(modes.affine_log_frequency(np.exp(-offset), 1, offset), early)

    def test_horizonless_peeling_window(self):
        slope, peeling = modes.horizonless_profile(np.array([-12, 8, 42]), 1e-8)
        self.assertTrue(np.all(slope > 0))
        self.assertLess(peeling[0], 1e-4)
        self.assertGreater(peeling[1], 0.999)
        self.assertLess(peeling[-1], 1e-8)

    def test_rectangular_packet_cutoff_integral_and_nonzero_tail(self):
        for x in (-40, -1, 0, 1, 40):
            expected = 0.5 + quad(lambda t: np.sinc(t/np.pi)**2/np.pi, 0, x)[0]
            actual = modes.rectangular_packet_cutoff(x)
            self.assertAlmostEqual(actual, expected)
            self.assertTrue(0 < actual < 1)

    def test_soft_photon_cubic_limit(self):
        z = 1e-8
        self.assertAlmostEqual(np.exp(sc.photon_log_soft_proxy(z))/(z**3/(4*np.pi)), 1, places=6)
        self.assertTrue(np.isfinite(sc.photon_log_soft_proxy(1e-150)))

    def test_tunneling_tail_and_kinematics(self):
        mu = 40
        f = 1e-8
        self.assertAlmostEqual(sc.log_tunneling_weight(mu, f)/(-8*np.pi*mu**2*f), 1)
        self.assertTrue(np.isfinite(sc.log_tunneling_weight(mu, 0.99)))
        self.assertTrue(np.isneginf(sc.log_tunneling_weight(mu, 1.01)))
        self.assertAlmostEqual(sc.recoil_fraction_limit(0.5), 0.375)

    def test_bounded_dispersion_modes_and_band_edge(self):
        b = 0.7
        cap = dispersion.turning_frequency(b)
        for w, count in ((cap/10000, 3), (cap, 2), (cap*1.1, 1)):
            roots = dispersion.bounded_roots(w, b)
            self.assertEqual(len(roots), count)
            for p in roots:
                self.assertAlmostEqual(np.tanh(p)-b*p, w)
        self.assertLess(roots[0], 0)

    def test_contour_residue(self):
        for name in ("linear", "bounded", "superluminal"):
            for radius in (0.2, 0.8):
                residue = dispersion.inverse_ray_residue(name, 0.025, 0.12, radius)
                self.assertAlmostEqual(residue.real, 0.025/0.12)
                self.assertAlmostEqual(residue.imag, 0)

    def test_null_expansions_and_shell_escape(self):
        self.assertTrue(np.all(np.array(back.expansions(1.1, "ingoing")) < 0))
        self.assertTrue(np.all(np.array(back.expansions(1.1, "outgoing")) > 0))
        self.assertTrue(np.all(np.diff(back.shell_compactness([1.01, 2, 5])) < 0))
        self.assertLess(back.shell_compactness(1.01), 1)

    def test_quasistatic_mass_proxy(self):
        a = 1e-5
        mu = 2.
        numerical_derivative = (back.mass_proxy(.1, mu, a)-back.mass_proxy(0, mu, a))/.1
        self.assertAlmostEqual(numerical_derivative, -a/mu**2, places=10)
        self.assertAlmostEqual(back.adiabaticity(mu, a), 4*a/mu**2)
        with self.assertRaises(ValueError):
            back.mass_proxy(100/a, mu, a)

    def test_smooth_suppression_vs_exact_gate(self):
        self.assertEqual(modes.flux_gate(100, "smooth"), -10000)
        self.assertEqual(np.exp(modes.flux_gate(100, "smooth")), 0)
        self.assertTrue(np.isneginf(modes.flux_gate(1, "hard")))
        self.assertEqual(modes.flux_gate(1, "standard"), 0)


if __name__ == "__main__":
    unittest.main()
