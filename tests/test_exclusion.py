import unittest

import numpy as np
from scipy.integrate import quad
from scipy.constants import G, c, hbar
from sympy import Matrix, Rational

from models.exclusion import (CONSTANTS, DIMENSIONS, ETA, admissible_fraction, collective_transfer, critical_mass,
                              dynamics, energy_density, natural_scale, null_stress, plane_diamond,
                              schwarzschild, three_state_transition, transfer_ratio)


class ExclusionChecks(unittest.TestCase):
    def test_exact_dimensions_and_wrong_formula(self):
        for dimensions in DIMENSIONS.values():
            powers,_ = natural_scale(dimensions)
            self.assertEqual(CONSTANTS*Matrix(powers),Matrix(dimensions))
        self.assertEqual(natural_scale(DIMENSIONS["transfer_density"])[0],
                         (Rational(-5,2),Rational(19,2),Rational(-3,2)))
        self.assertEqual(CONSTANTS*Matrix([-2,10,-1]),Matrix(DIMENSIONS["energy_per_time_cubed"]))
        self.assertNotEqual(tuple(CONSTANTS*Matrix([-2,10,-1])),DIMENSIONS["transfer_density"])

    def test_independent_planck_ratios(self):
        planck_length = np.sqrt(hbar*G/c**3)
        planck_time = planck_length/c
        planck_energy = np.sqrt(hbar*c**5/G)
        _,q = natural_scale(DIMENSIONS["transfer_density"])
        self.assertAlmostEqual(q/(planck_energy/(planck_length**3*planck_time)),1.)
        _,other = natural_scale(DIMENSIONS["energy_per_time_cubed"])
        self.assertAlmostEqual(other/(planck_energy/planck_time**3),1.)

    def test_collective_overlap_and_sequential_windows(self):
        per_particle, overlap, sequential = collective_transfer(.03,.012,10000)
        self.assertLess(per_particle,1)
        self.assertGreater(overlap,1)
        self.assertEqual(per_particle,sequential)
        self.assertAlmostEqual(overlap/per_particle,10000)

    def test_null_stress_invariants_and_observers(self):
        t = null_stress(2.)
        mixed = t@ETA
        np.testing.assert_array_equal(mixed@mixed,np.zeros((4,4)))
        for y in (-3.,0.,3.):
            u = np.array([np.cosh(y),np.sinh(y),0.,0.])
            self.assertAlmostEqual(u@ETA@u,-1.)
            self.assertAlmostEqual(energy_density(t,u),2*np.exp(-2*y))

    def test_plane_diamond_integral(self):
        duration = 3.
        v4,entry,net,q = plane_diamond(duration,4.)
        v, _ = quad(lambda t: 4*np.pi/3*min(t,duration-t)**3,0,duration,points=[duration/2])
        power, _ = quad(lambda t: 4*4*np.pi*t*t,0,duration/2)
        self.assertAlmostEqual(v4,v)
        self.assertAlmostEqual(entry,power)
        self.assertEqual(net,0)
        self.assertAlmostEqual(q,16/duration)

    def test_schwarzschild_and_soft_bypass(self):
        for mu in (.00001,.03,1.,100.):
            v = schwarzschild(mu)
            self.assertEqual(v["energy"]/v["radius"],.5)
            self.assertEqual(v["energy"]/v["crossing"],.5)
            self.assertAlmostEqual(v["energy"]/(v["radius"]**3*v["peeling"])*32*mu**3,1)
            f = admissible_fraction(mu)/2
            self.assertGreater(f,0)
            self.assertLess(transfer_ratio(mu,f*mu),1)
        self.assertIsNone(critical_mass(.5,0))
        c = critical_mass(.4/32,-3,4.)
        self.assertAlmostEqual(transfer_ratio(c,.4*c),4.)

    def test_exact_prohibition_vs_smooth(self):
        self.assertEqual(dynamics(2,1.3,"hard"),0.)
        self.assertGreater(dynamics(2,1.3,"smooth"),0.)
        self.assertGreater(dynamics(2,100.,"smooth"),0.)

    def test_indirect_and_protected_transitions(self):
        p,h = three_state_transition(1.)
        self.assertEqual(h[0,-1],0.)
        self.assertGreater(p[-1],0.)
        self.assertAlmostEqual(sum(p),1.)
        p,h = three_state_transition(1.,protect=True)
        np.testing.assert_array_equal(p,[1.,0.,0.])
        projection = np.diag([1.,0.,0.])
        np.testing.assert_array_equal(h@projection,projection@h)


if __name__ == "__main__":
    unittest.main()
