import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from models.granularity import HOLTSMARK_A
from models.marked_gravity import (MassMarks, indistinguishable_pair, interval_constraints,
                                   power_law_moment, reach_expectation, theory)
from models.photon_greybody import Greybody
from models.subcritical import (SpectralKernel, cm_energy, evaporation, evolve_population,
                                merger_outcome, pair_kernel, response)


class SubcriticalTests(unittest.TestCase):
    def test_exact_onset_and_holding_time_independence(self):
        for profile in ("step","power","narrow"):
            np.testing.assert_array_equal(response([.1,.999,1.],profile),0.)
            self.assertGreater(response(1.0001,profile),0.)
        x=np.full(900,1.3)
        f,_,t=evaporation(x,"recoil_uniform",np.random.default_rng(42))
        g,_,u=evaporation(x,"recoil_uniform",np.random.default_rng(42),onset="power",onset_exponent=2.)
        np.testing.assert_array_equal(f,g)
        self.assertTrue(np.all(u>=t))

    def test_memoryless_overshoot_and_initial_mass_counterexample(self):
        for initial in (1.01,2.,5.,48.):
            for mode,mean in (("recoil_uniform",2/3),("collective_uniform",.5)):
                f,_,_=evaporation(np.full(11000,initial),mode,np.random.default_rng(772))
                self.assertAlmostEqual(np.mean(f),mean,delta=.011)
                self.assertTrue(np.all((f>0)&(f<=1)))
        f,_,_=evaporation([1.01,1.3],"fixed_fraction",np.random.default_rng(42))
        self.assertGreater(abs(f[1]-f[0]),.15)

    def test_gap_overshoot_and_explicit_complete_conversion(self):
        f,_,_=evaporation(np.full(2000,1.01),"inverse_mass_gap",np.random.default_rng(816))
        self.assertTrue(np.all((f>0)&(f < np.sqrt(1.01**2-1))))
        g,_,_=evaporation(np.full(100,1.01),"recoil_uniform",np.random.default_rng(18),disappearance=1.)
        np.testing.assert_array_equal(g,0.)
        with self.assertRaises(ArithmeticError):
            evaporation(5.,"fixed_fraction",np.random.default_rng(1),max_steps=1)

    def test_spectral_band_and_refinement(self):
        path=Path(__file__).resolve().parents[1]/"results/phase4/greybody.csv"
        grey=Greybody(np.loadtxt(path,delimiter=",",skiprows=1))
        a=SpectralKernel(grey,.8,"microcanonical",72)
        b=SpectralKernel(grey,.8,"microcanonical",144)
        parents=np.array([1.05,1.05,2.,10.])
        q=np.array([.01,.99,.6,.7])
        r=a.remaining_ratio(parents,q)
        self.assertTrue(np.all((r>0)&(r<1)))
        np.testing.assert_allclose(r,b.remaining_ratio(parents,q),atol=.007)

    def test_merger_kinematics_and_mass_ledger(self):
        energy=cm_energy(.4,.6,.25)
        m=merger_outcome(energy,.2,.13)
        self.assertAlmostEqual(m*m+.13**2,(energy-.2)**2)
        with self.assertRaises(ValueError):
            merger_outcome(energy,.2,.3)
        self.assertLess(merger_outcome(.85,.03),1.)
        self.assertGreater(merger_outcome(1.55,.1),1.)
        for k in ("constant","geometric","focusing","product"):
            self.assertTrue(np.all(pair_kernel(np.array([.3,.4]),.5,k)>0))
            f,rows=evolve_population(np.full(45,.7),k,np.random.default_rng(991),
                                     absorption=4.,disappearance=.25)
            self.assertTrue(np.all((f>0)&(f<=1)))
            self.assertLess(max(abs(r[8]) for r in rows),1e-10)
            self.assertTrue(np.all(np.diff([r[3] for r in rows])<=0))

    def test_marked_cf_and_effective_mass_bounds(self):
        mark=MassMarks(np.array([.1,.5,.75]),np.array([.2,.3,.5]),rho=2.)
        intensity=mark.moment(0)*mark.probabilities
        raw=np.prod(np.exp(-HOLTSMARK_A*intensity*(.8*mark.masses)**1.5))
        self.assertAlmostEqual(mark.characteristic(.8),raw)
        mean=mark.rho/mark.moment(0)
        h,p=mark.effective()
        self.assertTrue(mean<=h<=p<=max(mark.masses))
        self.assertAlmostEqual(theory(mark,.5)[-1],8*np.pi/5*mark.moment(2)/.5)
        self.assertGreater(reach_expectation(mark,1e-8,1e-22,1e-18,"acceleration"),0.)

    def test_infinite_counts_at_fixed_mass_density(self):
        self.assertTrue(np.isinf(power_law_moment(1.5,0)))
        self.assertAlmostEqual(power_law_moment(1.5,1),1.)
        self.assertAlmostEqual(power_law_moment(1.5,1.5),quad(lambda m:.5*m**0,0,1)[0])

    def test_identical_moments_different_support(self):
        a,b=indistinguishable_pair()
        self.assertGreater(max(a.masses),max(b.masses))
        for p in (0.,1.,1.5,2.):
            self.assertAlmostEqual(a.moment(p),b.moment(p),places=11)
        self.assertTrue(interval_constraints(a,np.linspace(0,1,501)).success)
        self.assertFalse(interval_constraints(a,np.linspace(0,.3,501)).success)
        self.assertAlmostEqual(a.characteristic(.2),b.characteristic(.2))
        self.assertAlmostEqual(theory(a,.5)[-1],theory(b,.5)[-1])


if __name__=="__main__":
    unittest.main()
