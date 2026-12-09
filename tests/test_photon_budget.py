import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import zeta

from models.photon_budget import (ENERGY_COEFF, MEAN_OVER_T, POWER_COEFF, RATE_COEFF,
                                 baseline_thresholds, limit, mass_loss_fraction, moments)
from models.photon_greybody import Greybody, transmission
from models.photon_jumps import channel_rates, trajectory


class PhotonBudgetChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[1]/"results/phase4/greybody.csv"
        cls.grey = Greybody(np.loadtxt(path, delimiter=",", skiprows=1))

    def test_blackbody_coefficients_from_independent_frequency_integrals(self):
        def integral(power):
            return quad(lambda y: y**power*np.exp(-y)/(-np.expm1(-y)),0,np.inf)[0]
        self.assertAlmostEqual(integral(3)/integral(2), MEAN_OVER_T, places=12)
        self.assertAlmostEqual(4*integral(3)/(np.pi*(8*np.pi)**4),POWER_COEFF,places=15)
        self.assertAlmostEqual(4*integral(2)/(np.pi*(8*np.pi)**3),RATE_COEFF,places=14)
        v = moments(13,self.grey,"blackbody")
        self.assertAlmostEqual(v.power*13**2,POWER_COEFF,places=14)
        self.assertAlmostEqual(v.mean*13,ENERGY_COEFF)

    def test_schwarzschild_check_against_page(self):
        v = moments(1,self.grey,"schwarzschild")
        self.assertAlmostEqual(v.number/1.479e-4,1,delta=.012)
        self.assertAlmostEqual(v.power/3.37e-5,1,delta=.012)
        self.assertGreater(v.mean,ENERGY_COEFF)

    def test_scattering_normalization(self):
        gamma, reflected = transmission(.3,1)
        self.assertAlmostEqual(gamma+reflected,1,places=7)
        self.assertGreater(gamma,0)

    def test_budget_asymptotics(self):
        mu = 1e-4
        targets = {
            "truncated_blackbody": (3,1/(4*np.pi**2),1,2/3),
            "truncated_greybody": (7,2/(3*np.pi**2),1,4/5),
            "recoil": (7,2/(48*np.pi**2),1,2/5),
            "tunneling": (9,64/(15*np.pi),1,5/6),
            "microcanonical": (9,64*zeta(5)/(15*np.pi),1,5*zeta(6)/(6*zeta(5))),
        }
        for mode,(beta,b,gamma,d) in targets.items():
            with self.subTest(mode=mode):
                m = moments(mu,self.grey,mode)
                self.assertAlmostEqual(m.number/(b*mu**beta),1,delta=2e-6)
                self.assertAlmostEqual(m.mean/(d*mu**gamma),1,delta=2e-6)

    def test_moments_threshold_and_caps(self):
        t = baseline_thresholds()
        self.assertAlmostEqual(t["mean_interval_equals_planck_time"],RATE_COEFF)
        self.assertAlmostEqual(t["power_equals_planck_power"]**2,POWER_COEFF)
        m = moments(.3,self.grey,"recoil")
        self.assertGreater(m.mass_drift,m.power)
        self.assertGreater(m.mean,0)
        self.assertLess(m.mean,.15)
        cap = limit(m,.3,"low_constant_power")
        self.assertLessEqual(cap.power,1e-8*(1+1e-15))
        self.assertAlmostEqual(m.mean,cap.mean)
        self.assertGreater(cap.power,0)

    def test_rate_and_power_caps_and_event_conservation(self):
        rates,photons,power,drift = channel_rates(.75,self.grey,.35,1e-5,1e-7)
        self.assertLessEqual(sum(rates),1e-5*(1+1e-15))
        self.assertLessEqual(power,1e-7*(1+1e-15))
        self.assertGreaterEqual(photons,sum(rates))
        self.assertGreaterEqual(drift,power)
        rows,status = trajectory(.63,.08,self.grey,np.random.default_rng(16),pair_weight=.45,
                                 max_rate=.001,max_power=.000001,dead_time=1)
        self.assertEqual(status,"numerical_floor")
        for before, after in zip(rows,rows[1:]):
            self.assertGreaterEqual(after[1]-before[1],1)
            self.assertGreater(after[2],0)
            self.assertLess(after[2],before[2])
            self.assertAlmostEqual(after[2]**2,(before[2]-after[4])**2-after[5]**2)
            if after[3]==1:
                self.assertAlmostEqual(before[2]-after[2],before[2]*mass_loss_fraction(after[4]/before[2]))
            else:
                self.assertEqual(after[5],0)


if __name__ == "__main__":
    unittest.main()
