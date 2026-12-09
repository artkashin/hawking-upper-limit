import unittest

import numpy as np
import sympy as sp

from models.geometric_threshold import (absorbed_photon_mass, admissible_band, cluster_energy,
    crossing_mass, daughter_mass, evaporation, gap_coefficient, log_precursor, merger_mass,
    photon_daughter, quantum_energy_from_wavelength)


class GeometricThresholdChecks(unittest.TestCase):
    def test_dimensional_wavelength_and_threshold(self):
        hbar,c,g,eta = sp.symbols("hbar c G eta",positive=True)
        mp = sp.sqrt(hbar*c/g)
        mass = sp.symbols("M",positive=True)
        radius = 2*g*mass/c**2
        photon = 2*sp.pi*hbar*c/(eta*radius)
        self.assertEqual(sp.solve(photon-mass*c*c,mass),[mp*sp.sqrt(sp.pi/eta)])
        self.assertEqual(sp.solve(photon-mass*c*c/2,mass),[mp*sp.sqrt(2*sp.pi/eta)])
        self.assertAlmostEqual(quantum_energy_from_wavelength(2*np.pi),1.)
        self.assertAlmostEqual(gap_coefficient(4)/2,quantum_energy_from_wavelength(4*4))

    def test_relativistic_cluster_recoil(self):
        m,f,w = 3.,.7,.25
        e = cluster_energy(m,f,w)
        p = np.sqrt((e-w)*(e+w))
        self.assertAlmostEqual(daughter_mass(m,e,p),f)
        e = cluster_energy(m,f)
        self.assertAlmostEqual(photon_daughter(m,e),f)
        self.assertAlmostEqual(daughter_mass(m,2.1,0),.9)
        with self.assertRaises(ValueError):
            photon_daughter(m,.51*m)
        with self.assertRaises(ValueError):
            cluster_energy(m,2.,2.)

    def test_combined_threshold_and_gap_on_total(self):
        for cap in (.01,.3,1.,np.inf):
            for eta in (.1,10.,100.):
                critical = crossing_mass(eta,cap)
                low,high = admissible_band(.999*critical,eta,cap)
                self.assertGreater(low,high)
                low,high = admissible_band(1.001*critical,eta,cap,channel="opposite_pair")
                self.assertLess(low,high)
        self.assertAlmostEqual(crossing_mass(10)/crossing_mass(10,individual=False),np.sqrt(2))
        self.assertAlmostEqual(crossing_mass(10,daughter_floor=1),np.sqrt(1+2*np.pi/10))

    def test_soft_precursor_limit_is_nonuniform(self):
        t = 13.
        self.assertAlmostEqual(log_precursor(np.exp(-t),t),0.)
        self.assertLess(log_precursor(1e-12,t),0.)
        self.assertGreater(log_precursor(1e-12,2*t+10),0.)

    def test_overshoot_is_unavoidable_for_near_gate_parents(self):
        crit = crossing_mass(10)
        parent = 1.01*crit
        low,_ = admissible_band(parent,10)
        self.assertLess(photon_daughter(parent,low),.15*crit)
        path = evaporation(parent,10,np.random.default_rng(22))
        self.assertEqual(len(path),2)
        self.assertLess(path[-1][0],.15*crit)

    def test_stochastic_energy_conservation_and_distinct_endings(self):
        crit = crossing_mass(10)
        rng = np.random.default_rng(5)
        finals = []
        for _ in range(20):
            rows = evaporation(3*crit,10,rng,pair_probability=.55)
            self.assertLess(rows[-1][0],crit)
            finals.append(rows[-1][0])
            for before,after in zip(rows,rows[1:]):
                self.assertAlmostEqual(daughter_mass(before[0],after[1],after[2]),after[0])
        self.assertGreater(np.ptp(finals),.1*crit)

    def test_absorption_and_area_proxy(self):
        self.assertAlmostEqual(absorbed_photon_mass(2,.5),np.sqrt(6))
        self.assertAlmostEqual(merger_mass(2,2,1),2*np.sqrt(2))
        self.assertAlmostEqual(merger_mass(2,2,0),4)


if __name__ == "__main__":
    unittest.main()
