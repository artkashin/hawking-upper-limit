import unittest

import numpy as np
from scipy.integrate import quad

from models.granularity import (HOLTSMARK_A, HOLTSMARK_SCALE, field, flyby, holtsmark_cdf,
    holtsmark_pdf, holtsmark_quantile, nearest_cdf, nearest_quantile, periodic_corr,
    scales, shot_corr, stable_vectors, tidal_cauchy)


class GranularityChecks(unittest.TestCase):
    def test_holtsmark_coefficient_from_campbell_integral(self):
        def integrand(x):
            if x < .002:
                return (x*x/6-x**4/120)*x**(-2.5)
            return (1-np.sinc(x/np.pi))*x**(-2.5)
        value=2*np.pi*(quad(integrand,0,500,points=[.002],limit=1000)[0]+2/3*500**(-1.5))
        self.assertAlmostEqual(value,HOLTSMARK_A,delta=2e-7)

    def test_stable_sampler_and_cdf(self):
        sample=stable_vectors(50000,np.random.default_rng(692))
        self.assertAlmostEqual(np.mean(np.cos(sample[:,0])),np.exp(-1),delta=.012)
        med=holtsmark_quantile(.5)
        self.assertAlmostEqual(np.median(np.linalg.norm(sample,axis=1)),med,delta=.045)
        self.assertAlmostEqual(quad(holtsmark_pdf,0,8,epsabs=1e-6)[0],holtsmark_cdf(8),places=7)

    def test_nearest_quantiles_and_density_scaling(self):
        p=np.array([.01,.5,.95])
        np.testing.assert_allclose(nearest_cdf(nearest_quantile(p,2),2),p)
        n,d,g,t=scales(10,.4)
        self.assertAlmostEqual(n*d**3,1)
        n1,d1,g1,t1=scales(1,.4)
        self.assertAlmostEqual(t/t1,1)
        self.assertAlmostEqual(g/g1,10**(1/3))
        self.assertAlmostEqual(g/HOLTSMARK_SCALE,t*d)

    def test_tidal_cauchy_width_and_shift(self):
        loc,width=tidal_cauchy()
        self.assertLess(loc,0)
        self.assertAlmostEqual(width,8*np.pi**2/(9*np.sqrt(3)))
        # Finite spherical characteristic function from its independent kernel.
        q=.7
        def integrand(z):
            def term(u):
                a=3*u*u-1
                return np.cos(a*z)-1+1j*(np.sin(a*z)-a*z*(z<1))
            real=quad(lambda u: term(u).real,0,1,epsabs=1e-8)[0]
            imag=quad(lambda u: term(u).imag,0,1,epsabs=1e-8)[0]
            return np.array([real,imag])/z**2
        from scipy.integrate import quad_vec
        result,_=quad_vec(integrand,1e-5,60,points=[1])
        result[0]-=1/60
        self.assertAlmostEqual(result[0]*4*np.pi*q/3,-width*q,delta=.005)
        self.assertAlmostEqual(result[1]*4*np.pi*q/3,loc*q,delta=.005)

    def test_ball_measurement_and_correlations(self):
        points=np.array([[.25,0,0]])
        np.testing.assert_allclose(field(points,[0,0,0],.5),[2,0,0])
        np.testing.assert_allclose(field(points,[0,0,0],.1),[16,0,0])
        self.assertAlmostEqual(shot_corr(0,.5,True),8*np.pi/(5*.5),delta=1e-4)
        self.assertAlmostEqual(shot_corr(20,.5,False),2*np.pi/20,delta=.001)
        self.assertAlmostEqual(periodic_corr(0,.5,8)[0],periodic_corr(0,.5,8)[1])

    def test_flyby_impulse_consistency(self):
        amp,tau,imp,_=flyby(1e-8,1e-21,2,77)
        self.assertAlmostEqual(imp/(amp*tau),2)


if __name__=="__main__":
    unittest.main()
