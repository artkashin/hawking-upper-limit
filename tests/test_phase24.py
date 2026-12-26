"""Numerical gates for the four-field calculation. No endpoint assertions."""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np

from experiments.phase24.analyze import crossing, hawking, read
from experiments.phase24.batch import BASE, HERE, INPUT, OUT
from experiments.phase24.modes import rate, shoot, threshold
from experiments.phase24.shell import tune


class Phase24Tests(unittest.TestCase):
    def test_vacuum_jet(self):
        # Exercise the generated Einstein + auxiliary RHS on flat space,
        # independently of the stored data.
        with tempfile.TemporaryDirectory() as work:
            exe=Path(work)/'flat'
            program = r'''
#define main evolve_main
#include "evolve.cpp"
#undef main
int main(){
    for(double r: {1., 10., 210.}){
        Jet x{};
        x[0][0][0]=r;
        x[1][0][0]=-.5;
        x[0][1][0]=.5;
        for(double v:source(x)) if(!(abs(v)<1e-12))return 1;
    }
}
'''
            subprocess.run(['g++','-std=c++17','-I',HERE,'-x','c++','-','-o',exe],
                           input=program,text=True,check=True)
            subprocess.run([exe],check=True)

    def test_front_refinement(self):
        front=np.genfromtxt(OUT/'front.csv',names=True,delimiter=',')
        self.assertLess(max(abs(front['mMS'][front['refined']==1]-10)),2.5e-5)

    def test_gauge_range(self):
        data=np.genfromtxt(OUT/'gauge.csv',names=True,delimiter=',')
        good=data[data['delta_h']<=175]
        self.assertTrue(np.all(good['finite']))
        self.assertLess(max(good['max_component_relative_error']),1e-11)

    def test_shell_shooting(self):
        for row in INPUT:
            fitted=tune(row['M'])
            self.assertLess(abs(fitted['A']-row['A']),5e-7)
            self.assertLess(abs(fitted['ps1e5']-row['ps1e5']),6e-5)
            self.assertLess(abs(fitted['residual']),1e-12)

    def test_monopole(self):
        self.assertAlmostEqual(threshold(),.87616,places=5)
        self.assertLess(shoot(.8)*shoot(.95),0)
        self.assertTrue(.022<rate(.8)<.023)

    def test_flux_normalization(self):
        self.assertAlmostEqual(hawking(**BASE),1/(48*np.pi))
        self.assertLess(hawking(**(BASE|dict(f=0))),0)

    def test_rays_and_refinement(self):
        for mass,u in [(10,408),(12,478),(14,550)]:
            times=[]
            for step in (2,1,.5):
                x=read(f'm{mass}_{step}')
                y=x[x.u==u]
                self.assertTrue(np.all(np.diff(y.affine)>0))
                self.assertTrue(np.all(y.thetaU<0))
                self.assertGreater(y.thetaW[0],0)
                self.assertLess(y.thetaW[-1],0)
                self.assertTrue(np.all(y.r>0))
                hit=crossing(y)
                self.assertEqual(hit['count'],1)
                self.assertLess(hit['ruw'],0)
                times.append(hit['w'])
            self.assertLess(abs(times[2]-times[1]),.08*abs(times[1]-times[0]))

    def test_initial_and_horizon_mass(self):
        x=read('m10_0.5')
        y=x[x.u==408]
        np.testing.assert_allclose(y.mMS,y.r*(1+4*np.exp(-2*y.h)*y.ru*y.rw)/2,atol=2e-10)
        self.assertLess(abs(x[x.u==0].mMS[-1]-10),.0002)

    def test_ledger_surface_term(self):
        for i in range(6):
            cuts=[np.loadtxt(OUT/f'cuts{i}_{alpha}.csv',delimiter=',') for alpha in (-1,0,1)]
            lo,mid,hi=cuts
            np.testing.assert_allclose(hi[:,4]-mid[:,4],hi[:,7],atol=1.e-13)
            np.testing.assert_allclose(lo+hi,2*mid,atol=1.e-12)
            self.assertTrue(np.all(np.diff(mid[:,1])>0))

    def test_constraint_and_distinguish_release(self):
        data=json.loads((OUT/'checks.json').read_text())
        for mass in (10,12,14):
            fine=data[f'm{mass}_0.5']
            self.assertLess(fine['max_w'],6e-5)
            self.assertLess(fine['max_u'],5e-4)
        for key in ('scaled1','scaled2'):
            self.assertIn('+-+',data[key]['last_examples'])
