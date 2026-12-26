"""Frozen Schwarzschild monopole, Brito, Cardoso & Pani 1304.6725 Eq. 30."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def shoot(p, growth=0., eps=1e-8, outer=30.):
    # r_H = 1. y = (field, tortoise derivative), omega=i*growth
    def rhs(r, y):
        F = 1-1/r
        V = 1/r**3+p*p+(12*(.5-r)*p*p+6*r**3*(r-2)*p**4)/(1+r**3*p*p)**2
        return y[1]/F, (V+growth**2/F)*y[0]
    sol = solve_ivp(rhs, (1+eps, outer), (1., growth), method='DOP853',
                    atol=2e-13, rtol=2e-12)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y[0,-1]*np.sqrt(p*p+growth**2)+sol.y[1,-1]


def threshold(eps=1e-8, outer=30.):
    return brentq(lambda p: shoot(p, eps=eps, outer=outer), .8, .95)


def rate(p):
    return brentq(lambda g: shoot(p, g), 0., .2)
