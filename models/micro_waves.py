"""Axial quadrupole scattering and characteristic Schwarzschild scales only."""
import numpy as np
from scipy.constants import c, G, hbar
from scipy.special import wrightomega
from scipy.integrate import solve_ivp

RING = .37367  # Re(G M omega / c^3), fundamental l=2


def scales(mass):
    if mass <= 0:
        raise ValueError("positive mass required")
    omega = RING*c**3/(G*mass)
    return (2*G*mass/c**2, omega/(2*np.pi), 2*np.pi*c/omega,
            hbar*omega/(mass*c**2))


def spin2(x, outer=240., tol=2e-10):
    """x=omega*r_s/c. Unit ingoing wave. See also photon_greybody.py."""
    if x <= 0:
        raise ValueError("positive frequency required")

    def rhs(y, state):
        d = wrightomega(y-1)
        r = 1+d
        potential = d/r**3*(6-3/r)
        return state[1], (potential-x*x)*state[0]

    start = min(-30., np.log(tol*x*x/3)-4)
    sol = solve_ivp(rhs, (start, outer/x), (1+0j, -1j*x),
                    method="DOP853", rtol=tol, atol=tol*.01)
    if not sol.success:
        raise ArithmeticError(sol.message)
    wave, derivative = sol.y[:, -1]
    incoming = (wave+1j*derivative/x)/2
    outgoing = wave-incoming
    return 1/abs(incoming)**2, abs(outgoing/incoming)**2
