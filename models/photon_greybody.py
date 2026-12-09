"""Spin-one Schwarzschild scattering in x=omega*r_s/c units."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.special import wrightomega


def transmission(x, ell, outer_cycles=24, rtol=2e-8):
    """Unit ingoing wave at the horizon, incoming amplitude at large radius."""
    def equation(q, state):
        r_minus_one = wrightomega(q-1)
        potential = ell*(ell+1)*r_minus_one/(1+r_minus_one)**3
        return state[1], (potential-x*x)*state[0]

    start = min(-24., np.log(rtol*x*x/(ell*(ell+1)))-3)
    end = max(105., outer_cycles/x)
    phase = np.exp(-1j*x*start)
    solution = solve_ivp(equation, (start, end), [phase, -1j*x*phase],
                         method="DOP853", rtol=rtol, atol=rtol*.03)
    if not solution.success:
        raise ArithmeticError(solution.message)
    wave, derivative = solution.y[:, -1]
    incoming = (wave + 1j*derivative/x)/2
    outgoing = (wave - 1j*derivative/x)/2
    return 1/abs(incoming)**2, abs(outgoing/incoming)**2


def build_table():
    frequencies = np.unique(np.r_[np.geomspace(.04, .2, 22), np.linspace(.2, 2.6, 105)])
    rows = []
    for x in frequencies:
        modes = [transmission(x, ell)[0] for ell in range(1, 10)]
        rows.append([x, *modes, sum((2*l+1)*g for l, g in enumerate(modes, 1))])
    return np.array(rows)


class Greybody:
    """Sum over ell with polarizations handled in the spectrum normalization."""

    def __init__(self, table):
        self.x_min, self.x_max = table[0, 0], table[-1, 0]
        self.interpolate = PchipInterpolator(np.log(table[:, 0]), np.log(table[:, -1]))
        self.low_match = table[0, -1]/((4/3)*self.x_min**4) - 1
        self.high_match = table[-1, -1]/((27/4)*self.x_max**2) - 1

    def __call__(self, x):
        x = np.asarray(x, dtype=float)
        clipped = np.clip(x, self.x_min, self.x_max)
        return np.select(
            [x < self.x_min, x > self.x_max],
            [(4/3)*x**4*(1+self.low_match*x/self.x_min),
             (27/4)*x**2*(1+self.high_match*self.x_max/x)],
            default=np.exp(self.interpolate(np.log(clipped))),
        )
