"""Finite mechanical mass, semiclassical field, hbar=c=1. See report 67."""
from math import pi
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.linalg import expm

K = 1/(12*pi)  # one side, central charge one


def vacuum(m, a0, tau):
    """Right-only KRW vacuum, initially at rest. Stop at w=du/dtau=0."""
    if m <= 0:
        raise ValueError("positive mass required")
    q = K/m
    A, B = 1+q*a0, -q*a0
    s = np.asarray(tau)/q
    w = 1 + B*np.expm1(s)
    if np.any(w <= 0):
        raise ValueError("past future-directed branch")
    a = -B*np.exp(s)/(q*w)
    flux = K*A*B*np.exp(s)/(q*q*w**4)
    # P_minus=m*A, P_plus=m*A/w**2 includes the acceleration boundary term.
    return w, a, flux, m*A*(1+w**-2)/2


def integrate_vacuum(m, a0, s_end=12):
    """Independent proper-time Riccati evolution. E integrates F du, not F dtau."""
    q = K/m

    def rhs(t, state):
        w, a, energy, u, v = state
        jerk = a*(1/q+a)
        return -a*w, jerk, -K*jerk/w, w, 1/w

    sol = solve_ivp(rhs, (0, q*s_end), (1., a0, 0., 0., 0.),
                    method="DOP853", rtol=2e-12, atol=1e-14,
                    t_eval=q*np.linspace(0, s_end, 241), max_step=q/20)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.t, sol.y


def induced(omega):
    if omega <= 0:
        raise ValueError("positive transparency frequency required")
    return omega/(2*pi)


def response(s, omega):
    """JR (7b) evaluated at Laplace s, divided by s**2."""
    y = s/omega
    if abs(y) < .01:
        return 2*induced(omega)*sum((-1)**(j+1)*y**j/((j+1)*(j+2))
                                    for j in range(1, 10))
    return 2*induced(omega)*(.5+1/y-(1+y)*np.log1p(y)/y**2)


def formal_pole(m, omega):
    """Positive real pole only in the extrapolated m < mu regime."""
    if m <= 0:
        raise ValueError("positive mass required")
    if m >= induced(omega):
        return None
    hi = omega
    while response(hi, omega) < m:
        hi *= 2
    return brentq(lambda s: response(s, omega)-m, 0., hi, xtol=1e-14)


def kernel(omega, n):
    x, weights = leggauss(n)
    x = (1+x)/2
    return omega/x, induced(omega)*weights*(1-x)


def transparent(m, omega, n=32, dv=.001, duration=4., tail=16.):
    """Solve linear memory response to a compact preparation pulse and release.

    Acceleration is solved from force balance. Memory coordinates z obey
    z'=lambda*(a-z). D is a positive dissipation functional, not local flux.
    """
    rates, masses = kernel(omega, n)
    bare = m-induced(omega)
    if bare <= 0:
        raise ValueError("passive realization requires m>mu")
    T = duration/omega
    stop = T + tail/omega

    def drive(t):
        return (2*m*dv/T)*np.sin(pi*t/T)**2 if 0 < t < T else 0.

    def rhs(t, y):
        v, z = y[0], y[3:]
        f = drive(t)
        a = (f-masses@z)/bare
        return np.r_[a, f*v, (masses/rates)@(z*z), rates*(a-z)]

    grid = np.r_[np.linspace(0, T, 201), np.linspace(T, stop, 401)[1:]]
    sol = solve_ivp(rhs, (0., stop), np.zeros(n+3), method="Radau",
                    rtol=2e-10, atol=1.e-16, t_eval=grid, max_step=T/50)
    if not sol.success:
        raise RuntimeError(sol.message)
    v, work, loss = sol.y[:3]
    z = sol.y[3:]
    a = (np.array([drive(t) for t in grid])-masses@z)/bare
    memory_v = v-z/rates[:, None]
    stored = .5*(bare*v*v+masses@(memory_v**2))
    return dict(t=grid, v=v, a=a, work=work, loss=loss, stored=stored,
                power=(masses/rates)@(z*z), momentum=bare*v+masses@memory_v)


def internal(t, g=1., radiation=0., fragments=0.):
    """Illustrative coherent internal conversion plus two irreversible exits."""
    if min(t, radiation, fragments) < 0:
        raise ValueError("time and widths must be nonnegative")
    gamma = radiation+fragments
    U = expm(t*np.array([[0, -1j*g], [-1j*g, -gamma/2]]))
    p = abs(U[:, 0])**2
    escaped = (1-p.sum())/gamma if gamma else 0.
    return np.r_[p, radiation*escaped, fragments*escaped]
