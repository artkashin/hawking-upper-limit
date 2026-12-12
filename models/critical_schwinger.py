"""External-field controls. Natural units and m=1 except in scales_si and flrw_beta."""
from dataclasses import dataclass

import numpy as np
from scipy.constants import c, G, hbar, elementary_charge, electron_mass
from scipy.integrate import solve_ivp
from scipy.special import logsumexp, roots_legendre

from models.semiclassical import M_PLANCK


def scales_si():
    force = electron_mass**2 * c**3 / hbar
    return dict(planck_microgram=M_PLANCK * 1e9, planck_J=M_PLANCK*c**2,
                twenty_microgram_J=20e-9*c**2, planck_W=c**5/G,
                schwinger_at_planck_W=M_PLANCK**2*c**4/hbar,
                electron_field_V_per_m=force/elementary_charge, electron_force_c_W=force*c)


def constant_logs(field, spinor=True, terms=500):
    """log mean and log vacuum decay per four-volume at |eE|=field."""
    if field <= 0 or terms < 1:
        raise ValueError("use a positive field and at least one term")
    n = np.arange(1, terms+1)
    signs = np.ones(terms) if spinor else (-1.)**(n-1)
    prefactor = np.log(2 if spinor else 1) + 2*np.log(field) - 3*np.log(2*np.pi)
    return prefactor - np.pi/field, prefactor + logsumexp(-np.pi*n/field-2*np.log(n), b=signs)


def log_sinh(x):
    return x + np.log(-np.expm1(-2*x)) - np.log(2.)


def log_cosh(x):
    return np.logaddexp(x, -x) - np.log(2.)


def log_mode(p, q, a, width, spinor):
    """Kim, Lee & Yoon Eq. 25, strictly inside the Klein region."""
    if width <= 0 or np.any(np.asarray(p) <= 0) or np.any(np.asarray(q) <= 0):
        raise ValueError("positive width and propagating momenta required")
    x, y = np.pi*width*p, np.pi*width*q
    lam2 = (a*width)**2 - (0 if spinor else 0.25)
    if lam2 < 0:
        # cos(2b) + cosh(2d) = 2(cos² b + sinh² d)
        denominator = np.log(np.cos(np.pi*np.sqrt(-lam2))**2 + np.sinh((x-y)/2)**2)
    else:
        z = np.pi*np.sqrt(lam2)
        log_fn = log_sinh if spinor else log_cosh
        denominator = log_fn(z+(x-y)/2) + log_fn(z-(x-y)/2)
    return log_sinh(x) + log_sinh(y) - denominator


@dataclass(frozen=True)
class StationaryRate:
    open_channel: bool
    log_pairs: float
    log_vacuum_decay: float


def stationary(a, width, spinor, order=40):
    """Log rate per time-area. Integrate over transverse mass and conserved energy."""
    if a < 0 or width <= 0:
        raise ValueError("a is the absolute half drop and L must be positive")
    if a <= 1:
        return StationaryRate(False, -np.inf, -np.inf)
    nodes, weights = roots_legendre(order)
    mt = 1 + (a-1)*(nodes[:, None]+1)/2
    span = (a-1)*(1-nodes[:, None])/2
    theta = nodes[None, :] * np.pi/2
    dp, dq = span*(1+np.sin(theta)), span*(1-np.sin(theta))
    occupation = log_mode(np.sqrt(dp*(2*mt+dp)), np.sqrt(dq*(2*mt+dq)), a, width, spinor)
    measure = (weights[:, None]*weights[None, :]*(a-1)/2*mt*span*np.cos(theta)
               * np.pi/2 * (2 if spinor else 1)/(4*np.pi**2))
    vacuum = occupation.copy()
    # Below this scale log(1 ± N) = ±N to double precision.
    mask = occupation > -38
    logs = occupation[mask]
    if spinor:
        factors = np.empty_like(logs)
        near_one = logs > -0.5
        factors[near_one] = -np.log(-np.expm1(logs[near_one]))
        factors[~near_one] = -np.log1p(-np.exp(logs[~near_one]))
    else:
        factors = np.logaddexp(0., logs)
    vacuum[mask] = np.log(factors)
    return StationaryRate(True, logsumexp(occupation, b=measure),
                          logsumexp(vacuum, b=measure))


def deep_coefficient(width, spinor):
    """Leading rate divided by (a-1)^3 for fixed, moderate L."""
    lam = np.emath.sqrt(width**2 - (0 if spinor else .25))
    denominator = np.cosh(2*np.pi*lam).real + (-1 if spinor else 1)
    return (2 if spinor else 1)*np.pi*width**2/(6*denominator)


def match_scalar(a, width, omega, transverse, profile="sauter", extent=16):
    """Independent flux-normalized outgoing negative-energy KG solution."""
    mt = np.hypot(1, transverse)
    if a <= mt + abs(omega):
        return 0.
    p, q = np.sqrt((a+omega)**2-mt**2), np.sqrt((a-omega)**2-mt**2)
    profiles = {"sauter": (np.tanh, extent), "linear": (lambda x: x, 1),
                "smooth": (lambda x: (3*x-x**3)/2, 1)}
    shape, edge = profiles[profile]

    def ode(x, state):
        return state[1], (mt**2-(omega-a*shape(x/width))**2)*state[0]

    solution = solve_ivp(ode, (edge*width, -edge*width), [1+0j, -1j*q],
                         method="DOP853", rtol=2e-11, atol=1e-13)
    if not solution.success:
        raise ArithmeticError(solution.message)
    value, slope = solution.y[:, -1]
    incoming = (value+slope/(1j*p))/2
    return q/(p*abs(incoming)**2)


def pulse_mode(pulses, tolerance=1e-11):
    """1+1 Dirac Hamiltonian at k=0. Each pulse is (eE, duration)."""
    t_end = 18*max(duration for _, duration in pulses)

    def hamiltonian(t):
        kinetic = sum(field*tau*np.tanh(t/tau) for field, tau in pulses)
        return np.array([[kinetic, 1.], [1., -kinetic]])

    initial = np.linalg.eigh(hamiltonian(-t_end))[1][:, 0].astype(complex)
    final = np.linalg.eigh(hamiltonian(t_end))[1][:, 1]
    result = solve_ivp(lambda t, y: -1j*hamiltonian(t)@y, (-t_end, t_end), initial,
                       method="DOP853", rtol=tolerance, atol=tolerance/100)
    if not result.success:
        raise ArithmeticError(result.message)
    return abs(final@result.y[:, -1])**2


def flrw_beta(k, mass, change, duration):
    """Conformal frequency squared k² + m²[1+change*(1+tanh(eta/T))]."""
    past, future = np.hypot(k, mass), np.hypot(k, mass*np.sqrt(1+2*change))
    if min(past, future) <= 0:
        raise ValueError("need well-defined positive asymptotic frequencies")
    t_end = 18*duration

    def ode(t, state):
        return state[1], -(past**2+change*mass**2*(1+np.tanh(t/duration)))*state[0]

    result = solve_ivp(ode, (-t_end, t_end), np.array([1., -1j*past])/np.sqrt(2*past),
                       method="DOP853", rtol=1e-12, atol=1e-14)
    if not result.success:
        raise ArithmeticError(result.message)
    value, slope = result.y[:, -1]
    numerical = abs((future*value-1j*slope)/np.sqrt(2*future))**2
    exact = (np.sinh(np.pi*duration*(future-past)/2)**2 /
             (np.sinh(np.pi*duration*past)*np.sinh(np.pi*duration*future)))
    return exact, numerical


def curvature_shell(radius):
    """Proposed escaping particle count per dr dt with GM=1, including both particles."""
    cosine = (radius-3)*np.sqrt((radius+6)/radius**3)
    return 2*(12/np.pi**2)*(1+cosine)/2/(30*radius**4)
