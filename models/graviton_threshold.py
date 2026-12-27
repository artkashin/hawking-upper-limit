"""Phase 25. Distinct asymptotic and bound-state controls. Units hbar=c=1."""
from math import pi, sqrt, factorial
import numpy as np
from scipy.linalg import solve_banded
from scipy.special import eval_genlaguerre, gammaln, roots_laguerre, roots_legendre

DELTA = 3/8                 # energy released, in gravitational Hartrees
DISTANCE = 1/8 - 1/18       # lowest d level minus initial 2s
ENDPOINT = -7127040*sqrt(2)/6561
PREF = 4/(1125*pi)           # normalization for two linear tidal insertions


def contact_width(mass, fraction, coupling=1., order=64):
    """Exact 3-body width for summed |A|^2 = coupling^2 * s^4, daughter M(1-f).

    Integrate s=(fM)^2(1-z^2) to avoid subtracting nearly equal masses.
    """
    if mass <= 0 or not 0 <= fraction <= 1:
        raise ValueError("invalid parent or released fraction")
    x, w = roots_legendre(order)
    z = (x+1)/2
    integral = w @ (z*z*(1-z*z)**4*np.sqrt(4*(1-fraction)+(fraction*z)**2))
    return coupling**2*mass**9*fraction**11*integral/(512*pi**3)


def even_witness(mass, fraction, count):
    """Daughter at rest plus a regular planar polygon of massless momenta."""
    if count < 2 or count % 2 or mass <= 0 or not 0 < fraction < 1:
        raise ValueError("positive mass, partial gap and even multiplicity required")
    ang = 2*pi*np.arange(count)/count
    energy = fraction*mass/count
    return energy*np.c_[np.ones(count), np.cos(ang), np.sin(ang), np.zeros(count)]


def mixing(detuning, coupling):
    """Lower eigenstate shift and two-body probability in a two-level block."""
    if detuning <= 0 or coupling < 0:
        raise ValueError("positive detuning and nonnegative mixing required")
    root = np.hypot(detuning, 2*coupling)
    return (detuning+root)/2, 2*coupling**2/(root*(root+detuning))


def endpoint_bound(shift=0., window=.01):
    """Lower bound on |unmixed radial sum| over [0,window] at common shift."""
    if shift < 0 or not 0 <= window <= DELTA/2:
        raise ValueError("invalid shift or energy window")
    lipschitz = sqrt(22.5*2880)/DISTANCE**2
    return max(0., abs(ENDPOINT)-2*(shift+window)*lipschitz)


def rigorous_coefficient(shift=0., weight=1., window=.01):
    """Conservative integral bound for the specified radial Hamiltonian."""
    if not 0 <= weight <= 1:
        raise ValueError("weight out of range")
    amp = endpoint_bound(shift, window)*weight
    return 2*PREF*amp**2*(DELTA-window)**5*window**6/6


def sturm(z, order=32, nodes=80):
    """<r²u1| (H_d + 1/8 + z)^(-1) |r²u2>, Coulomb Sturmian basis."""
    if z <= -DISTANCE or order < 1 or 2*nodes <= order+6:
        raise ValueError("domain or quadrature order")
    k = sqrt(2*(1/8+z))
    n = np.arange(order)
    x, w = roots_laguerre(nodes)
    norm = np.exp(.5*(gammaln(n+1)-gammaln(n+6)))

    def overlap(decay, second):
        r = x/(k+decay)
        poly = (2-r)/(2*sqrt(2)) if second else 2.
        lag = eval_genlaguerre(n[:, None], 5, 2*k*r)
        return norm*(lag @ (w*poly*r**3*(2*k*r)**3))/(k+decay)

    return np.sum(overlap(1., False)*overlap(.5, True)/(k*(n+3)-1))


def grid(z, step=.025, radius=80.):
    """Independent reduced radial boundary problem with Dirichlet endpoints."""
    n = round(radius/step)
    h = radius/n
    r = np.arange(1, n)*h
    a = 2*r**3*np.exp(-r)
    b = r**3*(2-r)*np.exp(-.5*r)/(2*sqrt(2))
    bands = np.full((3, n-1), -.5/h**2)
    bands[1] = 1/h**2 + 3/r**2 - 1/r + 1/8 + z
    return h*(a @ solve_banded((1, 1), bands, b))


def radial_sum(x, shift=0., solver=sturm):
    """Sum both orderings before squaring."""
    if not 0 <= x <= DELTA or shift < 0:
        raise ValueError("unphysical energy split")
    return solver(shift+x) + solver(shift+DELTA-x)


def spectrum(x, shift=0., weight=1., solver=sturm):
    amp = weight*radial_sum(x, shift, solver)
    return PREF*(x*(DELTA-x))**5*amp**2


def coefficient(shift=0., weight=1., solver=sturm, order=40):
    """Return Gamma/(G^2 E0^5) for equal initial and final mixing blocks."""
    x, w = roots_legendre(order)
    values = [spectrum(y, shift, weight, solver) for y in (x+1)*DELTA/2]
    return (w @ values)*DELTA/2


def mass_scan(mass, coeff):
    """Equal components. Input M is the sum of constituent rest masses in m_P."""
    if mass <= 0 or coeff < 0:
        raise ValueError("invalid mass or coefficient")
    alpha = mass**2/4
    bohr = 4/(mass*alpha)
    hartree = mass*alpha**2/4
    width = coeff*hartree**5
    return alpha, bohr, hartree, DELTA*hartree, width


def endpoint_exact():
    """Dimensionless exact endpoint divided by sqrt(2), by polynomial moments."""
    from fractions import Fraction as F

    def moment(n):
        return factorial(n)*F(2, 3)**(n+1)
    first = -(F(2, 3)*moment(8)+F(8, 3)*moment(7)+16*moment(6))/2
    last = (2*moment(6)+F(1, 3)*moment(7)-F(2, 3)*moment(8))/4
    return first+last


def cycle(detuning, coupling, times):
    """Two configurations, no radiation. Time in inverse Hartrees."""
    shift, weight = mixing(detuning, coupling)
    split = 2*shift-detuning
    return 4*weight*(1-weight)*np.sin(.5*split*np.asarray(times))**2


def cut_fraction(beta, fraction, order=100):
    """Fraction of contact width retained with both E_i >= beta*M.

    Integrate over recoil and the isotropic pair-frame polar angle. Conditions
    at equality have zero measure. Split at angular acceptance breakpoints.
    """
    if beta < 0 or not 0 < fraction < 1:
        raise ValueError("invalid energy cuts")
    if beta == 0:
        return 1.
    if 2*beta >= fraction:
        return 0.
    # p = |pair momentum| / M, e = E_pair/M.
    # For q=s/M², e=(1-r²+q)/2 and acceptance = clip((e-2b)/p, 0, 1).
    # At full acceptance q=2b*(1-r²-2b)/(1-2b).
    f = fraction
    edge = f*(2-f)
    start = max(0., 4*beta-edge)
    full = 2*beta*(edge-2*beta)/(1-2*beta)
    x, w = roots_legendre(order)
    val = 0.
    for left, right in [(start, full), (full, f*f)]:
        if right <= left:
            continue
        z = (x+1)/2
        q = right-(right-left)*z*z
        ell = np.sqrt(np.maximum(0., (f*f-q)*((2-f)**2-q)))
        val += (right-left)*(w @ (z*q**4*np.minimum(ell, np.maximum(0., edge+q-4*beta))))
    return val/(contact_width(1., f)*512*pi**3)


def dressed_channels(detuning, coupling, order=40):
    """Secular two-graviton 2s -> 1s partial widths. Rows and columns lower, upper.

    Diagonalize both s blocks first. The virtual d states are unchanged.
    Equal-energy final labels must be resolved at the amplitude level if they
    coincide. Here the two final eigenstates are orthogonal and distinct.
    """
    s, p = mixing(detuning, coupling)
    shifts = (s, detuning-s)
    if -shifts[1] >= DISTANCE:
        raise ValueError("real d cascade outside this calculation")
    weights = (p, 1-p)
    x, w = roots_legendre(order)
    out = np.zeros((2, 2))
    for i, si in enumerate(shifts):
        for j, sj in enumerate(shifts):
            gap = DELTA+sj-si
            energies = (1+x)*gap/2
            # This single ordering on a symmetric grid includes both time orders.
            response = np.array([sturm(si+y) for y in energies])
            shape = (energies*(gap-energies))**5*(response+response[::-1])**2
            out[i, j] = PREF*weights[i]*weights[j]*(w @ shape)*gap/2
    return out


def return_control(mass, detuning, coupling, channels, periods):
    """Partial no-jump evolution for an initially compact excited configuration.

    Returns leakage probability and probability in the internal pair conditional
    on no jump, expressed at integer closed-system periods.
    """
    if periods < 0 or int(periods) != periods:
        raise ValueError("require whole periods")
    _, p = mixing(detuning, coupling)
    e0 = mass_scan(mass, 1.)[2]
    duration = periods*2*pi/np.hypot(detuning, 2*coupling)
    exponent = channels.sum(axis=1)*e0**4*duration
    escaped = np.array([1-p, p]) @ (-np.expm1(-exponent))
    relative = np.exp(-.5*(exponent-exponent.min()))
    pair = p*(1-p)*(relative[0]-relative[1])**2
    if max(exponent) < .1:
        pair = p*(1-p)*np.expm1(-.5*np.ptp(exponent))**2
    return escaped, pair/(np.array([1-p, p]) @ (relative**2))


def charged_shape(excess, power, order=24):
    """Brown et al. low-excess pair power, external integral only, fixed scales."""
    from scipy.special import roots_jacobi
    if excess <= 0 or power not in (3, 5):
        raise ValueError("use positive excess and power 3 or 5")
    x, w = roots_jacobi(order, 0., .5)
    y, v = roots_legendre(order)
    release = excess*(1-x)/2
    energy = release[:, None]*(1+y)/2
    share = (energy*(release[:, None]-energy))**power
    return (excess/2)**1.5 * (w @ (.5*release**2*(share @ v)))


def kerr_control(mass, spin=2):
    """Conditional only. Impose classical Kerr bound on spin-j daughter."""
    if mass <= 0 or spin < 2 or int(spin) != spin:
        raise ValueError("use positive masses and integer spin >=2")
    j = sqrt(spin*(spin+1))
    return max(0., (mass**2-j)/(2*mass))
