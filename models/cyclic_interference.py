"""Phase 26. Exact lead, separate Markov control, and Phase 25 tidal probes."""
from math import pi
import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import roots_legendre

from models.graviton_threshold import DELTA, PREF, radial_sum, sturm

G = .35                    # conversion matrix element (hopping units)
V = .55                    # bright to surface matrix element
B = .12                    # bright level above band center
T = pi/G                   # resonant probability period


def local(error=0., detuning=0., g=G):
    """Basis C,D,B. Shift all energies by -3, so radiation band is [-2,2]."""
    return np.array([[detuning/2, g, 0.],
                     [g, -detuning/2, error],
                     [0., error, B]])


def invariant_dim(h, links, tol=1e-10):
    """Finite Krylov test for zero population in every attached empty lead."""
    ops = np.vstack([np.asarray(links) @ np.linalg.matrix_power(h, n)
                     for n in range(len(h))])
    return int(len(h)-np.linalg.matrix_rank(ops, tol=tol))


def oscillation(detuning=0., g=G):
    """Return level separation, population contrast and |<−|P_D|+>|²."""
    gap = np.hypot(detuning, 2*g)
    if gap == 0:
        raise ValueError("degenerate doublet")
    contrast = (2*g/gap)**2
    return gap, contrast, contrast/4


def chain(error, length=256, end=50., samples=201, bright=0.):
    """Finite-time unitary check. No infinite-time conclusions from a box."""
    if length < 1 or abs(bright) > 1:
        raise ValueError("invalid length or bright component")
    hopping = np.r_[G, error, V, -np.ones(length-1)]
    h = diags([hopping, np.r_[0., 0., B, np.zeros(length)], hopping],
              offsets=(-1, 0, 1), format="csr")
    y = np.zeros(3+length)
    y[0], y[2] = np.sqrt(1-bright**2), bright
    t = np.linspace(0, end, samples)
    state = expm_multiply(-1j*h, y, start=0, stop=end, num=samples)
    prob = abs(state)**2
    energy = np.real(np.sum(state.conj()*(h@state.T).T, axis=1))
    return t, prob[:, :3], prob[:, 3:].sum(axis=1), energy


def outgoing(z):
    """Continue surface Green function from the upper lip into the lower half."""
    return (z-1j*np.sqrt(4-z*z+0j))/2


def resonance(error, sign):
    """Pole near sign*G for small error. Iterate the scaled complex displacement."""
    if sign not in (-1, 1) or abs(error) > .12:
        raise ValueError("small perturbations only")
    e = sign*G
    r = .5/(e-B-V**2*outgoing(e))
    for _ in range(80):
        z = e+error**2*r
        nxt = z/((z+e)*(z-B-V**2*outgoing(z)))
        if abs(nxt-r) < 1e-14:
            return e+error**2*nxt
        r = nxt
    raise ArithmeticError("pole did not converge")


def leading_width(sign):
    z = sign*G
    return -np.imag(1/(z-B-V**2*outgoing(z)))


def lindblad(error=0., kappa=0., direct=0., gamma=.6):
    """Trace-decreasing local dynamics augmented by cumulative escape probability.

    kappa is rate of random flips between D and B (phase flips in path basis).
    direct is a separate resolving exit from D. Time and rate use hopping units.
    """
    if min(kappa, direct, gamma) < 0:
        raise ValueError("rates must be nonnegative")
    loss = np.diag([0., direct, gamma])
    flip = np.array([[1., 0., 0.], [0., 0., 1.], [0., 1., 0.]])
    heff = local(error)-.5j*loss
    out = np.zeros((10, 10), dtype=complex)
    out[:9, :9] = (-1j*(np.kron(heff, np.eye(3))-np.kron(np.eye(3), heff.conj()))
                   + kappa*(np.kron(flip, flip)-np.eye(9)))
    out[9, :9] = loss.ravel()
    return out


def evolve(generator, t):
    """Initially compact. Last component integrates loss, avoiding 1-survival."""
    y = expm(generator*t)[:, 0]
    return np.real(y[[0, 4, 8, 9]])


def tidal_vector(shift=0., order=64, solver=sturm):
    """Phase 25 response with a path-specific shift of virtual levels only."""
    nodes, w = roots_legendre(order)
    x = DELTA*(1+nodes)/2
    weight = w*DELTA/2*PREF*(x*(DELTA-x))**5
    response = np.array([radial_sum(y, shift, solver) for y in x])
    return x/DELTA, np.sqrt(weight)*response


def spectral_residual(left, right):
    """Optimal width per normalized incident superposition, relative to left."""
    if np.array_equal(left, right) and np.any(left):
        return 0.
    mat = np.column_stack((left, right))
    sv = np.linalg.svd(mat, compute_uv=False)
    return sv[-1]**2 / np.vdot(left, left).real


def tt_weight(cosine):
    """Sum of squared polarization contractions (unit-norm TT tensors)."""
    return (1+6*cosine**2+cosine**4)/4


def one_minus_sinc(x):
    """Cancellation-safe for small path displacements."""
    z = np.asarray(x)**2
    return np.where(z < .01, z*(1/6-z*(1/120-z*(1/5040-z/362880))),
                    1-np.sinc(np.asarray(x)/pi))


def spatial_residual(scale, data, order=96):
    """Loss for antisymmetric paths in units of one path, scale=separation*gap."""
    share, vector = data
    mu, weights = roots_legendre(order)
    weights *= tt_weight(mu)
    weights /= weights.sum()
    u = share[:, None]
    q = np.sqrt((2*u-1)**2+2*u*(1-u)*(1+mu))
    return (vector**2) @ (one_minus_sinc(scale*q) @ weights)/(vector @ vector)


def small_separation(data):
    u, amp = data
    return (amp**2) @ (u**2+(1-u)**2)/(6*(amp @ amp))


def fixed_residual(phase, overlap=1.):
    """Equal path strengths, antisymmetric preparation and real record overlap."""
    if not 0 <= overlap <= 1:
        raise ValueError("require 0 <= overlap <= 1")
    return (1-overlap)+2*overlap*np.sin(phase/2)**2


def cross_level(detuning, g, compact, pair):
    """Rate factor multiplying a common positive exterior spectral density."""
    return oscillation(detuning, g)[2]*abs(compact-pair)**2


def doublet_pair(hc, hd, qc=1., qd=1., detuning=0., g=G, order=64):
    """Two virtual d multiplets, one for each odd configuration.

    Return the integrated width divided by G_N² Q0^4, in hopping units.
    The factors qc,qd scale reduced tidal vertices, hc,hd are energy gaps
    *above* the upper level. Same reduced angular convention as Phase 25.
    """
    if min(hc, hd) <= 0:
        raise ValueError("on-shell cascades excluded")
    gap, _, matrix = oscillation(detuning, g)
    z, w = roots_legendre(order)
    x = gap*(1+z)/2

    def path(h, q):
        return abs(q)**2*(1/(h+x)+1/(h+gap-x))

    diff = path(hc, qc)-path(hd, qd)
    return PREF*matrix*gap/2*(w@((x*(gap-x))**5*diff**2))


def pulse_floor(delay, shape=8, mean=1.):
    """Minimum two-burst leakage in one-burst units for a gamma spectrum.

    Two equal histories, sum of squared coefficient moduli normalized to 1.
    """
    if shape <= 0 or mean <= 0:
        raise ValueError("positive mean and shape required")
    return -np.expm1(-.5*shape*np.log1p((delay*mean/shape)**2))
