"""Phase 27. Exterior probes and a rotationally invariant tidal model.

The stellar and finite-level calculations describe different systems.
The finite-level model uses hbar=c=1, with G_N and Q0 factored out.
"""
from functools import lru_cache
from itertools import permutations
from math import factorial, pi
import numpy as np
from scipy.integrate import quad
from scipy.special import hyp2f1, roots_jacobi

GAP = .7
H = 1.5
K = 1.9
PAIRINGS = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))
DIRICHLET = factorial(5)**4/factorial(23)
PRE = 2*pi/factorial(4)/(5*pi)**4


def lens_shape(lam, impact):
    """Factor multiplying the common b^-3 correction, impact=b/R."""
    if lam <= 3 or impact <= 1:
        raise ValueError("use smooth sources and an exterior ray")
    return hyp2f1(1., 2., 2.5+lam, impact**-2)


def ray_integral(lam, impact):
    """Linearized beta term from the g_tt gradient along a straight ray."""
    if lam <= 3 or impact <= 1:
        raise ValueError("use smooth sources and an exterior ray")

    def kernel(t):
        c = np.cos(t)
        return 1.5*c**3*hyp2f1(1., 2.5, 2.5+lam, (c/impact)**2)

    return quad(kernel, 0., pi/2, epsabs=1e-13, epsrel=1e-13)[0]


def ladder(n, gap=GAP, h=H, middle=K):
    """Even n-edge chain of alternating scalar and real spin-2 multiplets.

    Left endpoint is higher. Virtual energies mirror one another relative to
    their respective endpoints except for the unique central multiplet.
    """
    if n < 2 or n % 2 or not (h > gap > 0 and middle > 0):
        raise ValueError("even n, positive gap, all intermediate levels virtual")
    energies = np.array([gap]+[gap+h]*(n//2-1)+[gap+middle]+[h]*(n//2-1)+[0.])
    sizes = [1 if i % 2 == 0 else 5 for i in range(n+1)]
    start = np.cumsum([0]+sizes[:-1])
    q = np.zeros((5, sum(sizes), sum(sizes)))
    for i in range(n):
        a, b = (i, i+1) if i % 2 == 0 else (i+1, i)
        for j in range(5):
            q[j, start[a], start[b]+j] = q[j, start[b]+j, start[a]] = 1.
    return np.repeat(energies, sizes), q


def response_word(energies, q, components, times):
    """Project the ordered Heisenberg product Q_last ... Q_first to the doublet."""
    if len(components) != len(times):
        raise ValueError("one time per insertion")
    y = np.eye(len(energies), dtype=complex)[:, [0, -1]]
    for a, t in zip(components, times):
        phases = np.exp(1j*energies*t)
        y = phases[:, None]*(q[a] @ (phases.conj()[:, None]*y))
    return y[[0, -1]]


def scalar_defect(matrix):
    """Spectral norm after subtracting the scalar part."""
    return np.linalg.norm(matrix-np.eye(2)*np.trace(matrix)/2, 2)


def denominators(gap, h, middle):
    if not (h > gap > 0 and middle > 0):
        raise ValueError("positive gap and off-shell energies required")
    return np.array([h, middle, h-gap])


def four_amplitudes(w, gap=GAP, h=H, middle=K):
    """Three invariant tensor coefficients. Sum all 24 coherent time orders."""
    denominators(gap, h, middle)
    w = np.asarray(w)
    if w.shape[-1] != 4 or np.any(w < 0) or not np.allclose(
            w.sum(axis=-1), gap, atol=0., rtol=1e-12):
        raise ValueError("four nonnegative energies summing to the release")
    first = 1/(h+w)
    last = 1/(h-w)
    result = []
    for i, j, k, l in PAIRINGS:
        term = ((first[..., i]+first[..., j])*(last[..., k]+last[..., l])
                /(middle+w[..., i]+w[..., j]))
        term += ((first[..., k]+first[..., l])*(last[..., i]+last[..., j])
                 /(middle+w[..., k]+w[..., l]))
        result.append(term)
    return np.stack(result, axis=-1)


def tensor_norm(coeff):
    """Gram matrix of the three delta pairings in the five-dimensional STF space."""
    return 20*np.sum(coeff**2, axis=-1)+5*np.sum(coeff, axis=-1)**2


def brute_tensor(w, gap=GAP, h=H, middle=K):
    """Independent contraction, explicit Bose permutations and 625 components."""
    offsets = denominators(gap, h, middle)
    tensor = np.zeros((5,)*4)
    for order in permutations(range(4)):
        q = np.cumsum(np.array(w)[list(order)])[:3]
        weight = 1/np.prod(offsets+q)
        for i in range(5):
            for j in range(5):
                indices = np.empty(4, dtype=int)
                indices[list(order)] = (i, i, j, j)
                tensor[tuple(indices)] += weight
    return np.sum(tensor**2)


@lru_cache(maxsize=12)
def simplex(order):
    """Stick breaking for Dirichlet(6,6,6,6), normalized expectation."""
    if order < 1:
        raise ValueError("positive quadrature order required")
    rules = [roots_jacobi(order, b-1, 5) for b in (18, 12, 6)]
    u, v, t = np.meshgrid(*[(r[0]+1)/2 for r in rules], indexing='ij')
    weights = np.prod(np.meshgrid(*[r[1]/r[1].sum() for r in rules], indexing='ij'), axis=0)
    y = np.stack((u, (1-u)*v, (1-u)*(1-v)*t, (1-u)*(1-v)*(1-t)), axis=-1)
    return y.reshape(-1, 4), weights.ravel()


def four_width(gap=GAP, h=H, middle=K, order=12):
    """Leading Γ4/(G_N^4 Q0^8), with a single five-component STF vertex of unit strength."""
    shares, weights = simplex(order)
    coefficients = four_amplitudes(shares*gap, gap, h, middle)
    return PRE*DIRICHLET*gap**23*(weights@tensor_norm(coefficients))


def width_bounds(gap=GAP, h=H, middle=K):
    """Analytic positive lower and upper bounds from the virtual denominators."""
    offsets = denominators(gap, h, middle)
    base = PRE*DIRICHLET*gap**23*105*8**2
    return base/np.prod(offsets+gap)**2, base/np.prod(offsets)**2


def output_density(p, sign=1., visibility=1.):
    """Exterior vacuum and a normalized four-graviton packet. p is conditional."""
    if not 0 <= p <= 1 or not 0 <= visibility <= 1 or sign not in (-1, 1):
        raise ValueError("probabilities and binary phase")
    cross = sign*visibility*np.sqrt(p)/2
    return np.array([[1-p/2, cross], [cross, p/2]])


def phase_distance(p, visibility=1.):
    diff = output_density(p, 1., visibility)-output_density(p, -1., visibility)
    return .5*np.abs(np.linalg.eigvalsh(diff)).sum()


def factorized():
    """Two copies with a common spin-2 auxiliary multiplet per copy.

    Reverse the second block so the two scalar inputs are again first and last.
    """
    e = np.r_[GAP, np.full(5, GAP+H), np.full(5, H), 0.]
    q = np.zeros((5, 12, 12))
    for j in range(5):
        q[j, 0, j+1] = q[j, j+1, 0] = 1
        q[j, -1, -2-j] = q[j, -2-j, -1] = 1
    return e, q


def response_span(e, q):
    """Exact compression test by breadth-first span closure.

    For integer vertices and energies on the 1/10 grid. Span columns are
    the two images of the inputs under a common word of frequency blocks.
    No truncation in word length. Halt at a non-scalar witness or closure.
    """
    from math import gcd
    e10 = np.rint(10*e).astype(int)
    if not np.allclose(e10/10, e, atol=1e-12, rtol=0.) or not np.array_equal(q, np.rint(q)):
        raise ValueError("use integral vertices and energies in tenths")
    ops = {}
    for a, i, j in zip(*np.nonzero(q)):
        key = (int(a), int(e10[i]-e10[j]))
        ops.setdefault(key, []).append((int(i), int(j), int(q[a, i, j])))
    size = 2*len(e)
    identity = [1]+[0]*(size-2)+[1]
    pivots = {0: identity}
    queue = [(identity, 0)]
    for vec, depth in queue:
        for entries in ops.values():
            v = [0]*size
            for i, j, x in entries:
                v[2*i] += x*vec[2*j]
                v[2*i+1] += x*vec[2*j+1]
            if v[0] != v[-1] or v[1] or v[-2]:
                return depth+1, len(pivots)
            for k, u in pivots.items():
                if v[k]:
                    v = [u[k]*b-v[k]*a for a, b in zip(u, v)]
            if any(v):
                div = gcd(*v)
                v = [x//div for x in v]
                pivots[next(i for i, x in enumerate(v) if x)] = v
                queue.append((v, depth+1))
    return None, len(pivots)


def pair_bridge(gap=GAP, h=H, order=40):
    """Unit bridge from the lower endpoint to the upper endpoint's virtual d state.

    Multiply by epsilon² G_N² Q0^4 for this partial two-graviton width.
    """
    if h <= 0 or gap <= 0:
        raise ValueError("positive gap and virtual offset required")
    x, w = roots_jacobi(order, 5, 5)
    shape = 1/(h+gap*(1+x)/2)+1/(h+gap*(1-x)/2)
    return 2*pi/2*5/(5*pi)**2*(gap/2)**11*(w@(shape**2))


def projected_channel(p, phase=0.):
    """Isometry on the excited/lower pair into source times exterior, no clock."""
    if not 0 <= p <= 1:
        raise ValueError("probability out of range")
    amp = np.array([[np.sqrt(1-p), 0.],
                    [np.exp(1j*phase), np.sqrt(p)]])/np.sqrt(2)
    return amp.T @ amp.conj()


def relational_clock(angle, sign=1):
    """Condition a stationary total-energy state on an internal clock outcome.

    Both qubits have energies (gap,0). The returned probabilities describe the
    clock outcome and the compact configuration conditional on that outcome.
    """
    if sign not in (1, -1):
        raise ValueError("binary relative phase")
    state = np.array([[0., 1.], [sign, 0.]])/np.sqrt(2)
    clock = np.array([np.exp(-1j*angle), 1.])/np.sqrt(2)
    selected = state @ clock.conj()
    norm = np.vdot(selected, selected).real
    return norm, abs(selected.sum())**2/(2*norm)
