"""Phase 14 spectral and scattering controls in units with c = hbar = 1."""

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal


def mass_packet(mass, time, low=1.0, high=2.0, momentum=0.0):
    """Flat normalized packet on a mass interval, in a fixed momentum fiber."""
    if not 0 < low < high:
        raise ValueError("a positive mass interval of nonzero width is required")
    mass = np.asarray(mass)
    inside = (low <= mass) & (mass <= high)
    return inside * np.exp(-1j * np.hypot(mass, momentum) * time) / np.sqrt(high - low)


def packet_overlap(time, low=1.0, high=2.0, momentum=0.0):
    """Autocorrelation from quadrature. Its modulus need not be conserved."""
    def integrand(mass):
        return mass_packet(mass, 0, low, high, momentum).conj() * mass_packet(
            mass, time, low, high, momentum
        )

    return quad(integrand, low, high, complex_func=True, epsabs=1e-12)[0]


def pair_phase_space(energy, first, second):
    """Dimensionless two-body phase space, with the constant 1/(8 pi) omitted."""
    if first < 0 or second < 0:
        raise ValueError("rest masses must be nonnegative")
    energy = np.asarray(energy, dtype=float)
    lower = first + second
    difference = abs(first - second)
    safe = np.maximum(energy, lower) if lower > 0 else np.maximum(energy, 1.0)
    if lower == 0:
        return (energy > 0).astype(float)
    phase = np.sqrt((safe - lower) * (safe + lower) * (safe - difference) * (safe + difference))
    return phase / safe**2


def composite_density(s, mass):
    """KL density of :phi²: for one canonically normalized real scalar in 4D."""
    return pair_phase_space(np.sqrt(np.maximum(s, 0)), mass, mass) / (8 * np.pi**2)


def matching_spectral_moments(scale, mass=1.0):
    """Independently integrate exp(-scale*s) against KL and relative phase space."""
    if scale <= 0 or mass <= 0:
        raise ValueError("scale and constituent mass must be positive")
    kl = quad(lambda s: np.exp(-scale*s) * composite_density(s, mass), 4*mass**2, np.inf,
              epsabs=3e-14, epsrel=3e-12)[0]

    def relative_integrand(q):
        energy = np.hypot(q, mass)
        return q**2 / (np.pi**2 * energy) * np.exp(-4 * scale * energy**2)

    relative = quad(relative_integrand, 0, np.inf, epsabs=3e-14, epsrel=3e-12)[0]
    return kl, relative


def threshold_weight(energy, edge):
    """Minus the upper-lip imaginary part of sqrt(edge - z)."""
    return np.sqrt(np.maximum(np.asarray(energy) - edge, 0.0))


def isolated_zero_amplitude(mass):
    """Entire amplitude with two isolated exact zeros."""
    return (np.asarray(mass) - 1.0) * (np.asarray(mass) - 2.0)


def flat_activation(mass, edge):
    """A supplied infinitely differentiable profile, nonanalytic at its edge."""
    difference = np.asarray(mass, dtype=float) - edge
    denominator = np.where(difference > 0, difference, 1.0)
    return np.where(difference > 0, np.exp(-1.0 / denominator**2), 0.0)


def scattering_matrix(energy, elastic=0.25, mixing=0.6):
    """One fixed real K kernel on open two-body channels, flux normalized.

    The incident system has constituents of masses 1 and 0. The excited
    outgoing system has constituents of masses 1.5 and 0.5. Its threshold
    follows from two-body kinematics. This is an on-shell unitary model.
    """
    if energy <= 1:
        raise ValueError("the incident channel must be open")
    incoming_phase = float(pair_phase_space(energy, 1.0, 0.0))
    outgoing_phase = float(pair_phase_space(energy, 1.5, 0.5))
    rows = [[elastic * incoming_phase]]
    if outgoing_phase > 0:
        off_diagonal = mixing * np.sqrt(incoming_phase * outgoing_phase)
        rows = [[elastic * incoming_phase, off_diagonal], [off_diagonal, 0.0]]
    kernel = np.array(rows)
    identity = np.eye(len(kernel))
    return np.linalg.solve(identity - 1j * kernel, identity + 1j * kernel)


def leading_soft_factor(omega, momentum=1.0, mass=1.0):
    """A plus-polarized graviton normal to right-angle, equal-mass CM scattering.

    The common gravitational prefactor kappa_g/2 is set to one.
    """
    omega = np.asarray(omega, dtype=float)
    if np.any(omega <= 0) or mass <= 0:
        raise ValueError("positive soft energy and mass are required")
    return -2 * np.sqrt(2) * momentum**2 / (np.hypot(momentum, mass) * omega)


def surface_potential(momentum):
    """Boundary dispersion from onsite -1 and nearest-neighbor x hopping 1/4."""
    return -1 + 0.5 * np.cos(momentum)


def surface_mode(momentum, bulk_center=4.0):
    """Return (eigenvalue, probability on boundary, recurrence root), when bound."""
    potential = surface_potential(momentum)
    if abs(potential) <= 1.0:
        return None
    root = 1.0 / potential
    return bulk_center + potential + root, 1.0 - root**2, root


def finite_surface_mode(momentum, rows, bulk_center=4.0):
    """Lowest eigensolution on a slab with Dirichlet closure behind the surface."""
    if rows < 2:
        raise ValueError("the slab needs at least two rows")
    diagonal = np.full(rows, bulk_center, dtype=float)
    diagonal[0] += surface_potential(momentum)
    values, vectors = eigh_tridiagonal(diagonal, np.ones(rows - 1), select="i", select_range=(0, 0))
    return values[0], abs(vectors[0, 0])**2
