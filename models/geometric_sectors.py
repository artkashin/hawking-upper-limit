"""Phase 13 controls in dimensionless units. None models a quantum black-hole interior."""

import numpy as np
from scipy.linalg import expm
from scipy.special import eval_legendre, roots_legendre


def outgoing_vaidya(u, initial_mass=2.0, final_mass=0.75):
    """Return the Bondi mass and luminosity of a retarded exterior in G=c=1.

    The smooth mass profile is supplied, so this models balance and not the source.
    """
    if not 0 < final_mass <= initial_mass:
        raise ValueError("require 0 < final_mass <= initial_mass")
    s = np.clip(np.asarray(u, dtype=float), 0.0, 1.0)
    loss = initial_mass - final_mass
    mass = initial_mass - loss * s**3 * (10.0 - 15.0 * s + 6.0 * s**2)
    luminosity = 30.0 * loss * s**2 * (1.0 - s)**2
    return mass, luminosity


def axial_flux_moments(max_degree, order):
    """Return normalized axisymmetric flux moments for a sphere and antipodal beams.

    The beam distribution is a classical comparison, not the charge eigenstate
    of the rotationally invariant two-photon quantum state.
    """
    cos_angle, weights = roots_legendre(order)
    degrees = np.arange(max_degree + 1)
    spherical = eval_legendre(degrees[:, None], cos_angle) @ weights / 2.0
    antipodal = (1.0 + (-1.0) ** degrees) / 2.0
    return spherical, antipodal


def oscillator_response(omega, gap, matrix_element, eta):
    """Retarded two-level susceptibility with an explicit positive regulator."""
    if gap <= 0 or np.any(np.asarray(eta) <= 0):
        raise ValueError("gap and regulator must be positive")
    z = np.asarray(omega, dtype=float) + 1j * eta
    return abs(matrix_element)**2 * (1 / (gap - z) + 1 / (gap + z))


def two_body_cm(total_energy, daughter_mass):
    """On-shell massive body and massless quantum energies in their CM frame."""
    if not 0 < daughter_mass < total_energy:
        raise ValueError("require 0 < daughter_mass < total_energy")
    photon = (total_energy - daughter_mass) * (total_energy + daughter_mass) / (2 * total_energy)
    return total_energy - photon, photon


def reactivation_hamiltonian(coupling=0.1):
    """Return a fixed Hermitian model in the ordered basis ground, in, excited, out.

    The last three basis vectors have a shared free energy and zero total spatial
    momentum. Ground is the stable isolated no-photon preparation. This is a
    resonant finite system, so its transfer time is not a scattering lifetime.
    """
    hamiltonian = np.diag([1.0, 2.0, 2.0, 2.0])
    hamiltonian[1, 2] = hamiltonian[2, 1] = coupling
    hamiltonian[2, 3] = hamiltonian[3, 2] = coupling
    return hamiltonian


def reactivation_evolution(time, coupling=0.1):
    """Unitary evolution of all four preparations under the same Hamiltonian."""
    return expm(-1j * time * reactivation_hamiltonian(coupling))
