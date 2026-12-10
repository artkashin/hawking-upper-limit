"""Spectral, variational and scattering controls for Phase 11."""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import dawsn, erfcx

from models.photon_greybody import transmission


def dirichlet_modes(length, count):
    """Frequencies of the positive modes for a one-dimensional Dirichlet cavity."""
    if length <= 0 or count < 0:
        raise ValueError("A positive length and a nonnegative mode count are required")
    return np.pi * np.arange(1, count + 1) / length


def outgoing_waveguide_flux(frequency, cutoff, amplitude=1.0):
    """Time-averaged flux of the outgoing harmonic half-line solution."""
    omega = np.asarray(frequency, dtype=float)
    if np.any(omega < 0) or cutoff < 0:
        raise ValueError("Frequency and cutoff must be nonnegative")
    # The square-root argument follows from the propagating branch of the PDE.
    wave_number = np.sqrt(np.maximum(0.0, (omega - cutoff) * (omega + cutoff)))
    return 0.5 * amplitude**2 * omega * wave_number


def pitchfork_flow(parameter, amplitude):
    """Gradient flow for a quartic energy with a continuous bifurcation."""
    return parameter * amplitude - amplitude**3


def gaussian_energy(radius, mass):
    """Gaussian trial energy for Schrödinger–Poisson at G = hbar = m = 1."""
    return 3 * mass / (4 * radius**2) - mass**2 / (np.sqrt(2 * np.pi) * radius)


@dataclass(frozen=True)
class RadialGroundState:
    radius: np.ndarray
    radial_mass_density: np.ndarray
    eigenvalue: float
    kinetic_energy: float
    gravitational_energy: float
    half_mass_radius: float
    relative_residual: float
    iterations: int


def schrodinger_poisson_ground_state(outer_radius, cells, *, tolerance=1e-10):
    """Compute the unit-normalized spherical ground-state candidate by iteration.

    Solve the lowest Dirichlet eigenpair for u = sqrt(4 pi) r psi in a box.
    Update the Newtonian potential using spherical mass shells, with the
    potential normalized at infinity. This is a finite-box approximation.
    """
    if outer_radius <= 0 or cells < 4 or tolerance <= 0:
        raise ValueError("Use a positive radius and tolerance and at least four cells")
    dr = outer_radius / cells
    radius = dr * np.arange(1, cells)
    diagonal = np.full(radius.size, 1 / dr**2)
    off_diagonal = np.full(radius.size - 1, -0.5 / dr**2)
    potential = -1 / np.sqrt(radius**2 + 1)
    for iteration in range(1, 1501):
        eigenvalues, vectors = eigh_tridiagonal(
            diagonal + potential, off_diagonal, select="i", select_range=(0, 0)
        )
        u = vectors[:, 0] / np.sqrt(dr)
        density = u**2
        shell_mass = density * dr
        inside = np.cumsum(shell_mass) - 0.5 * shell_mass
        shell_potential = shell_mass / radius
        outside = np.cumsum(shell_potential[::-1])[::-1] - 0.5 * shell_potential
        updated = -(inside / radius + outside)
        if np.max(np.abs(updated - potential)) <= tolerance:
            break
        potential = 0.5 * (potential + updated)
    else:
        raise RuntimeError("Schrödinger–Poisson iteration did not converge")

    kinetic_vector = diagonal * u
    kinetic_vector[:-1] += off_diagonal * u[1:]
    kinetic_vector[1:] += off_diagonal * u[:-1]
    eigenvalue = float(eigenvalues[0])
    residual = kinetic_vector + (updated - eigenvalue) * u
    relative_residual = np.sqrt(dr * np.dot(residual, residual)) / abs(eigenvalue)
    kinetic = dr * np.dot(u, kinetic_vector)
    gravitational = 0.5 * np.dot(updated, shell_mass)
    half_mass = np.interp(0.5, inside, radius)
    return RadialGroundState(
        radius, density, eigenvalue, kinetic, gravitational, half_mass,
        relative_residual, iteration
    )


@dataclass(frozen=True)
class MaxwellScattering:
    transmission: float
    reflection: float
    flux_defect: float


def schwarzschild_maxwell_scattering(frequency, ell=1, *, outer_phase=60.0, tolerance=2e-9):
    """Reuse the Phase 4 tortoise-coordinate solver with a controlled match radius."""
    if frequency <= 0 or ell < 1 or outer_phase <= 0 or tolerance <= 0:
        raise ValueError("Use positive frequency and matching parameters, ell >= 1")
    transmitted, reflected = transmission(frequency, ell, outer_cycles=outer_phase, rtol=tolerance)
    return MaxwellScattering(transmitted, reflected, abs(1 - transmitted - reflected))


def friedrichs_bound_state(bare_energy, edge, coupling):
    """Return the dressed subcontinuum pole and its residue, if present.

    The continuum form factor squared is g² sqrt(E-edge) exp(-(E-edge)).
    Energies and the exponential scale are dimensionless model quantities.
    """
    if coupling <= 0:
        raise ValueError("This model expects a nonzero positive coupling")
    crossing = edge + coupling**2 * np.sqrt(np.pi)
    if bare_energy >= crossing:
        return None

    detuning = crossing - bare_energy

    # Solve for the square root of the gap so that a very shallow pole
    # remains resolved even when subtracting its gap from edge rounds off.
    def pole_equation(root):
        return detuning - root**2 - coupling**2 * np.pi * root * erfcx(root)

    gap_root = brentq(pole_equation, 0, np.sqrt(detuning) + 1,
                      xtol=np.finfo(float).tiny)
    separation = gap_root**2
    if separation < 1:
        # Derivative of the analytic self-energy, stable at the continuum edge.
        norm = coupling**2 * (
            np.pi * (1 + 2 * separation) * erfcx(gap_root) / (2 * gap_root)
            - np.sqrt(np.pi)
        )
    else:
        norm, _ = quad(lambda energy: coupling**2 * np.sqrt(energy) * np.exp(-energy)
                       / (separation + energy)**2, 0, np.inf, epsabs=1e-11)
    return edge - separation, 1 / (1 + norm)


def friedrichs_continuum_density(energy_above_edge, bare_energy, edge, coupling):
    """Scalar spectral density of the bare discrete vector on the open band."""
    if energy_above_edge <= 0 or coupling <= 0:
        raise ValueError("Use positive distance above the edge and positive coupling")
    root = np.sqrt(energy_above_edge)
    weight = coupling**2 * root * np.exp(-energy_above_edge)
    principal = coupling**2 * np.sqrt(np.pi) * (2 * root * dawsn(root) - 1)
    real_denominator = edge + energy_above_edge - bare_energy - principal
    return weight / (real_denominator**2 + (np.pi * weight)**2)
