"""Dimensional references and conditional Phase 10 budget comparisons."""

import numpy as np
from scipy.constants import G, c, hbar


PLANCK_MASS_KG = np.sqrt(hbar * c / G)
PLANCK_ENERGY_J = PLANCK_MASS_KG * c**2


def log_resource_ratio(mass, required_coefficient, available_coefficient, p, q):
    """Return log(R_required/R_available) for dimensionless masses M/M0."""
    x = np.asarray(mass, dtype=float)
    values = np.asarray([required_coefficient, available_coefficient, p, q])
    if not np.all(np.isfinite(x) & (x > 0)) or not np.all(np.isfinite(values)):
        raise ValueError("Mass must be positive and all inputs must be finite")
    if min(required_coefficient, available_coefficient) <= 0:
        raise ValueError("Resource coefficients must be positive")
    return np.log(required_coefficient) - np.log(available_coefficient) - (p + q) * np.log(x)


def hawking_action(mass):
    """Rest energy times Schwarzschild peeling time, divided by hbar."""
    return 4 * np.asarray(mass, dtype=float) ** 2


def qubit_transition_probability(action):
    """Exact rotation probability when action is |g|Δt/hbar for H = g σ_x."""
    return np.sin(action) ** 2


def opposite_photon_collision_invariant(first, second, rapidity):
    """Combined squared CM energy for positive, antiparallel photon energies."""
    rapidity = np.asarray(rapidity, dtype=float)
    return 4 * (first * np.exp(rapidity)) * (second * np.exp(-rapidity))
