"""Dimensionless exponential peeling and an explicit packet cutoff toy."""
import numpy as np
from scipy.special import sici


def bogoliubov_log_ratio(omega_over_kappa):
    """log(|beta|^2/|alpha|^2) from the exponential-map Mellin transform."""
    return -2 * np.pi * np.asarray(omega_over_kappa)


def affine_log_frequency(omega, kappa_a, kappa_u):
    """log precursor frequency for p = p_H - A exp(-kappa u)."""
    return np.log(omega) - np.log(kappa_a) + np.asarray(kappa_u)


def rectangular_packet_cutoff(x):
    """Integral of normalized sinc^2 from -infinity to x.

    x = bandwidth/(2 kappa) * log(Omega_cap/Omega_center).
    Its support is all real x even after the packet's center crosses the cap.
    """
    x = np.asarray(x, dtype=float)
    term = np.sin(x) * np.sinc(x / np.pi)
    return 0.5 + (sici(2 * x)[0] - term) / np.pi


def flux_gate(rate_over_threshold, model):
    """Log multiplier. Hard gate is posited; -inf marks exact zero by rule."""
    q = np.asarray(rate_over_threshold, dtype=float)
    if model == "standard":
        return np.zeros_like(q)
    if model == "smooth":
        return -q**2
    if model == "hard":
        return np.where(q < 1, 0.0, -np.inf)
    raise ValueError(f"Unknown model: {model}")


def horizonless_profile(kappa_u, epsilon):
    """Return p' and local peeling/kappa for a monotonic horizonless map."""
    exponential = np.exp(-np.asarray(kappa_u))
    slope = (epsilon + exponential) / (1 + exponential)
    rate = (1-epsilon)*exponential / ((1+exponential)*(epsilon+exponential))
    return slope, rate
