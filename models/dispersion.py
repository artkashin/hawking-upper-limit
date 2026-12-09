"""Stationary 1+1 dispersive branch diagnostic, not a scattering solver."""
import numpy as np
from scipy.optimize import brentq


def comoving_frequency(momentum, dispersion):
    """Odd F(p) in UV units p = ck/Lambda, F = Omega/Lambda."""
    if dispersion == "linear":
        return momentum
    if dispersion == "superluminal":
        return momentum * np.hypot(1, momentum)
    if dispersion == "bounded":
        return np.tanh(momentum)
    raise ValueError(f"Unknown dispersion: {dispersion}")


def turning_frequency(flow_speed):
    """Maximum lab frequency of bounded F positive-momentum branch at v=-b."""
    if not 0 < flow_speed < 1:
        raise ValueError("Expected a subsonic flow speed in (0, 1).")
    p_star = np.arccosh(1 / np.sqrt(flow_speed))
    return np.tanh(p_star) - flow_speed * p_star


def bounded_roots(omega, flow_speed):
    """Positive lab frequency roots on signed bounded branch in subsonic flow."""
    b = flow_speed
    maximum = turning_frequency(b)
    if omega <= 0:
        raise ValueError("Expected positive lab frequency.")
    p_star = np.arccosh(1 / np.sqrt(b))
    residual = lambda p: np.tanh(p) - b*p - omega
    negative = brentq(residual, -(omega+2)/b, -p_star)
    if np.isclose(omega, maximum, rtol=8*np.finfo(float).eps, atol=0):
        return [negative, p_star]
    if omega > maximum:
        return [negative]
    return [
        negative, brentq(residual, 0, p_star),
        brentq(residual, p_star, (omega+2)/b),
    ]


def inverse_ray_residue(dispersion, omega, kappa, radius):
    """Numerical contour integral of x(p) dp / (2 pi i).

    Dimensionless p and x use UV units; v=-1+kappa*x. The contour encloses
    p=0 and stays inside the nearest complex branch point/pole (radius < 1).
    """
    if not 0 < radius < 1:
        raise ValueError("Contour radius must lie in (0, 1).")
    p = radius * np.exp(2j*np.pi*np.arange(2048)/2048)
    # Choose the analytic sqrt near p=0 instead of the real-axis hypot.
    f = p * np.sqrt(1 + p*p) if dispersion == "superluminal" else comoving_frequency(p, dispersion)
    return np.mean((omega + p - f) / kappa)
