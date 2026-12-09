"""Schwarzschild scales and explicitly limited emission models."""
import numpy as np
from scipy.constants import G, c, hbar, k

M_PLANCK = np.sqrt(hbar * c / G)
L_PLANCK = np.sqrt(hbar * G / c**3)
T_PLANCK = L_PLANCK / c


def schwarzschild(mass):
    """SI results. The lifetime is the constant-coefficient blackbody proxy."""
    mass = np.asarray(mass, dtype=float)
    if np.any(~np.isfinite(mass) | (mass <= 0)):
        raise ValueError("Mass must be finite and positive.")
    radius = 2 * G * mass / c**2
    kappa = c / (2 * radius)
    return {
        "radius_m": radius,
        "kappa_per_s": kappa,
        "peeling_time_s": 1 / kappa,
        "temperature_K": hbar * kappa / (2 * np.pi * k),
        "kretschmann_per_m4": 12 / radius**4,
        "lifetime_proxy_s": 5120 * np.pi * G**2 * mass**3 / (hbar * c**4),
    }


def planck_log_number(x):
    """Log occupation for x = 2 pi omega / kappa > 0."""
    x = np.asarray(x, dtype=float)
    return -x - np.log(-np.expm1(-x))


def photon_log_soft_proxy(z):
    """Log of a per-mode proxy: z^4 n(4 pi z), z = omega r_s/c << 1."""
    z = np.asarray(z, dtype=float)
    return 4 * np.log(z) + planck_log_number(4 * np.pi * z)


def recoil_fraction_limit(final_mass_fraction):
    """Max radiation energy / initial rest energy for net null radiation."""
    return (1 - np.asarray(final_mass_fraction)**2) / 2


def log_tunneling_weight(mu, fraction):
    """Formal exponential weight with spherical shell energy E=f Mc^2.

    Shell has zero net spatial momentum. This is not a normalized spectrum
    or a controlled extrapolation to a horizonless final state.
    """
    f = np.asarray(fraction, dtype=float)
    return np.where((f > 0) & (f < 1), -4 * np.pi * mu**2 * f * (2-f), -np.inf)
