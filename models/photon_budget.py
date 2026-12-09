"""Formal photon-only emission and energy budgets in Planck units."""

from dataclasses import dataclass

import numpy as np
from scipy.constants import c
from scipy.special import roots_legendre, zeta

from models.semiclassical import M_PLANCK, T_PLANCK

E_PLANCK = M_PLANCK*c*c
P_PLANCK = E_PLANCK/T_PLANCK
MEAN_OVER_T = np.pi**4/(30*zeta(3))
POWER_COEFF = 1/(15360*np.pi)
ENERGY_COEFF = MEAN_OVER_T/(8*np.pi)
RATE_COEFF = POWER_COEFF/ENERGY_COEFF

MODELS = {
    "blackbody": (-2, -1, -1),
    "schwarzschild": (-2, -1, -1),
    "truncated_blackbody": (4, 3, 1),
    "truncated_greybody": (8, 7, 1),
    "microcanonical": (10, 9, 1),
    "tunneling": (10, 9, 1),
    "recoil": (8, 7, 1),
}
UNRESTRICTED = {"blackbody", "schwarzschild"}
QUAD_POINTS, QUAD_WEIGHTS = roots_legendre(144)
QUAD_POINTS = (QUAD_POINTS+1)/2
QUAD_WEIGHTS = QUAD_WEIGHTS/2


@dataclass(frozen=True)
class Moments:
    number: float
    power: float
    mass_drift: float

    @property
    def mean(self):
        return self.power/self.number

    @property
    def interval(self):
        return 1/self.number


def occupation(x):
    return np.exp(-4*np.pi*x)/(-np.expm1(-4*np.pi*x))


def density_kernel(mu, f, greybody, mode):
    """dN/(dt de) at e=f*mu, before an applicable support mask.

    The microcanonical sum is integrated by exchange of sum and integral
    in moments to retain its exact occupancy steps without sampling them.
    """
    x = 2*mu**2*np.asarray(f)
    if mode == "microcanonical":
        maximum = int(np.ceil(1/np.min(f)))
        if maximum > 12000:
            raise ValueError("Use the exchanged integral for extremely soft microcanonical modes.")
        fraction = np.arange(1, maximum+1)[:, None]*np.atleast_1d(f)
        terms = np.exp(-4*np.pi*mu**2*np.minimum(fraction, 1)*(2-np.minimum(fraction, 1)))
        population = np.sum(np.where(fraction <= 1, terms, 0), axis=0)
    elif mode == "tunneling":
        population = np.exp(-4*np.pi*mu**2*f*(2-f))
    else:
        population = occupation(x)
    geometry = x*x if mode in {"blackbody", "truncated_blackbody"} else greybody(x)
    return geometry*population/np.pi


def mass_loss_fraction(f):
    """Invariant mass decrement divided by initial M for one photon."""
    return 2*f/(1+np.sqrt(1-2*f))


def moments(mu, greybody, mode):
    """Photon rate, radiation power and expected invariant-mass drift."""
    if mode not in MODELS or not np.isfinite(mu) or mu <= 0:
        raise ValueError("Expected a recognized mode and a positive finite mass.")
    cap = np.inf if mode in UNRESTRICTED else (0.5 if mode == "recoil" else 1.)
    upper_x = min(7., 2*mu**2*cap)
    # Integrate in x. Scheme uses the entire physical support where it is
    # finite and narrower than the exponentially irrelevant tail x>7.
    x = upper_x*QUAD_POINTS
    fraction = x/(2*mu**2)
    weights = upper_x*QUAD_WEIGHTS/(2*mu*np.pi)
    if mode == "microcanonical":
        n = np.arange(1., 257.)[:, None]
        flux_weight = greybody(x/n)*weights/n*np.exp(-2*np.pi*x*(2-fraction))
        return Moments(float(np.sum(flux_weight)),
                       float(np.sum(flux_weight*x/n)/(2*mu)),
                       float(np.sum(flux_weight*x/n)/(2*mu)))
    kernel = density_kernel(mu, fraction, greybody, mode)*np.pi*weights
    number = np.sum(kernel)
    power = np.sum(kernel*x)/(2*mu)
    drift = np.sum(kernel*mu*mass_loss_fraction(fraction)) if mode == "recoil" else power
    return Moments(float(number), float(power), float(drift))


def limit(values, mu, profile):
    """Thin a spectrum uniformly, preserving the conditional energy law."""
    if profile == "constant_rate":
        scale = min(1., 1/values.number)
    elif profile == "mass_rate":
        scale = min(1., .01*mu**8/values.number)
    elif profile == "energy_rate":
        scale = min(1., .01*(values.mean/.1)**8/values.number)
    elif profile == "orthogonal_proxy":
        scale = min(1., 2*mu/(np.pi*values.number))
    elif profile == "constant_power":
        scale = min(1., 1/values.power)
    elif profile == "low_constant_power":
        scale = min(1., 1e-8/values.power)
    elif profile == "none":
        return values
    else:
        raise ValueError(f"Unknown limit: {profile}")
    return Moments(scale*values.number, scale*values.power, scale*values.mass_drift)


def baseline_thresholds():
    return {
        "light_crossing_equals_planck_time": .5,
        "blackbody_mean_equals_rest_energy": np.sqrt(ENERGY_COEFF),
        "peeling_equals_planck_time": .25,
        "ideal_lifetime_equals_planck_time": (3*POWER_COEFF)**(1/3),
        "photon_rate_equals_orthogonality_proxy": np.sqrt(np.pi*RATE_COEFF/2),
        "power_equals_planck_power": np.sqrt(POWER_COEFF),
        "mean_interval_equals_planck_time": RATE_COEFF,
    }
