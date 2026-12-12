"""Conditional Hawking flux bounds and a separate geometric-optics comparison."""

from __future__ import annotations

from math import exp, expm1, isfinite, log, log1p, pi, sqrt

from numpy.polynomial.laguerre import laggauss


THERMAL = 8*pi


def _parameters(black_hole_mass: float, species_mass: float, coefficient: float) -> tuple[float, float]:
    if not all(isfinite(x) and x > 0 for x in (black_hole_mass, species_mass, coefficient)):
        raise ValueError("use positive finite masses and luminosity coefficient")
    a = THERMAL * species_mass
    return a, a * black_hole_mass


def log_instantaneous_finite_bound(black_hole_mass: float, species_mass: float, last_mode: int) -> float:
    """Thermal cap on dN/dt for partial waves 0 through last_mode."""
    if last_mode < 0:
        raise ValueError("require at least the s-wave")
    _, x = _parameters(black_hole_mass, species_mass, 1)
    if x > 40:
        # The correction to the leading exponential is below float precision.
        bose_integral_log = -x
    elif x < log(2):
        bose_integral_log = log(-log(-expm1(-x)))
    else:
        bose_integral_log = log(-log1p(-exp(-x)))
    return 2*log(last_mode + 1) - log(16*pi**2 * black_hole_mass) + bose_integral_log


def log_finite_emission_bound(minimum_mass: float, species_mass: float, coefficient: float,
                              last_mode: int = 0) -> float:
    """Bound over evaporation from arbitrary higher mass to minimum_mass.

    Applies to the stated partial waves and assumes -dM/dt >= coefficient/M^2.
    """
    if last_mode < 0:
        raise ValueError("require at least the s-wave")
    a, x = _parameters(minimum_mass, species_mass, coefficient)
    normalization = 16*pi**2 * coefficient * a**2
    return (2*log(last_mode + 1) + log(x+1) - log(normalization)
            - x - log(-expm1(-x)))


def log_polynomial_emission_bound(minimum_mass: float, species_mass: float, coefficient: float,
                                  angular_coefficient: float) -> float:
    """Conditional all-mode bound for sum (2l+1)Gamma_l <= C (1 + (M omega)^2)."""
    if not isfinite(angular_coefficient) or angular_coefficient <= 0:
        raise ValueError("angular coefficient must be finite and positive")
    a, x = _parameters(minimum_mass, species_mass, coefficient)
    moment = (x + 1) + (x**3 + 5*x*x + 12*x + 12) / THERMAL**2
    normalization = 16*pi**2 * coefficient * a**2 / angular_coefficient
    return log(moment) - log(normalization) - x - log(-expm1(-x))


def capture_angular_momentum(specific_energy: float) -> float:
    """Critical timelike L/(M m) from the circular-orbit conditions."""
    if not isfinite(specific_energy) or specific_energy < 1:
        raise ValueError("an incident unbound massive particle needs finite E >= m")
    e2 = specific_energy**2
    discriminant = specific_energy * sqrt(9*e2 - 8)
    if e2 <= 4/3:
        radius = 8 / (4 - 3*e2 + discriminant)
    else:
        radius = (3*e2 - 4 + discriminant) / (2*(e2-1))
    # Derive j/e without subtracting r-3 in the ultra-relativistic limit.
    return specific_energy * radius**1.5 / (radius-2)


def log_ray_emission(minimum_mass: float, species_mass: float, coefficient: float,
                     order: int = 32) -> float:
    """Integrated ray-capture estimate, with dM/dt = -coefficient/M^2.

    Uses a continuous angular phase-space sum; this is not a wave bound.
    """
    a, x_min = _parameters(minimum_mass, species_mass, coefficient)
    nodes, weights = laggauss(order)
    total = 0.0
    for extra_mass, mass_weight in zip(nodes, weights):
        mass = minimum_mass + extra_mass / a
        x_mass = x_min + extra_mass
        for extra_frequency, freq_weight in zip(nodes, weights):
            specific = 1 + extra_frequency / x_mass
            angular = mass * species_mass * capture_angular_momentum(specific)
            bose_correction = -expm1(-x_mass-extra_frequency)
            total += mass_weight * freq_weight * mass * angular**2 / bose_correction
    return log(total / (16*pi**2 * coefficient*a)) - x_min
