"""Numerical spin-zero Schwarzschild transmission at selected real frequencies."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, sqrt

from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class ScatteringResult:
    transmission: float
    reflected_fraction: float
    flux_relative_error: float


def _potential(radius: float, mass_squared: float, angular: int) -> tuple[float, float]:
    lapse = 1 - 2/radius
    barrier = mass_squared + angular/radius**2 + 2/radius**3
    radial_derivative = (
        2*barrier/radius**2 - lapse*(2*angular/radius**3 + 6/radius**4)
    )
    return lapse * barrier, radial_derivative


def scalar_transmission(
    mass: float, frequency: float, mode: int, *, far_radius: float = 240.0,
    horizon_offset: float = 2e-6, relative_tolerance: float = 2e-9,
) -> ScatteringResult:
    """Match ingoing horizon data to flux-normalized local WKB waves.

    Radius and tortoise coordinate are in Schwarzschild mass units. The
    inputs mass and frequency are their products with the hole mass.
    """
    if not (isfinite(mass) and isfinite(frequency) and 0 <= mass < frequency
            and mode >= 0 and 0 < horizon_offset < 0.1 and far_radius > 2.1):
        raise ValueError("use an above-threshold scalar frequency and finite exterior radius")
    start = 2 + horizon_offset
    angular = mode*(mode+1)
    mass_squared, frequency_squared = mass**2, frequency**2

    def derivative(radius: float, state: tuple[complex, complex]) -> tuple[complex, complex]:
        wave, tortoise_derivative = state
        potential, _ = _potential(radius, mass_squared, angular)
        lapse = 1 - 2/radius
        return tortoise_derivative/lapse, (potential-frequency_squared)*wave/lapse

    result = solve_ivp(
        derivative, (start, far_radius), (1+0j, -1j*frequency),
        method="DOP853", rtol=relative_tolerance, atol=1e-11,
    )
    if not result.success:
        raise ArithmeticError(result.message)
    wave, tortoise_derivative = result.y[:, -1]
    potential, radial_slope = _potential(far_radius, mass_squared, angular)
    if frequency_squared <= potential:
        raise ValueError("matching radius lies outside the oscillatory asymptotic region")
    local_k = sqrt(frequency_squared-potential)
    k_slope = -(1 - 2/far_radius)*radial_slope / (2*local_k)
    # The envelope of a fixed-flux WKB wave is proportional to k^(-1/2).
    corrected = tortoise_derivative + 0.5*k_slope/local_k*wave
    incoming = (wave + 1j*corrected/local_k)/2
    reflected = (wave - 1j*corrected/local_k)/2
    incoming_flux = local_k*abs(incoming)**2
    relative_flux_error = abs((wave.conjugate()*tortoise_derivative).imag/frequency + 1)
    return ScatteringResult(frequency/incoming_flux, abs(reflected/incoming)**2,
                            relative_flux_error)
