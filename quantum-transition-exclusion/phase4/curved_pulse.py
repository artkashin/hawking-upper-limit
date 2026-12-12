"""Conformally coupled scalar production in a prescribed smooth FLRW metric."""

from __future__ import annotations

from dataclasses import dataclass
from math import exp, expm1, hypot, isfinite, log, pi, sqrt, tanh
from typing import NamedTuple

from scipy.integrate import quad, solve_ivp


LOG_TWO = log(2)


def log_sinh(x: float) -> float:
    return x + log(-expm1(-2 * x)) - LOG_TWO


class ODEOccupation(NamedTuple):
    count: float
    wronskian_error: float


@dataclass(frozen=True)
class ProducedDensity:
    log_number: float
    mean_energy: float

    @property
    def log_energy_density(self) -> float:
        return self.log_number + log(self.mean_energy) if self.mean_energy > 0 else -float("inf")


@dataclass(frozen=True)
class MetricPulse:
    initial_scale: float
    final_scale: float
    conformal_time: float

    def __post_init__(self) -> None:
        if not all(isfinite(x) and x > 0 for x in
                   (self.initial_scale, self.final_scale, self.conformal_time)):
            raise ValueError("the scale factors and transition time must be finite and positive")

    @property
    def half_change(self) -> float:
        return (self.final_scale - self.initial_scale) * (self.final_scale + self.initial_scale) / 2

    def metric_scale_squared(self, time: float) -> float:
        return self.initial_scale**2 + self.half_change * (1 + tanh(time / self.conformal_time))

    def frequencies(self, mass: float, momentum: float) -> tuple[float, float]:
        if mass < 0 or momentum < 0:
            raise ValueError("use a nonnegative particle mass and momentum magnitude")
        return hypot(momentum, mass * self.initial_scale), hypot(momentum, mass * self.final_scale)

    def log_occupation(self, mass: float, momentum: float) -> float:
        w_in, w_out = self.frequencies(mass, momentum)
        if mass == 0 or self.half_change == 0:
            return -float("inf")

        # Evaluate the frequency difference without subtracting nearly equal roots.
        pi_tau = pi * self.conformal_time
        scaled_difference = pi_tau * abs(self.half_change) * mass**2 / (w_in + w_out)
        return 2 * log_sinh(scaled_difference) - log_sinh(pi_tau*w_in) - log_sinh(pi_tau*w_out)

    def ode_occupation(
        self, mass: float, momentum: float, padding: float = 14, relative_tolerance: float = 3e-11
    ) -> ODEOccupation:
        w_in, w_out = self.frequencies(mass, momentum)
        if w_in == 0 or w_out == 0 or padding <= 0:
            raise ValueError("the oscillator must have nonzero asymptotic frequencies and time span")

        def derivative(t: float, state: tuple[complex, complex]) -> tuple[complex, complex]:
            amplitude, velocity = state
            frequency_squared = momentum**2 + mass**2 * self.metric_scale_squared(t)
            return velocity, -frequency_squared * amplitude

        edge = padding * self.conformal_time
        normalization = 1 / sqrt(2*w_in)
        result = solve_ivp(
            derivative, (-edge, edge), (normalization + 0j, -1j*w_in*normalization),
            method="DOP853", rtol=relative_tolerance, atol=1e-13,
        )
        if not result.success:
            raise ArithmeticError(result.message)
        mode, velocity = result.y[:, -1]
        alpha = (w_out*mode + 1j*velocity) / sqrt(2*w_out)
        beta = (w_out*mode - 1j*velocity) / sqrt(2*w_out)
        return ODEOccupation(abs(beta)**2, abs(alpha)**2 - abs(beta)**2 - 1)

    def produced_density(self, mass: float, tolerance: float = 1e-10) -> ProducedDensity:
        """Out physical number density and mean out energy, above the out vacuum."""
        reference = self.log_occupation(mass, 0)
        if reference == -float("inf"):
            return ProducedDensity(reference, 0)

        def integrand(momentum: float) -> float:
            return momentum**2 * exp(self.log_occupation(mass, momentum) - reference)

        def energy_integrand(momentum: float) -> float:
            return integrand(momentum) * hypot(momentum / self.final_scale, mass)

        # The profile is smooth, isotropic and exponentially small at very large k.
        number, _ = quad(integrand, 0, float("inf"), epsabs=tolerance, epsrel=tolerance)
        energy, _ = quad(energy_integrand, 0, float("inf"), epsabs=tolerance, epsrel=tolerance)
        normalizing_volume = 2*pi**2 * self.final_scale**3
        return ProducedDensity(reference + log(number / normalizing_volume), energy / number)

    def curvature_scale(self, time: float) -> float:
        """K^(1/4) in units of the model energy; K is the Kretschmann scalar."""
        a_squared = self.metric_scale_squared(time)
        a = sqrt(a_squared)
        h = tanh(time / self.conformal_time)
        first = self.half_change * (1-h*h) / self.conformal_time
        second = -2 * h * first / self.conformal_time
        a_first = first / (2*a)
        a_second = second / (2*a) - first**2 / (4*a**3)
        hubble = a_first / a_squared
        acceleration = a_second / a**3 - a_first**2 / a**4
        return (12*(acceleration**2 + hubble**4))**0.25
