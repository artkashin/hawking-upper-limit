"""Exploratory Planck-unit models with explicit energy and rate semantics."""

from __future__ import annotations

from dataclasses import dataclass
from math import asin, pi, sin, sqrt


@dataclass(frozen=True)
class LadderState:
    mass: float
    daughter_masses: tuple[float, ...]

    def radiative_channels(self) -> tuple[float, ...]:
        """Rest-frame photon energies for stipulated adjacent-type transitions."""
        return tuple(
            (self.mass**2 - daughter**2) / (2 * self.mass)
            for daughter in self.daughter_masses
            if 0 < daughter < self.mass
        )


def evaporating_mass(initial_mass: float, luminosity_coefficient: float, time: float) -> float:
    """Continuous mass-loss extrapolation dM/dt = -k/M^2 up to zero."""
    return max(0.0, initial_mass**3 - 3 * luminosity_coefficient * time) ** (1 / 3)


def coherent_transfer_fraction(coupling: float, time: float) -> float:
    """Receiver occupation for an exactly resonant two-state transfer, hbar=1."""
    return sin(coupling * time) ** 2


def coherent_transfer_window(coupling: float) -> tuple[float, float, float]:
    """First 10%, 90% and 100% transfer times; fixed initial and final states."""
    return (
        asin(sqrt(0.1)) / coupling,
        asin(sqrt(0.9)) / coupling,
        pi / (2 * coupling),
    )


def log_width_suppressed(mass: float, action: float) -> float:
    """Log(Gamma/Gamma0) for a positive width at every positive model mass."""
    return -action / mass**2


def full_release_powers(mass: float) -> dict[str, float]:
    """C resources with dimensionless clocks; mass is in m_Pl."""
    return {
        "crossing": 0.5,
        "Planck": mass,
        "Compton": mass**2,
        "time proportional to M²": 1 / mass,
        "competing times 1 + M²": mass / (1 + mass**2),
    }


def interval_crossings(cap: float) -> tuple[float, float] | None:
    """For P=M/(1+M^2), return the two positive cuts when an interval is excluded."""
    if not 0 < cap < 0.5:
        return None
    root = sqrt(1 - 4 * cap**2)
    high = (1 + root) / (2 * cap)
    return 1 / high, high
