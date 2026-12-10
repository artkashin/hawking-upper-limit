"""Physical reference scales and exact elementary recoil kinematics."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import pi, sqrt

from experiments import Momentum


@dataclass(frozen=True)
class PlanckUnits:
    c: int = 299_792_458
    h: float = 6.626_070_15e-34
    gravitational_constant: float = 6.674_30e-11

    @property
    def hbar(self) -> float:
        return self.h / (2 * pi)

    @property
    def mass(self) -> float:
        return sqrt(self.hbar * self.c / self.gravitational_constant)

    @property
    def time(self) -> float:
        return sqrt(self.hbar * self.gravitational_constant / self.c**5)

    @property
    def length(self) -> float:
        return self.c * self.time

    @property
    def energy(self) -> float:
        return self.mass * self.c**2


def two_body_recoil(
    parent: Fraction, daughter: Fraction
) -> tuple[Momentum, Momentum]:
    """Rest frame one-photon recoil. Requires a massive parent and daughter."""
    if not 0 < daughter < parent:
        raise ValueError("two-body mass ordering requires 0 < daughter < parent")
    photon_energy = (parent**2 - daughter**2) / (2 * parent)
    return (
        Momentum(parent - photon_energy, -photon_energy),
        Momentum(photon_energy, photon_energy),
    )
