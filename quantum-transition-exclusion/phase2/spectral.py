"""One doorway state and semi-infinite tight-binding channels.

Energies and widths are in the same model units. Semi-infinite channels
have genuine continuum support. The model describes a specified spectrum
and interaction, with no spacetime geometry or quantum gravity inputs.
"""

from __future__ import annotations

from cmath import sqrt as complex_sqrt
from dataclasses import dataclass
from math import cos, pi, sin, sqrt


@dataclass(frozen=True)
class Lead:
    lower: float
    hopping: float
    coupling: float

    @property
    def center(self) -> float:
        return self.lower + 2 * self.hopping

    @property
    def upper(self) -> float:
        return self.lower + 4 * self.hopping

    def surface_density(self, energy: float) -> float:
        x = energy - self.center
        radicand = 4 * self.hopping**2 - x**2
        if radicand <= 0:
            return 0.0
        return sqrt(radicand) / (2 * pi * self.hopping**2)

    def root_below(self, z: complex) -> complex:
        """Physical sheet continued from the real axis below this band."""
        x = z - self.center
        return -complex_sqrt(x**2 - 4 * self.hopping**2)

    def root_through_band(self, z: complex) -> complex:
        """Continue the retarded boundary locally through the band's interior."""
        x = z - self.center
        return 1j * complex_sqrt(4 * self.hopping**2 - x**2)

    def self_energy(self, energy: complex, root: complex) -> complex:
        x = energy - self.center
        return self.coupling**2 * (x - root) / (2 * self.hopping**2)

    def self_energy_derivative(self, energy: complex, root: complex) -> complex:
        x = energy - self.center
        return self.coupling**2 * (1 - x / root) / (2 * self.hopping**2)


@dataclass(frozen=True)
class BoundPole:
    energy: float
    doorway_weight: float


def lower_pole(doorway: float, lead: Lead) -> BoundPole | None:
    """Find a normalizable pole strictly below the only coupled continuum."""
    if lead.coupling <= 0 or lead.hopping <= 0:
        raise ValueError("use positive coupling and hopping for this pole formula")
    if doorway >= lead.lower + lead.coupling**2 / lead.hopping:
        return None

    def residual(energy: float) -> float:
        root = lead.root_below(energy)
        return energy - doorway - lead.self_energy(energy, root).real

    left = min(doorway, lead.lower) - lead.coupling - 2 * lead.hopping
    right = lead.lower
    if residual(left) >= 0:
        raise ValueError("lower root bracket failed")
    for _ in range(72):
        mid = (left + right) / 2
        if residual(mid) < 0:
            left = mid
        else:
            right = mid
    energy = (left + right) / 2
    derivative = lead.self_energy_derivative(energy, lead.root_below(energy)).real
    return BoundPole(energy, 1 / (1 - derivative))


def continuum_weight(doorway: float, lead: Lead, points: int) -> float:
    """Integrate the doorway spectral density using the band angle."""
    step = pi / points
    total = 0.0
    for i in range(points):
        angle = step * (i + 0.5)
        energy = lead.center - 2 * lead.hopping * cos(angle)
        root = 2j * lead.hopping * sin(angle)
        resolvent = 1 / (energy - doorway - lead.self_energy(energy, root))
        jacobian = 2 * lead.hopping * sin(angle)
        total += -resolvent.imag / pi * jacobian
    return step * total


def pole_with_open_channel(
    doorway: float, closed: Lead, open_channel: Lead, initial: BoundPole
) -> complex:
    """Follow a simple pole near its real energy onto one outgoing sheet."""
    if not open_channel.lower < initial.energy < open_channel.upper:
        raise ValueError("the extra channel must be open at the original pole")
    z = complex(initial.energy)
    for _ in range(24):
        closed_root = closed.root_below(z)
        open_root = open_channel.root_through_band(z)
        residual = (
            z
            - doorway
            - closed.self_energy(z, closed_root)
            - open_channel.self_energy(z, open_root)
        )
        derivative = (
            1
            - closed.self_energy_derivative(z, closed_root)
            - open_channel.self_energy_derivative(z, open_root)
        )
        step = residual / derivative
        z -= step
        if abs(step) < 1e-14:
            return z
    raise ArithmeticError("outgoing pole did not converge")
