"""Energy-conserving on-shell scattering through an endpoint doorway."""

from __future__ import annotations

from dataclasses import dataclass
from math import sqrt


@dataclass(frozen=True)
class Channel:
    name: str
    threshold: float
    strength: float

    def width(self, energy: float) -> float:
        # A specified threshold profile for a toy channel.
        if energy <= self.threshold:
            return 0.0
        return self.strength * sqrt(energy - self.threshold)


def scattering_matrix(
    energy: float, doorway: float, channels: tuple[Channel, ...]
) -> dict[tuple[str, str], complex]:
    """Flux-normalized rank-one S matrix on the open-channel subspace.

    The real pole parameter is prescribed. This is an on-shell model.
    A full dispersive microscopic extension would also specify real shifts,
    frequency dependence away from the test window and the channels' fields.
    """
    live = [(channel.name, channel.width(energy)) for channel in channels]
    live = [(name, width) for name, width in live if width > 0]
    width_sum = sum(width for _, width in live)
    return {
        (outgoing, incoming): int(outgoing == incoming)
        - 1j * sqrt(g_out * g_in) / (energy - doorway + 0.5j * width_sum)
        for outgoing, g_out in live
        for incoming, g_in in live
    }


def unitarity_error(matrix: dict[tuple[str, str], complex]) -> float:
    names = tuple(dict.fromkeys(i for i, _ in matrix))
    return max((
        abs(sum(matrix[k, i].conjugate() * matrix[k, j] for k in names)
            - int(i == j))
        for i in names for j in names
    ), default=0.0)
