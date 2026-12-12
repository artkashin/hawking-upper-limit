"""Leading decay rates and recoil in a scalar endpoint effective model.

Masses and widths share a natural energy unit, with hbar = c = 1.
The EFT contains no black-hole state or semiclassical matching.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import asin, cos, exp, isfinite, log, pi, sin, sqrt
from typing import NamedTuple

import numpy as np
from numpy.polynomial.legendre import leggauss


class PartialWidths(NamedTuple):
    two_remnants: float
    two_remnants_and_light_pair: float
    light_pair: float

    @property
    def total(self) -> float:
        return sum(self)

    @property
    def remnant_branching(self) -> float | None:
        if self.total == 0:
            return None
        return sum(self[:2]) / self.total


def identical_two_body_width(parent: float, daughter: float, coupling: float) -> float:
    """A scalar trilinear with vertex coupling and identical final particles."""
    if parent <= 0 or daughter < 0:
        raise ValueError("the parent must be massive and daughter mass nonnegative")
    if parent <= 2 * daughter:
        return 0.0
    speed = sqrt((parent - 2 * daughter) * (parent + 2 * daughter)) / parent
    return coupling**2 * speed / (32 * pi * parent)


def distinct_massless_recoil_width(parent: float, daughter: float, coupling: float) -> float:
    """Trilinear decay to one massive and one distinct massless particle."""
    if parent <= 0 or daughter < 0:
        raise ValueError("the parent must be massive and daughter mass nonnegative")
    if parent <= daughter:
        return 0.0
    phase_factor = (parent - daughter) * (parent + daughter) / parent**2
    return coupling**2 * phase_factor / (16 * pi * parent)


def two_body_recoil(parent: float, remnant: float) -> tuple[float, float] | None:
    """Individual rest-frame energy and momentum in an open two-body channel."""
    if parent <= 0 or remnant < 0:
        raise ValueError("the parent must be massive and daughter mass nonnegative")
    if parent <= 2 * remnant:
        return None
    return parent / 2, sqrt((parent - 2 * remnant) * (parent + 2 * remnant)) / 2


@dataclass(frozen=True)
class PairPhaseSpace:
    """Weights for labelled R,R,chi,chi phase space before symmetry factors."""

    weights: np.ndarray
    pair_energy: np.ndarray
    pair_momentum: np.ndarray
    individual_energy_spread: np.ndarray

    @property
    def volume(self) -> float:
        return float(np.sum(self.weights))

    def mean_energy(self) -> float:
        normalization = self.volume
        if normalization <= 0:
            raise ValueError("energy is undefined for empty phase space")
        return float(np.sum(self.weights * self.pair_energy / 2) / normalization)

    def energy_spectrum(self, edges: np.ndarray) -> np.ndarray:
        """Bin probabilities for either remnant, integrated over its decay angle."""
        normalization = self.volume
        if normalization <= 0:
            raise ValueError("a spectrum cannot be normalized on empty phase space")
        if edges.ndim != 1 or len(edges) < 2 or not np.all(np.diff(edges) > 0):
            raise ValueError("use at least two strictly increasing bin edges")
        center = self.pair_energy / 2
        half_width = self.individual_energy_spread
        low = center - half_width
        # The transformed open quadrature has no zero-width boundary nodes.
        cdfs = [
            float(np.sum(self.weights * np.clip((edge - low) / (2 * half_width), 0, 1))
                  / normalization)
            for edge in edges
        ]
        return np.diff(cdfs)


def four_body_phase_space(parent: float, remnant: float, order: int = 64) -> PairPhaseSpace:
    """Factorized invariant phase space for two massive and two massless scalars."""
    if parent <= 0 or remnant < 0 or order < 2:
        raise ValueError("invalid masses or quadrature order")
    delta = parent - 2 * remnant
    if delta <= 0:
        empty = np.empty((0, 0))
        return PairPhaseSpace(empty, empty, empty, empty)

    nodes, gauss_weights = leggauss(order)
    unit = (nodes + 1) / 2
    quadrature = gauss_weights / 2
    u, v = unit[:, None], unit[None, :]
    # s=q^2 is the remnant-pair invariant, t the massless-pair invariant.
    q = 2 * remnant + delta * u**2
    q_gap = delta * (1 - u**2)
    t = q_gap**2 * (1 - v**2)
    ds = 4 * q * delta * u
    dt = 2 * q_gap**2 * v
    kallen_sqrt = q_gap * v * np.sqrt((parent + q)**2 - t)
    pair_momentum = kallen_sqrt / (2 * parent)
    pair_energy = (parent**2 + q**2 - t) / (2 * parent)
    beta_pair = np.sqrt(delta * u**2 * (q + 2 * remnant)) / q
    jacobian = quadrature[:, None] * quadrature[None, :] * ds * dt
    phase_factors = (8 * pi)**3 * (2 * pi)**2
    weights = jacobian * (kallen_sqrt / parent**2) * beta_pair / phase_factors
    return PairPhaseSpace(weights, pair_energy, pair_momentum, pair_momentum * beta_pair / 2)


@dataclass(frozen=True)
class ScalarEndpoint:
    parent_mass: float
    remnant_mass: float
    pair_coupling: float
    visible_coupling: float
    contact: float
    mixing: float = 0.0

    def __post_init__(self) -> None:
        if not (0 < self.remnant_mass < self.parent_mass):
            raise ValueError("require two positive, ordered masses")
        values = (self.parent_mass, self.remnant_mass, self.pair_coupling,
                  self.visible_coupling, self.contact, self.mixing)
        if not all(isfinite(value) for value in values) or abs(self.mixing) >= pi / 4:
            raise ValueError("parameters must be finite and mixing must be on the near-zero branch")

    @property
    def inherited_pair_factor(self) -> float:
        return cos(self.mixing) * (1 - 3 * sin(self.mixing)**2)

    @property
    def off_diagonal_mass_squared(self) -> float:
        return ((self.parent_mass - self.remnant_mass) * (self.parent_mass + self.remnant_mass)
                * sin(self.mixing) * cos(self.mixing))

    def parent_widths(self, order: int = 64) -> PartialWidths:
        pair = identical_two_body_width(
            self.parent_mass, self.remnant_mass, self.pair_coupling * self.inherited_pair_factor
        )
        continuum = four_body_phase_space(self.parent_mass, self.remnant_mass, order)
        # 2! for each identical pair, in addition to the parent flux of 2 M.
        contact = (self.contact * self.inherited_pair_factor)**2 * continuum.volume / (
            8 * self.parent_mass)
        light = identical_two_body_width(
            self.parent_mass, 0, self.visible_coupling * cos(self.mixing)
        )
        return PartialWidths(pair, contact, light)

    def remnant_width(self) -> float:
        return identical_two_body_width(
            self.remnant_mass, 0, self.visible_coupling * sin(self.mixing)
        )

    def mixed_light_pair_width_ratio(self) -> float | None:
        parent = identical_two_body_width(
            self.parent_mass, 0, self.visible_coupling * cos(self.mixing)
        )
        if parent == 0:
            return None
        return self.remnant_width() / parent


SECONDS_PER_YEAR = 365.25 * 24 * 3600
REFERENCE_AGE = 13.8e9 * SECONDS_PER_YEAR
JOULES_PER_EV = 1.602_176_634e-19
REFERENCE_SURVIVAL = 0.9


def width_for_survival(survival: float, elapsed_seconds: float, hbar_ev_s: float) -> float:
    if not (0 < survival <= 1 and elapsed_seconds > 0 and hbar_ev_s > 0):
        raise ValueError("invalid survival, elapsed time or hbar")
    return -log(survival) * hbar_ev_s / elapsed_seconds


def survival_probability(width_ev: float, elapsed_seconds: float, hbar_ev_s: float) -> float:
    if not (width_ev >= 0 and elapsed_seconds >= 0 and hbar_ev_s > 0):
        raise ValueError("invalid width, elapsed time or hbar")
    return exp(-width_ev * elapsed_seconds / hbar_ev_s)


def mixing_at_width_target(
    width_limit: float, remnant_mass: float, visible_coupling: float, energy_unit_ev: float,
) -> float | None:
    if width_limit < 0 or energy_unit_ev <= 0:
        raise ValueError("width limit must be nonnegative and energy unit positive")
    coefficient = identical_two_body_width(remnant_mass, 0, visible_coupling)
    if coefficient == 0:
        return None
    squared_sine = width_limit / (coefficient * energy_unit_ev)
    if not 0 <= squared_sine < 0.5:
        return None
    return asin(sqrt(squared_sine))
