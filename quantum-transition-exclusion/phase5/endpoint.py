"""Finite energy scattering through two localized states and three continua."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from math import exp, isfinite, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad


ENTRANCE, RADIATION, PAIR = range(3)


def _shape(energy: float, threshold: float, reference: float, cutoff: float) -> float:
    """Squared form factor, including the two-body phase-space edge."""
    if energy <= threshold:
        return 0.0
    profile = (energy/reference) * exp(-((energy-reference)/cutoff)**2)
    if threshold == 0:
        return profile
    ratio = (energy-threshold)*(energy+threshold) / energy**2
    reference_ratio = (reference-threshold)*(reference+threshold) / reference**2
    return profile * sqrt(ratio/reference_ratio)


@lru_cache(maxsize=16384)
def dispersion(energy: float, threshold: float, reference: float, cutoff: float) -> float:
    """Real PV integral of the squared profile divided by 2 pi."""
    def weight(q: float) -> float:
        return _shape(threshold+q*q, threshold, reference, cutoff)

    if energy <= threshold:
        def integrand(q: float) -> float:
            return 2*q*weight(q)/(energy-threshold-q*q)
        real, _ = quad(integrand, 0, np.inf, epsabs=2e-11, epsrel=2e-11)
        return real/(2*pi)

    pole = sqrt(energy-threshold)
    upper = sqrt(max(reference+12*cutoff, energy+4*cutoff)-threshold)
    # x=threshold+q^2 makes the massive square-root edge smooth. Its kernel is
    # 2q/(pole^2-q^2) = 1/(pole-q) - 1/(pole+q).
    singular, _ = quad(weight, 0, upper, weight="cauchy", wvar=pole,
                       epsabs=2e-11, epsrel=2e-11)
    regular, _ = quad(lambda q: weight(q)/(pole+q), 0, upper,
                      epsabs=2e-11, epsrel=2e-11)
    tail, _ = quad(lambda q: 2*q*weight(q)/(pole*pole-q*q), upper, np.inf,
                   epsabs=2e-11, epsrel=2e-11)
    return (-singular-regular+tail)/(2*pi)


@dataclass(frozen=True)
class Endpoint:
    """One time-independent Hamiltonian in the even J=0 sector.

    Columns of the coupling matrix are the entrance shell, an independent
    radiation pair, and a remnant pair. Row labels are localized C and B.
    The input widths are the squared couplings at the reference energy.
    """

    precursor_mass: float
    remnant_mass: float
    source_reference: float
    entrance_width: float
    direct_width: float
    precursor_pair_width: float
    precursor_radiation_width: float
    mixing: float
    cutoff: float = 0.16

    def __post_init__(self) -> None:
        inputs = (
            self.precursor_mass, self.remnant_mass, self.source_reference, self.entrance_width,
            self.direct_width, self.precursor_pair_width, self.precursor_radiation_width,
            self.mixing, self.cutoff,
        )
        if not (all(isfinite(x) for x in inputs)
                and 0 < 2*self.remnant_mass < self.precursor_mass
                and self.source_reference > 0 and self.cutoff > 0
                and self.entrance_width > 0
                and min(self.direct_width, self.precursor_pair_width,
                        self.precursor_radiation_width) >= 0):
            raise ValueError("use finite parameters with an open pair at the reference mass")

    @property
    def thresholds(self) -> tuple[float, float, float]:
        return 0.0, 0.0, 2*self.remnant_mass

    @property
    def reference_couplings(self) -> np.ndarray:
        return np.array([[sqrt(self.entrance_width), 0.0, sqrt(self.direct_width)],
                         [0.0, sqrt(self.precursor_radiation_width),
                          sqrt(self.precursor_pair_width)]])

    def couplings_at(self, energy: float) -> np.ndarray:
        profile = [sqrt(_shape(energy, t, self.precursor_mass, self.cutoff))
                   for t in self.thresholds]
        return self.reference_couplings*np.asarray(profile)

    def real_self_energy(self, energy: float) -> np.ndarray:
        factors = [dispersion(energy, t, self.precursor_mass, self.cutoff)
                   for t in self.thresholds]
        coupling = self.reference_couplings
        return (coupling*np.asarray(factors)) @ coupling.T

    @property
    def bare_levels(self) -> np.ndarray:
        source_shift = self.real_self_energy(self.source_reference)[0, 0]
        precursor_shift = self.real_self_energy(self.precursor_mass)[1, 1]
        return np.array([[self.source_reference-source_shift, self.mixing],
                         [self.mixing, self.precursor_mass-precursor_shift]])

    def bottom_of_spectrum_certificate(self) -> float:
        """Positive Schur complement at zero rules out negative energy."""
        return float(np.linalg.eigvalsh(self.bare_levels+self.real_self_energy(0))[0])

    def on_shell(self, energy: float) -> tuple[np.ndarray, np.ndarray]:
        couplings = self.couplings_at(energy)
        real = energy*np.eye(2) - self.bare_levels - self.real_self_energy(energy)
        inverse_resolvent = real + 0.5j*(couplings @ couplings.T)
        return couplings, inverse_resolvent

    def _excited(self, inverse: np.ndarray, couplings: np.ndarray) -> np.ndarray:
        if self.mixing == self.precursor_pair_width == self.precursor_radiation_width == 0:
            # Remove the uncoupled level even at its exact eigenenergy.
            result = np.zeros_like(couplings, dtype=complex)
            result[0] = couplings[0]/inverse[0, 0]
            return result
        return np.linalg.solve(inverse, couplings)

    def scattering(self, energy: float) -> np.ndarray:
        if not isfinite(energy) or energy <= 0:
            raise ValueError("the incoming shell must have positive finite energy")
        couplings, inverse = self.on_shell(energy)
        return np.eye(3) - 1j*couplings.T @ self._excited(inverse, couplings)

    def pair_paths(self, energy: float) -> tuple[complex, complex]:
        """Coherent amplitude terms in the stipulated C,B operator basis."""
        couplings, inverse = self.on_shell(energy)
        if energy <= self.thresholds[PAIR]:
            return 0j, 0j
        excited = self._excited(inverse, couplings[:, ENTRANCE])
        return tuple(-1j*couplings[:, PAIR]*excited)

    def pair_numerator(self, energy: float) -> complex:
        couplings, inverse = self.on_shell(energy)
        return (couplings[0, PAIR]*inverse[1, 1]
                - couplings[1, PAIR]*inverse[0, 1])

    def radiation_free_zero(self) -> float | None:
        """An analytic interference zero when B's separate radiation channel is absent."""
        if (self.precursor_radiation_width != 0
                or min(self.direct_width, self.precursor_pair_width) == 0):
            return None
        zero = self.bare_levels[1, 1] - self.mixing*sqrt(
            self.precursor_pair_width/self.direct_width
        )
        return float(zero) if zero > self.thresholds[PAIR] else None

    def entrance_delay(self, energy: float, step: float) -> float:
        """Wigner–Smith delay in the model's fixed incoming/outgoing basis."""
        if step <= 0 or energy <= step or abs(energy-self.thresholds[PAIR]) <= step:
            raise ValueError("use a positive step away from thresholds")
        incoming = self.scattering(energy)[:, ENTRANCE]
        derivative = (self.scattering(energy+step)[:, ENTRANCE]
                      - self.scattering(energy-step)[:, ENTRANCE]) / (2*step)
        return float(np.vdot(incoming, derivative).imag)


@dataclass(frozen=True)
class PacketResult:
    probabilities: np.ndarray
    incoming_energy: float
    outgoing_energy: float
    mean_pair_member_momentum: float | None


def packet(model: Endpoint, lower: float, upper: float, order: int = 64) -> PacketResult:
    """Incoherent energy integral of a normalized pure packet in the entrance.

    Different asymptotic total energies are orthogonal. Amplitudes at a given
    energy, including the two paths to the same output, are summed coherently.
    """
    if not (0 < lower < upper and order >= 2):
        raise ValueError("require a nonempty positive energy band and quadrature order >= 2")
    nodes, gauss_weights = leggauss(order)
    probabilities = np.zeros(3)
    incoming, outgoing, recoil = 0.0, 0.0, 0.0
    # Split near the dressed levels as well as the exact channel edge.
    # This concentrates quadrature around narrow resonances without changing support.
    dressed = np.linalg.eigvalsh(
        model.bare_levels+model.real_self_energy(model.precursor_mass)
    )
    breaks = (*model.thresholds, *dressed)
    pieces = sorted({lower, upper, *(float(x) for x in breaks if lower < x < upper)})
    for left, right in zip(pieces[:-1], pieces[1:]):
        half = (right-left)/2
        for energy, weight in zip((left+right)/2+half*nodes, half*gauss_weights):
            spectral_weight = (2*weight/(upper-lower)
                               * np.sin(pi*(energy-lower)/(upper-lower))**2)
            channel_rates = abs(model.scattering(float(energy))[:, ENTRANCE])**2
            incoming += spectral_weight*energy
            outgoing += spectral_weight*energy*float(np.sum(channel_rates))
            probabilities += spectral_weight*channel_rates
            if energy > model.thresholds[PAIR]:
                momentum = sqrt((energy/2-model.remnant_mass)*(energy/2+model.remnant_mass))
                recoil += spectral_weight*channel_rates[PAIR]*momentum
    mean_recoil = float(recoil/probabilities[PAIR]) if probabilities[PAIR] > 0 else None
    return PacketResult(probabilities, float(incoming), float(outgoing), mean_recoil)
