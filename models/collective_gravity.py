"""Phase 17 controls, in natural units. The dimer and lead are quantum models."""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad, quad_vec
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import gammaln, xlogy


def massless_invariant_mass_squared(momenta):
    """Spatial momenta of free, future-directed, on-shell quanta (c = 1)."""
    momenta = np.asarray(momenta, dtype=float)
    energy = np.linalg.norm(momenta, axis=-1).sum(axis=-1)
    momentum = momenta.sum(axis=-2)
    return energy**2 - np.sum(momentum**2, axis=-1)


def isotropic_pair_mass_density(mass, energy):
    """Two quanta of energy E, uniformly distributed relative cosine."""
    if energy <= 0:
        raise ValueError("energy must be positive")
    mass = np.asarray(mass)
    return np.where((0 < mass) & (mass < 2 * energy), mass / (2 * energy**2), 0.0)


def gaussian_coulomb_energy(radius, coupling):
    """Gaussian trial expectation for 2|p| - coupling/r in three dimensions."""
    return (4 - 2 * coupling) / (np.sqrt(np.pi) * np.asarray(radius))


def self_energy_diagnostic(radius, localization_cost, binding_coefficient):
    """Heuristic E(R) = K/R - B/R^3 and its derivatives, not a GR solution."""
    radius = np.asarray(radius)
    return (
        localization_cost / radius - binding_coefficient / radius**3,
        -localization_cost / radius**2 + 3 * binding_coefficient / radius**4,
        2 * localization_cost / radius**3 - 12 * binding_coefficient / radius**5,
    )


@dataclass(frozen=True)
class CorpuscularInputs:
    radius_multiple: float = 1.0
    energy_fraction: float = 1.0
    frequency_coefficient: float = 1.0
    coupling_coefficient: float = 1.0

    def scaling(self, mass):
        """Conditional bookkeeping for lambda = eta r_s and N E_c = f M."""
        mass = np.asarray(mass, dtype=float)
        if np.any(mass <= 0) or min(self.radius_multiple, self.energy_fraction,
                                   self.frequency_coefficient, self.coupling_coefficient) <= 0:
            raise ValueError("mass and scaling inputs must be positive")
        wavelength = 2 * self.radius_multiple * mass
        constituent_energy = self.frequency_coefficient / wavelength
        occupation = self.energy_fraction * mass / constituent_energy
        coupling = self.coupling_coefficient * constituent_energy**2
        return wavelength, constituent_energy, occupation, coupling, occupation * coupling


@dataclass(frozen=True)
class BosonDimer:
    count: int
    coupling: float
    hopping: float = 1.0
    tilt: float = 0.0

    def matrix(self):
        if self.count < 1 or self.hopping <= 0:
            raise ValueError("positive count and hopping required")
        n = np.arange(self.count + 1)
        imbalance = 2 * n - self.count
        links = np.sqrt((n[:-1] + 1) * (self.count - n[:-1]))
        diagonal = self.hopping * (
            -self.coupling * imbalance**2 / (2 * self.count) + self.tilt * imbalance
        )
        return diagonal, -self.hopping * links

    def ground_properties(self):
        diagonal, links = self.matrix()
        upper = min(2, self.count)
        levels, vectors = eigh_tridiagonal(diagonal, links, select="i", select_range=(0, upper))
        ground = vectors[:, 0]
        probability = ground**2
        imbalance = np.linspace(-1, 1, self.count + 1)
        return {
            "gap": float(levels[1] - levels[0]),
            "third_level_gap": float(levels[2] - levels[0]) if upper == 2 else None,
            "imbalance": float(probability @ imbalance),
            "imbalance_squared": float(probability @ imbalance**2),
            "depleted_fraction": float(self.minus_occupation(ground) / self.count),
            "mode_entropy_nats": float(-np.sum(xlogy(probability, probability))),
        }

    def minus_occupation(self, state):
        _, links = self.matrix()
        coherence = -np.sum(links * np.conj(state[..., :-1]) * state[..., 1:], axis=-1)
        return self.count * np.sum(np.abs(state)**2, axis=-1) / 2 - coherence.real / self.hopping

    def evolve(self, times, state=None):
        diagonal, links = self.matrix()
        energies, vectors = eigh_tridiagonal(diagonal, links)
        if state is None:
            n = np.arange(self.count + 1)
            log_binomial = gammaln(self.count + 1) - gammaln(n + 1) - gammaln(self.count - n + 1)
            state = np.exp((log_binomial - self.count * np.log(2)) / 2)
        coefficients = vectors.T @ state
        evolved = (np.exp(-1j * np.asarray(times)[..., None] * energies) * coefficients) @ vectors.T
        return evolved, float(np.sum(energies * np.abs(coefficients)**2))

    def mean_field_gap(self):
        if self.tilt:
            raise ValueError("the harmonic comparator assumes zero tilt")
        factor = 1 - self.coupling if self.coupling <= 1 else self.coupling**2 - 1
        return 2 * self.hopping * np.sqrt(factor)


@dataclass(frozen=True)
class OutgoingLead:
    """One source level coupled to a semi-infinite, nearest-neighbor lead."""

    source_energy: float
    onsite: float = 3.0
    hopping: float = 1.0
    coupling: float = 0.5

    @property
    def band(self):
        return self.onsite - 2 * self.hopping, self.onsite + 2 * self.hopping

    def surface_resolvent(self, energy):
        x = energy - self.onsite
        edge = 2 * self.hopping
        if abs(x) <= edge:
            return (x - 1j * np.sqrt((edge - x) * (edge + x))) / (2 * self.hopping**2)
        root = np.sqrt((abs(x) - edge) * (abs(x) + edge))
        return 2 / (x + np.copysign(root, x))

    def density(self, energy):
        if self.coupling == 0 or not self.band[0] < energy < self.band[1]:
            return 0.0
        surface = self.surface_resolvent(energy)
        width = -self.coupling**2 * surface.imag
        return width / (np.pi * ((energy - self.source_energy - self.coupling**2 * surface.real)**2
                                 + width**2))

    def poles(self):
        """Source spectral atoms strictly outside the band, as (energy, weight)."""
        if self.coupling == 0:
            return [(self.source_energy, 1.0)]

        def equation(energy):
            return energy - self.source_energy - self.coupling**2 * self.surface_resolvent(energy).real

        lower, upper = self.band
        margin = abs(self.source_energy) + abs(self.onsite) + 2 * (self.hopping + abs(self.coupling)) + 1
        intervals = []
        if equation(lower) > 0:
            intervals.append((lower - margin, lower))
        if equation(upper) < 0:
            intervals.append((upper, upper + margin))
        poles = []
        for left, right in intervals:
            energy = brentq(equation, left, right, xtol=1e-14)
            surface = self.surface_resolvent(energy)
            derivative = -surface**2 / (1 - (self.hopping * surface)**2)
            weight = 1 / (1 - self.coupling**2 * derivative)
            poles.append((energy, weight))
        return poles

    def continuum_weight(self):
        return quad(self.density, *self.band, epsabs=1e-11, epsrel=1e-11)[0]

    def source_amplitude(self, times):
        times = np.asarray(times)
        continuum = quad_vec(
            lambda energy: self.density(energy) * np.exp(-1j * times * energy),
            *self.band, epsabs=1e-10,
        )[0]
        return continuum + sum(weight * np.exp(-1j * times * energy)
                               for energy, weight in self.poles())

    def finite_evolution(self, times, length):
        diagonal = np.full(length + 1, float(self.onsite))
        diagonal[0] = self.source_energy
        links = np.full(length, -float(self.hopping))
        links[0] = -self.coupling
        energies, vectors = eigh_tridiagonal(diagonal, links)
        phases = np.exp(-1j * np.asarray(times)[..., None] * energies)
        state = (phases * vectors[0]) @ vectors.T
        derivative = (phases * (-1j * energies) * vectors[0]) @ vectors.T
        return state, derivative

    def stationary_profile(self, energy, weight, length):
        """A real bound eigenvector evaluated along a finite prefix of the lead."""
        surface = self.surface_resolvent(energy)
        ratio = -self.hopping * surface
        return np.r_[np.sqrt(weight), -self.coupling * surface * np.sqrt(weight)
                     * ratio ** np.arange(length)]


def lead_current(left, right, hopping=1.0):
    return 2 * hopping * np.imag(np.conj(left) * right)


def fragmentation_channels(energies, parent, emitted_energy=0.0):
    """Two-fragment budgets at fixed total constituent count, at rest threshold."""
    return [(n, parent - n, energies[parent] - energies[n] - energies[parent - n] - emitted_energy)
            for n in range(1, parent // 2 + 1)]


def finite_count_couplings(count, amplitude=0.5):
    """Equal squared-rate terms through 1/N, one extra channel at order 1/N²."""
    count = np.asarray(count, dtype=float)
    if np.any(count < 1) or np.any(count != np.floor(count)):
        raise ValueError("positive integer count required")
    pair_weight = count * (count - 1)
    return amplitude * np.sqrt(pair_weight) / count, amplitude * np.sqrt(pair_weight + 1) / count
