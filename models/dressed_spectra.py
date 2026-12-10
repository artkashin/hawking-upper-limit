"""Spectral models for Phase 12. Energies have a common, specified model unit."""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.optimize import brentq, root
from scipy.special import erfcx, gamma

from models.geometry_configurations import friedrichs_continuum_density


@dataclass(frozen=True)
class ExponentialBand:
    """J(mu+x) = strength * x**exponent * exp(-x / scale), x > 0."""

    edge: float
    strength: float
    exponent: float
    scale: float = 1.0

    def __post_init__(self):
        if self.strength <= 0 or self.scale <= 0 or self.exponent <= -1:
            raise ValueError("A bounded-coupling band needs strength, scale > 0 and exponent > -1")

    def edge_shift(self):
        if self.exponent <= 0:
            return np.inf
        return self.strength * self.scale**self.exponent * gamma(self.exponent)

    def norm_at_edge(self):
        if self.exponent <= 1:
            return np.inf
        power = self.exponent - 1
        return self.strength * self.scale**power * gamma(power)

    def _integrate_gap_kernel(self, gap, kind, low, high):
        if gap <= 0 or not 0 <= low < high:
            raise ValueError("A positive gap and a nonempty nonnegative energy interval are required")
        p = self.exponent
        if kind == "loss":
            if p <= 0:
                raise ValueError("A finite edge value is required to subtract the gap integral")
            p -= 1

        # A power substitution removes the integrable infrared singularity.
        def reduced(x):
            factor = self.strength * np.exp(-x / self.scale)
            if kind == "norm":
                return factor / (x + gap)**2
            if kind == "loss":
                return factor * gap / (x + gap)
            return factor / (x + gap)

        infrared_end = min(high, max(low, min(gap, self.scale)))
        total = 0.0
        if low < infrared_end:
            base = p + 1
            total = quad(
                lambda u: reduced(u**(1 / base)) / base,
                low**base, infrared_end**base, epsabs=2e-11, epsrel=2e-9,
            )[0]
        tail_start = min(high, max(self.scale, infrared_end))
        if infrared_end < tail_start:
            # Resolves small gaps before switching to ordinary tail quadrature.
            total += quad(
                lambda u: np.exp((p + 1) * u) * reduced(np.exp(u)),
                np.log(infrared_end), np.log(tail_start), epsabs=2e-11, epsrel=2e-9,
            )[0]
        if tail_start < high:
            total += quad(lambda x: x**p * reduced(x), tail_start, high,
                          epsabs=2e-11, epsrel=2e-9)[0]
        return total

    def shift(self, gap, *, low=0.0, high=np.inf):
        """Minus the below-band self-energy, with optional energy regulators."""
        if gap == 0 and low == 0 and np.isinf(high):
            return self.edge_shift()
        return self._integrate_gap_kernel(gap, "shift", low, high)

    def edge_loss(self, gap):
        """I(0) - I(gap), evaluated directly when the edge value is finite."""
        return self._integrate_gap_kernel(gap, "loss", 0.0, np.inf)

    def norm_correction(self, gap):
        if gap == 0:
            return self.norm_at_edge()
        return self._integrate_gap_kernel(gap, "norm", 0.0, np.inf)

    def below_band_state(self, bare_energy):
        """Return (energy, residue), including a normalizable edge, or None."""
        critical = self.edge + self.edge_shift()
        if bare_energy >= critical:
            edge_norm = self.norm_at_edge()
            if bare_energy == critical and np.isfinite(edge_norm):
                return self.edge, 1 / (1 + edge_norm)
            return None

        def defect(log_gap):
            gap = np.exp(log_gap)
            if np.isfinite(critical):
                return critical - bare_energy - gap - self.edge_loss(gap)
            return self.edge - bare_energy - gap + self.shift(gap)

        lo = -8.0
        while lo > -640 and defect(lo) <= 0:
            lo = max(-640.0, 2 * lo)
        hi = 1.0
        while hi < 640 and defect(hi) >= 0:
            hi = min(640.0, 2 * hi)
        if defect(lo) <= 0 or defect(hi) >= 0:
            raise ArithmeticError("Could not resolve the below-band pole numerically")
        gap = np.exp(brentq(defect, lo, hi, xtol=2e-11))
        return self.edge - gap, 1 / (1 + self.norm_correction(gap))


def flat_band_defect(energy, bare, bands):
    """E-E0-Sigma for bands given as (lower, upper, constant intensity)."""
    return energy - bare - sum(
        weight * np.log(abs((energy - low) / (energy - high)))
        for low, high, weight in bands
    )


def removable_node_sample(energy, node, coupling):
    """Continuum component (for unit discrete coefficient) of the tuned BIC."""
    return -coupling * np.exp(-np.asarray(energy) / 2)


def removable_node_bare(node, coupling):
    return (1 - coupling**2) * node + coupling**2


def half_power_self_energy(z, edge, coupling, *, second_sheet=False):
    """Analytic self-energy of the unit-scale square-root band."""
    w = np.sqrt(complex(edge - z))
    if second_sheet:
        w = -w
    return -coupling**2 * (np.sqrt(np.pi) - np.pi * w * erfcx(w))


def dark_resonance(bright, dark, coupling, mix, additional_coupling=0.0):
    """Local continuation of a dark level into gapless, independent bands."""
    if mix == 0 and additional_coupling == 0:
        return complex(dark)

    def defect(z):
        bright_response = z - bright - half_power_self_energy(z, 0.0, coupling, second_sheet=True)
        return (z - dark - mix**2 / bright_response
                - half_power_self_energy(z, 0.0, additional_coupling, second_sheet=True))

    def real_system(values):
        residual = defect(complex(*values))
        return [residual.real, residual.imag]

    guess = np.array([dark, -mix**2 - additional_coupling**2])
    solution = root(real_system, guess, tol=1e-10)
    if np.linalg.norm(real_system(solution.x)) > 1e-9 or solution.x[1] >= 0:
        raise ArithmeticError("Could not resolve the local second-sheet pole")
    return complex(*solution.x)


def hartree_branch_bare(band, gap, feedback):
    """Bare E0 along stationary solutions of a localized Hartree energy shift."""
    return (band.edge - gap + band.shift(gap)
            + feedback / (1 + band.norm_correction(gap)))


def phase11_bare_survival(times, bare, edge, coupling, pole=None):
    """Continuum weighted quadrature plus the optional point mass (hbar=1)."""
    def density(e):
        if e == 0:
            return 0.0
        return friedrichs_continuum_density(e, bare, edge, coupling)

    amplitudes = []
    for t in np.asarray(times):
        if t < 0:
            raise ValueError("Use nonnegative times")
        if t == 0:
            part = complex(quad(density, 0, np.inf, epsabs=2e-9, limit=350)[0])
        else:
            re = quad(density, 0, np.inf, weight="cos", wvar=t, epsabs=2e-9, limlst=180)[0]
            im = quad(density, 0, np.inf, weight="sin", wvar=t, epsabs=2e-9, limlst=180)[0]
            part = complex(re, -im) * np.exp(-1j * edge * t)
        if pole is not None:
            energy, residue = pole
            part += residue * np.exp(-1j * energy * t)
        amplitudes.append(part)
    return np.array(amplitudes)


def discretized_bare_survival(times, bare, band, bins, width):
    """A finite star Hamiltonian with a midpoint continuum quadrature."""
    spacing = width / bins
    x = spacing * (np.arange(bins) + 0.5)
    coupling = np.sqrt(spacing * band.strength * x**band.exponent * np.exp(-x / band.scale))
    hamiltonian = np.diag(np.r_[bare, band.edge + x])
    hamiltonian[0, 1:] = hamiltonian[1:, 0] = coupling
    energies, eigenvectors = eigh(hamiltonian)
    return np.exp(-1j * np.outer(times, energies)) @ (eigenvectors[0]**2)


def pulse_population(times, theta, bare, edge, coupling):
    """Prompt rotation of the stable state into the discrete excited basis."""
    localized_amplitude = phase11_bare_survival(times, bare, edge, coupling)
    return np.sin(theta)**2 * (1 - np.abs(localized_amplitude)**2)
