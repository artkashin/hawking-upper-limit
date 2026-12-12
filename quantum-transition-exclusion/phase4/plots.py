"""Generate the geometry and Hawking preparation comparison figure."""

from pathlib import Path
from math import log

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .curved_pulse import MetricPulse
from .experiments import (
    ANGULAR_COEFFICIENT,
    EVAPORATION_COEFFICIENT,
    benchmark,
    pulse_parent,
    wave_samples,
)
from .hawking_bounds import log_finite_emission_bound, log_polynomial_emission_bound, log_ray_emission


OUTPUT = Path(__file__).parent / "plots" / "preparation-and-hawking.png"
TEAL, ORANGE, PURPLE, GRAY = "#008b8b", "#bb5931", "#6064ab", "#596371"
LOG_TEN = log(10)


def panel(ax, title: str, xlabel: str, ylabel: str) -> None:
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#e0e5ed", linewidth=0.75)
    ax.set_axisbelow(True)


def main() -> None:
    model = benchmark()
    times = np.geomspace(0.23, 40, 100)
    pulses = [MetricPulse(1, 2, float(t)) for t in times]
    parent = np.array([p.produced_density(model.parent_mass).log_number for p in pulses])
    remnant = np.array([p.produced_density(model.remnant_mass).log_number for p in pulses])
    two_times_branch = 2*pulse_parent().parent_widths().remnant_branching

    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.labelsize": 9,
                         "axes.titlesize": 11, "axes.titleweight": "bold", "font.size": 9})
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.5), layout="constrained")
    fig.suptitle("Can gravity populate the remnant precursor?",
                 fontweight="bold", fontsize=16)

    ax = axes[0, 0]
    ax.semilogx(times, parent/LOG_TEN, color=ORANGE, label="Precursor B")
    ax.semilogx(times, remnant/LOG_TEN, color=TEAL, label="Direct remnant R")
    panel(ax, "Particle production in the prescribed FLRW pulse", r"$\tau E_0$",
          r"$\log_{10}(n/E_0^3)$")
    ax.legend()

    ax = axes[0, 1]
    ax.semilogx(times, (log(two_times_branch)+parent-remnant)/LOG_TEN, color=PURPLE)
    ax.axhline(0, color=GRAY, ls="--", label="Secondary and direct yields equal")
    panel(ax, "Secondary remnants from late B decays", r"$\tau E_0$",
          r"$\log_{10}(n_{R,\mathrm{secondary}}/n_{R,\mathrm{direct}})$")
    ax.legend(loc="lower left", fontsize=8)

    ax = axes[1, 0]
    for (name, _, _, critical, samples), color in zip(wave_samples(), (TEAL, ORANGE)):
        edge_cases = samples[1:]
        ax.semilogy([(l+0.5)/critical for l, _ in edge_cases],
                    [o.transmission for _, o in edge_cases], "o-", color=color, label=name)
    ax.axvline(1, color=GRAY, ls="--", label="Ray capture boundary")
    panel(ax, "Wave transmission past the ray boundary",
          r"$(\ell+1/2)/\ell_{\rm crit}$", r"$\Gamma_\ell$ at $M=10m_{Pl},\;\omega=m+T_H$")
    ax.legend(fontsize=8, loc="lower left")

    ax = axes[1, 1]
    holes = np.linspace(10, 45, 80)
    for name, species, color in (("R", model.remnant_mass, TEAL),
                                 ("B", model.parent_mass, ORANGE)):
        rays = [log_ray_emission(float(M), species, EVAPORATION_COEFFICIENT, 16)/LOG_TEN
                for M in holes]
        envelope = [
            log_polynomial_emission_bound(
                float(M), species, EVAPORATION_COEFFICIENT, ANGULAR_COEFFICIENT
            )/LOG_TEN
            for M in holes
        ]
        ax.plot(holes, rays, color=color, label=name+" ray estimate")
        ax.plot(holes, envelope, color=color, ls="--", label=name+" conditional envelope")
    parent_mode = [log_finite_emission_bound(float(M), model.parent_mass,
                                               EVAPORATION_COEFFICIENT)/LOG_TEN for M in holes]
    ax.plot(holes, parent_mode, color=GRAY, ls=":", label="B s-wave upper bound")
    panel(ax, "Cumulative Hawking yield above mass cutoff",
          r"Minimum black-hole mass $M_0/m_{Pl}$", r"$\log_{10}$ (number per black hole)")
    ax.legend(fontsize=7)

    OUTPUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUTPUT, dpi=145, facecolor="white", metadata={"Software": "QTPEP Phase 4"})
    plt.close(fig)


if __name__ == "__main__":
    main()
