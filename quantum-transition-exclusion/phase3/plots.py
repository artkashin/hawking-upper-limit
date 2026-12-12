"""Generate the Phase 3 production, recoil, and survival comparison figure."""

from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from phase2.units import PlanckUnits

from .experiments import benchmark
from .model import (
    JOULES_PER_EV,
    REFERENCE_AGE,
    REFERENCE_SURVIVAL,
    four_body_phase_space,
    mixing_at_width_target,
    width_for_survival,
)


OUTPUT = Path(__file__).parent / "plots" / "production-and-survival.png"
TEAL, ORANGE, PURPLE, GRAY = "#008b8b", "#bb5931", "#6064ab", "#596371"


def style(ax, title: str, x: str, y: str) -> None:
    ax.set(title=title, xlabel=x, ylabel=y)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#e0e5ed", linewidth=0.75)
    ax.set_axisbelow(True)


def main() -> None:
    original = benchmark()
    units = PlanckUnits()
    hbar = units.hbar / JOULES_PER_EV
    e_pl = units.energy / JOULES_PER_EV
    target = width_for_survival(REFERENCE_SURVIVAL, REFERENCE_AGE, hbar)
    angle = mixing_at_width_target(target, original.remnant_mass, original.visible_coupling, e_pl)
    masses = np.linspace(0.61, 1.26, 270)
    widths = [replace(original, parent_mass=float(m)).parent_widths(32) for m in masses]
    theta = angle * np.geomspace(0.01, 50, 250)
    r_energy = np.linspace(original.remnant_mass, original.parent_mass / 2, 38)
    recoil = four_body_phase_space(original.parent_mass, original.remnant_mass, 128)
    distributions = recoil.energy_spectrum(r_energy)
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.labelsize": 9,
                         "axes.titlesize": 11, "axes.titleweight": "bold", "font.size": 9})
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.5), layout="constrained")
    fig.suptitle("One scalar endpoint model: production, recoil, and survival",
                 fontweight="bold", fontsize=16)

    ax = axes[0, 0]
    ax.plot(masses, [w.remnant_branching for w in widths], color=TEAL, lw=2,
            label="Pair fraction at production")
    ax.axvline(2 * original.remnant_mass, color=GRAY, ls="--", label="Pair threshold")
    ax.axvline(original.parent_mass, color=ORANGE, ls=":", label="20 μg parent")
    style(ax, "Production requires open phase space and coupling", r"$M/m_{Pl}$", "Branch fraction")
    ax.legend(loc="lower right")

    ax = axes[0, 1]
    for name, color, index in (("Two remnants", TEAL, 0), ("Two remnants + light pair", ORANGE, 1),
                               ("Light pair only", PURPLE, 2)):
        values = np.asarray([w[index] for w in widths])
        ax.semilogy(masses, np.ma.masked_less_equal(values, 0), color=color, label=name)
    ax.set_ylim(1e-26, 1e-3)
    ax.axvline(2*original.remnant_mass, color=GRAY, ls="--", lw=1)
    style(ax, "Partial widths in the retained Born channels", r"$M/m_{Pl}$", r"$\Gamma/E_{Pl}$")
    ax.legend(loc="lower right", fontsize=8)

    ax = axes[1, 0]
    ax.stairs(distributions / np.diff(r_energy), r_energy, color=TEAL, fill=True, alpha=0.65,
              label="R with two accompanying quanta")
    ax.axvline(original.parent_mass / 2, color=ORANGE, ls="--", lw=1.6,
               label="Two-body line")
    ax.axvline(recoil.mean_energy(), color=GRAY, ls=":", lw=1.6, label="Contact-channel mean")
    ax.set_xlim(r_energy[0] - 0.002, r_energy[-1] + 0.006)
    style(ax, "Recoil of one remnant at the benchmark mass", r"$E_R/E_{Pl}$", "Normalized continuum density")
    ax.legend(loc="upper right", fontsize=8)

    ax = axes[1, 1]
    for coupling, color in zip((0.03, 0.12, 0.48), (TEAL, ORANGE, PURPLE)):
        case = replace(original, visible_coupling=coupling)
        birth = 2 * case.parent_widths().remnant_branching
        widths_ev = [replace(case, mixing=float(t)).remnant_width()*e_pl for t in theta]
        survivors = birth * np.exp(-np.asarray(widths_ev)*REFERENCE_AGE/hbar)
        ax.semilogx(theta/angle, survivors, color=color, label=fr"$y/E_{{Pl}}={coupling}$")
    ax.axvline(1, color=GRAY, ls=":", label="90% survival for y = 0.12")
    style(ax, "Changing the bright coupling changes both rates",
          r"Mixed angle $|\theta|$ / benchmark angle", "Expected survivors per parent")
    ax.legend(loc="upper right", fontsize=8)

    OUTPUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUTPUT, dpi=145, facecolor="white", metadata={"Software": "QTPEP Phase 3"})
    plt.close(fig)


if __name__ == "__main__":
    main()
