"""Generate the finite-energy endpoint and shell comparison figure."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .endpoint import ENTRANCE, PAIR, packet
from .experiments import comparison
from .shell import DustShell


OUTPUT = Path(__file__).parent / "plots" / "finite-energy-endpoint.png"
BLUE, ORANGE, VIOLET, GRAY = "#00818c", "#b4512d", "#6567a9", "#566170"


def panel(ax, title: str, xlabel: str, ylabel: str) -> None:
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#e0e5ed", linewidth=0.7)
    ax.set_axisbelow(True)


def main() -> None:
    full, direct, no_loss = comparison()
    zero = no_loss.radiation_free_zero()
    energies = np.linspace(0.913, 0.93, 320)
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.labelsize": 9,
                         "axes.titlesize": 11, "axes.titleweight": "bold", "font.size": 9})
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.5), layout="constrained")
    fig.suptitle("Finite energy: precursor interference and gravitational escape",
                 fontsize=16, fontweight="bold")

    ax = axes[0, 0]
    for model, color, label in ((full, BLUE, "Full model"),
                                 (direct, ORANGE, "Direct production only"),
                                 (no_loss, VIOLET, "B radiation channel closed")):
        values = [abs(model.scattering(float(e))[PAIR, ENTRANCE])**2 for e in energies]
        ax.semilogy(energies, values, color=color, label=label)
    ax.axvline(zero, color=GRAY, ls="--", label="Exact point zero in closed control")
    ax.axvline(full.precursor_mass, color=GRAY, ls=":", label="B reference mass")
    ax.set_ylim(1e-5, 0.8)
    panel(ax, "One total energy, two coherent production paths",
          r"Total energy $E/E_{Pl}$", r"$P(RR)$")
    ax.legend(fontsize=7)

    ax = axes[0, 1]
    paths = [full.pair_paths(float(e)) for e in energies]
    a, b = np.asarray(paths).T
    ax.plot(energies, abs(a)**2+abs(b)**2, color=ORANGE, label="Sum of path squares")
    ax.plot(energies, abs(a+b)**2, color=BLUE, label="Physical pair probability")
    ax.plot(energies, 2*(a*b.conjugate()).real, color=VIOLET, label="Interference term")
    ax.axhline(0, color=GRAY, lw=0.8)
    panel(ax, "The sign of interference changes across the line",
          r"Total energy $E/E_{Pl}$", "Contribution to pair probability")
    ax.legend(fontsize=7)

    ax = axes[1, 0]
    bandwidth = np.geomspace(2e-6, 8e-4, 34)
    for model, color, label in ((full, BLUE, "Full model"), (no_loss, VIOLET, "B radiation channel closed")):
        values = [packet(model, zero-w/2, zero+w/2, 28).probabilities[PAIR] for w in bandwidth]
        ax.loglog(bandwidth, values, color=color, label=label)
    panel(ax, "A finite packet averages over the dip",
          r"Packet bandwidth $\Delta E/E_{Pl}$", r"Packet-averaged $P(RR)$")
    ax.legend(fontsize=8, loc="lower right")

    ax = axes[1, 1]
    m, residual = full.precursor_mass, 0.1
    gaps = np.geomspace(2e-4, 0.12, 90)
    shells = [DustShell(m+residual-float(g), residual, m) for g in gaps]
    time = [s.proper_time_to_turn(3) for s in shells]
    ax.loglog(gaps, time, color=BLUE, label="Time until outward shell turns")
    ax.loglog(gaps, time[0]*(gaps/gaps[0])**-1.5, color=GRAY, ls="--", label=r"Marginal slope $-3/2$")
    ax.axvline(residual, color=ORANGE, ls=":", label=r"Total mass $=m_B$")
    panel(ax, "Near escape, the classical travel time grows",
          r"Energy deficit from escape threshold $(m_B-E_{\mathrm{shell}})/E_{Pl}$",
          r"Proper time from $R=3\ell_{Pl}$, in $t_{Pl}$")
    ax.legend(fontsize=7)

    OUTPUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUTPUT, dpi=145, facecolor="white", metadata={"Software": "QTPEP Phase 5"})
    plt.close(fig)


if __name__ == "__main__":
    main()
