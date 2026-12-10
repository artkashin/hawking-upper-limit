"""Generate the three Phase 2 comparison figures from the project directory."""

from __future__ import annotations

from pathlib import Path
from math import log

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .formation import Channel, scattering_matrix
from .mass_models import LadderState, full_release_powers, log_width_suppressed
from .spectral import Lead, lower_pole, pole_with_open_channel
from .units import PlanckUnits


COLORS = ("#007e87", "#ba623a", "#5260a3", "#9d3e64", "#777354")
OUTPUT = Path(__file__).parent / "plots"


def style(ax, title: str, xlabel: str, ylabel: str) -> None:
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#dde2e8", linewidth=0.65)
    ax.set_axisbelow(True)


def save(fig, filename: str) -> None:
    fig.savefig(OUTPUT / filename, dpi=145, facecolor="#ffffff",
                metadata={"Software": "QTPEP Phase 2"})
    plt.close(fig)


def channels() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.4), layout="constrained")
    fig.suptitle("Accessible channels and survival are separate conditions",
                 fontsize=16, fontweight="bold")
    x = np.linspace(0.28, 2.45, 490)
    ax = axes[0, 0]
    ax.plot(x, np.where(x > 0.8, (x**2 - 0.8**2)/(2*x), np.nan),
            color=COLORS[0], label="Fixed daughter, $m_R=0.8m_{Pl}$")
    ax.plot(x, np.where(x > 0.6, (x**2 - 0.6**2)/(2*x), np.nan),
            color=COLORS[2], linestyle="--", label="Alternative daughter, $0.6m_{Pl}$")
    ladder = [LadderState(1.6, (1.2, 0.8)), LadderState(1.2, (0.8,))]
    ax.scatter([item.mass for item in ladder for _ in item.radiative_channels()],
               [e for item in ladder for e in item.radiative_channels()], color=COLORS[1],
               marker="D", s=32, label="Discrete ladder lines", zorder=5)
    style(ax, "One-photon recoil", "$M/m_{Pl}$", "$E_\\gamma/E_{Pl}$")
    ax.legend(loc="upper left", fontsize=8)

    ax = axes[0, 1]
    incoming = tuple(Channel(*v) for v in (("in", 0, 0.12), ("R+X", 1.5, 0.4),
                                           ("no R", 0, 0.08)))
    capture = [abs(scattering_matrix(float(m), 1.7, incoming).get(("R+X", "in"), 0))**2 for m in x]
    ax.plot(x, capture, color=COLORS[0], label="Formation, equal to inverse with $R+X$")
    ax.axvline(1.5, color="#a9a9ae", linestyle="--", label="Channel edge")
    style(ax, "Formation through a single on-shell doorway", "$\\sqrt{s}$ (model units)",
          "Channel probability")
    ax.legend(loc="upper left", fontsize=8)

    ax = axes[1, 0]
    for action, color in zip((2, 4, 8), COLORS):
        y = [log_width_suppressed(float(m), action)/log(10) for m in x]
        ax.plot(x, y, color=color, label=f"Action parameter {action}")
    ax.axhline(-6, color="#555a63", linestyle="--", label="Illustrative lifetime target")
    ax.set_ylim(-30, 0.8)
    style(ax, "Smooth dynamical suppression", "$M/m_{Pl}$", "$\\log_{10}(\\Gamma/\\Gamma_0)$")
    ax.legend(loc="lower right", fontsize=8)

    ax = axes[1, 1]
    cap = 1.0
    ax.step(x, np.ones_like(x), color=COLORS[0], lw=2, label="Soft loss, 1% of mass")
    ax.step(x, np.asarray(1/x <= cap, dtype=float), color=COLORS[1], lw=2, linestyle="--",
            label="Direct full conversion")
    ax.fill_between(x, -0.07, 0.19, where=x < 1, color="#f0d7cb",
                    label="Direct gate vetoes")
    ax.set_ylim(-0.08, 1.08)
    ax.set_yticks([0, 1], ["Excluded", "Passes gate"])
    style(ax, "Exact power gate on two distinct channels", "$M/m_{Pl}$", "")
    ax.legend(loc="center right", fontsize=8)
    save(fig, "channels-and-survival.png")


def clocks() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.4), layout="constrained")
    fig.suptitle("Threshold orientation depends on the clock law",
                 fontsize=16, fontweight="bold")
    x = np.geomspace(0.19, 12, 510)
    x20 = 20e-9 / PlanckUnits().mass
    ax = axes[0, 0]
    for y, color, label in zip((2*x, 1/x, np.ones_like(x), x**2), COLORS,
                               ("Crossing", "Reduced Compton", "Planck", "Toy $M^2$")):
        ax.loglog(x, y, color=color, label=label)
    ax.axvline(x20, color="#555a63", linestyle="--", lw=1, label="20 μg")
    style(ax, "Candidate time scales", "$M/m_{Pl}$", "$\\tau/t_{Pl}$")
    ax.legend(ncols=2, fontsize=8)

    ax = axes[0, 1]
    names = ("crossing", "Planck", "Compton", "time proportional to M²")
    for color, name in zip(COLORS, names):
        ax.loglog(x, [full_release_powers(float(m))[name] for m in x], color=color, label=name)
    ax.axhline(0.4, color="#555a63", ls="--", label="Example cap")
    style(ax, "Complete conversion", "$M/m_{Pl}$", "$P/P_{Pl}$")
    ax.legend(fontsize=8, loc="upper left")

    ax = axes[1, 0]
    short = np.linspace(0.10, 4, 500)
    bounded = short/(1+short**2)
    ax.plot(short, bounded, color=COLORS[4], label="Competing times $1+M^2$")
    ax.axhline(0.4, color="#555a63", ls="--", label="Example cap = 0.4")
    ax.fill_between(short, 0.4, bounded, where=bounded > 0.4, color="#dce8f1",
                    label="Excluded for $0.5<M/m_{Pl}<2$")
    style(ax, "Bounded exclusion from a stipulated nonmonotone clock", "$M/m_{Pl}$", "$P/P_{Pl}$")
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    m = np.geomspace(5e-5, 0.35, 510)+0.8
    radiation = (m*m - 0.8**2)/(2*m)
    ax.loglog(m-0.8, radiation/(2*m), color=COLORS[0], label="Crossing")
    ax.loglog(m-0.8, radiation, color=COLORS[1], label="Planck")
    ax.loglog(m-0.8, radiation**2, color=COLORS[2], label="Inverse radiation energy")
    ax.axvline(x20-0.8, color="#555a63", ls="--", lw=1, label="20 μg initial mass")
    style(ax, "Partial loss to a fixed $0.8m_{Pl}$ daughter",
          "$(M-m_R)/m_{Pl}$", "$P/P_{Pl}$")
    ax.legend(fontsize=8, loc="upper left")
    save(fig, "planck-clocks.png")


def spectrum() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.4), layout="constrained")
    fig.suptitle("Endpoint poles respond to independent continuum channels",
                 fontsize=16, fontweight="bold")
    lead = Lead(2.0, 0.6, 0.4)
    critical = lead.lower + lead.coupling**2 / lead.hopping
    bare = np.linspace(1.35, 2.48, 381)
    poles = [lower_pole(float(e), lead) for e in bare]
    ax = axes[0, 0]
    ax.plot(bare, [p.energy if p else np.nan for p in poles], color=COLORS[0],
            label="Below-band pole")
    ax.axhline(lead.lower, color=COLORS[1], ls="--", label="Continuum edge")
    ax.axvline(critical, color="#555a63", ls=":", label="Pole threshold")
    style(ax, "Spectral support", "Bare doorway energy", "Physical pole energy")
    ax.legend(loc="lower right", fontsize=8)

    ax = axes[0, 1]
    residues = [p.doorway_weight if p else 0 for p in poles]
    ax.plot(bare, residues, color=COLORS[0], label="Bound fraction")
    ax.plot(bare, 1-np.asarray(residues), color=COLORS[2], label="Continuum fraction")
    ax.axvline(critical, color="#555a63", ls=":")
    style(ax, "Projection of the prepared doorway", "Bare doorway energy", "Spectral weight")
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    bound = lower_pole(1.6, lead)
    assert bound is not None
    strength = np.geomspace(0.004, 0.11, 150)
    gamma = [-2*pole_with_open_channel(1.6, lead, Lead(0.0, 0.8, float(g)), bound).imag
             for g in strength]
    ax.loglog(strength, gamma, color=COLORS[1], label="Width from outgoing pole")
    ax.loglog(strength, gamma[0]*(strength/strength[0])**2, color="#555a63", ls="--",
              label="Weak-coupling slope $g^2$")
    style(ax, "Gapless channel turns bound pole into resonance",
          "Coupling to gapless channel", "Width (model units)")
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    x = np.linspace(0.28, 2.45, 490)
    cutoff = (4/(6*log(10)))**0.5
    ax.fill_between(x, 2-0.22, 2+0.22, where=x < 1, color=COLORS[0], alpha=0.70)
    ax.fill_between(x, 1-0.22, 1+0.22, where=x < cutoff, color=COLORS[1], alpha=0.72)
    ax.fill_between(x, 0-0.22, 0+0.22, where=x < 1, color=COLORS[2], alpha=0.62)
    ax.set_yticks([0, 1, 2], ["Direct veto only", "Metastable target", "Exact protected model"])
    ax.set_ylim(-0.5, 2.5)
    style(ax, "Example sector labels under differing assumptions", "$M/m_{Pl}$", "")
    save(fig, "spectral-controls.png")


def main() -> None:
    OUTPUT.mkdir(exist_ok=True)
    with plt.rc_context({"font.family": "DejaVu Sans", "axes.labelsize": 9,
                         "axes.titlesize": 10, "text.color": "#252d37",
                         "axes.labelcolor": "#252d37", "axes.titleweight": "bold"}):
        channels()
        clocks()
        spectrum()


if __name__ == "__main__":
    main()
