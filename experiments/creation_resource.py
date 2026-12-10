"""Reproduce the Phase 10 conditional comparisons and analytic controls."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from matplotlib import pyplot as plt
import numpy as np

from models.creation_resource import (
    hawking_action,
    log_resource_ratio,
    qubit_transition_probability,
)


SCENARIOS = (
    ("Inverse-mass requirement", 1.0, 1.0),
    ("Constant requirement", 0.0, 1.0),
    ("Equal scaling", -1.0, 1.0),
    ("Reversed activation", -2.0, 1.0),
)


def run(output):
    output.mkdir(parents=True, exist_ok=True)
    masses = np.array([0.01, 0.1, 0.5, 1, 2, 10, 100])
    ratios = [np.exp(log_resource_ratio(masses, 1, 1, p, q)) for _, p, q in SCENARIOS]
    with (output / "budgets.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["mass_over_planck_mass", *(name for name, _, _ in SCENARIOS),
                         "rest_energy_times_peeling_time_over_hbar"])
        for row in zip(masses, *ratios, hawking_action(masses)):
            writer.writerow([f"{value:.12g}" for value in row])

    action = np.geomspace(1e-8, np.pi / 2, 320)
    mass = np.geomspace(1e-2, 1e2, 320)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    left.axvspan(1e-2, 1, color="#e5e7eb", label="Formal small-mass regime")
    left.axhline(1, color="#262626", linewidth=1, linestyle="--")
    for name, p, q in SCENARIOS:
        left.loglog(mass, np.exp(log_resource_ratio(mass, 1, 1, p, q)), label=name)
    left.set(xlabel=r"Mass $M/m_P$", ylabel="Required resource / budget",
             title="Conditional resource crossings")
    left.legend(fontsize=8, loc="best")
    right.loglog(action, qubit_transition_probability(action), color="#126782")
    right.set(xlabel=r"Rotation action $|g|\Delta t/\hbar$", ylabel="Transition probability",
              title="Two-level quantum counterexample")
    for axis in (left, right):
        axis.grid(visible=True, which="major", linewidth=0.4, alpha=0.35)
    fig.savefig(output / "conditional-resources.png", dpi=125)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/phase10"))
    run(parser.parse_args().output)


if __name__ == "__main__":
    main()
