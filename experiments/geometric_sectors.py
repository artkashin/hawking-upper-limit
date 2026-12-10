"""Generate Phase 13 control results with python -m experiments.geometric_sectors."""

import csv
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from models.geometric_sectors import (
    axial_flux_moments,
    oscillator_response,
    outgoing_vaidya,
    reactivation_evolution,
    two_body_cm,
)


def write_csv(directory, file_name, header, rows):
    with (directory / file_name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow(f"{value:.12g}" for value in row)


def run(directory):
    directory.mkdir(parents=True, exist_ok=True)
    vaidya_rows = []
    for intervals in (8, 16, 32, 64, 128):
        u = np.linspace(0.0, 1.0, intervals + 1)
        mass, flux = outgoing_vaidya(u)
        radiated = simpson(flux, x=u)
        vaidya_rows.append((intervals, mass[0] - mass[-1], radiated, abs(radiated - (mass[0] - mass[-1]))))
    write_csv(directory, "vaidya-balance.csv", ("intervals", "mass_loss", "integrated_flux", "error"), vaidya_rows)

    order = 32
    sphere, beams = axial_flux_moments(8, order)
    write_csv(directory, "flux-moments.csv", ("degree", "spherical", "opposed_beams"),
              zip(range(len(sphere)), sphere, beams))

    regulator = 10.0 ** -np.arange(1, 8)
    static = oscillator_response(0, 1.0, 1.0, regulator)
    subgap = oscillator_response(0.5, 1.0, 1.0, regulator)
    write_csv(directory, "response-regulator.csv", ("eta", "static_real", "subgap_imag", "subgap_imag_over_eta"),
              zip(regulator, static.real, subgap.imag, subgap.imag / regulator))

    coupling = 0.1
    times = (0, np.pi / (2 * np.sqrt(2) * coupling), np.pi / (np.sqrt(2) * coupling))
    rows = []
    for time in times:
        evolution = reactivation_evolution(time, coupling)
        rows.append((time, *abs(evolution[:, 1])**2, abs(evolution[0, 0])**2,
                     abs(evolution[1, 3])**2))
    write_csv(directory, "fixed-hamiltonian.csv",
              ("time", "in_to_ground", "in_to_in", "in_to_excited", "in_to_out", "ground_survival", "out_to_in"), rows)
    write_csv(directory, "recoil-ledger.csv", ("total_energy", "body_mass", "body_energy", "photon_energy"),
              ((2.0, mass, *two_body_cm(2.0, mass)) for mass in (1.0, 0.5)))


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[1] / "results" / "phase13")
