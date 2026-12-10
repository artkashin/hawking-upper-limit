"""Reproduce the spectral, self-gravity and stability controls of Phase 11."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from matplotlib import pyplot as plt
import numpy as np
from scipy.integrate import quad

from models.geometry_configurations import (
    dirichlet_modes,
    friedrichs_bound_state,
    friedrichs_continuum_density,
    gaussian_energy,
    outgoing_waveguide_flux,
    pitchfork_flow,
    schrodinger_poisson_ground_state,
    schwarzschild_maxwell_scattering,
)


def write_csv(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows([f"{value:.12g}" for value in row] for row in rows)


def run(output):
    output.mkdir(parents=True, exist_ok=True)
    grids = [(25, 250), (35, 350), (35, 700), (35, 1400)]
    states = [schrodinger_poisson_ground_state(*grid) for grid in grids]
    write_csv(output / "self-gravity.csv",
              ["outer_radius", "cells", "eigenvalue", "kinetic_energy", "gravitational_energy",
               "half_mass_radius", "virial_defect", "relative_residual", "iterations"],
              [(box, cells, s.eigenvalue, s.kinetic_energy, s.gravitational_energy,
                s.half_mass_radius, 2 * s.kinetic_energy + s.gravitational_energy,
                s.relative_residual, s.iterations)
               for (box, cells), s in zip(grids, states)])

    frequencies = np.geomspace(0.04, 0.9, 21)
    transmission = [schwarzschild_maxwell_scattering(w) for w in frequencies]
    refined = [schwarzschild_maxwell_scattering(w, outer_phase=120, tolerance=5e-10)
               for w in frequencies]
    write_csv(output / "maxwell-transmission.csv",
              ["omega_rs_over_c", "transmission", "refined_transmission",
               "relative_change", "flux_defect"],
              [(w, a.transmission, b.transmission, abs(a.transmission / b.transmission - 1),
                a.flux_defect) for w, a, b in zip(frequencies, transmission, refined)])

    edge, coupling = 1.0, 0.4
    crossing = edge + coupling**2 * np.sqrt(np.pi)
    rows = []
    for bare in (crossing - 0.4, crossing - 0.1, crossing, crossing + 0.1, crossing + 0.4):
        bound = friedrichs_bound_state(bare, edge, coupling)
        pole, residue = bound if bound is not None else (np.nan, 0.0)
        continuous_weight, error = quad(
            lambda x: friedrichs_continuum_density(x, bare, edge, coupling),
            0, np.inf, epsabs=1e-10,
        )
        rows.append((bare, crossing, int(bound is not None), pole, residue, continuous_weight,
                     abs(residue + continuous_weight - 1), error))
    write_csv(output / "dressed-state.csv",
              ["bare_energy", "critical_bare_energy", "has_bound_state", "pole_energy",
               "pole_weight", "continuum_weight", "normalization_error", "quadrature_error"],
              rows)

    fig, grid = plt.subplots(3, 2, figsize=(10, 9.5), layout="constrained")
    guide, maxwell, binding, bifurcation, modes, dressed = grid.flat
    omega = np.linspace(0.01, 2.2, 500)
    for cutoff, label in [(0.0, "Massless"), (1.0, "First transverse mode")]:
        guide.plot(omega, outgoing_waveguide_flux(omega, cutoff), label=label)
    guide.axvline(1, linestyle=":", color="#686868")
    guide.set(xlabel=r"Drive frequency $\omega$", ylabel="Normalized outgoing flux",
              title="Exact cutoff for a specified channel")
    guide.legend(fontsize=8)

    maxwell.loglog(frequencies, [p.transmission for p in transmission], "o-", color="#14667c",
                   markersize=3)
    maxwell.set(xlabel=r"Dimensionless frequency $\omega r_s/c$", ylabel="Transmission",
                title="Schwarzschild Maxwell barrier, ℓ = 1")

    radius = np.geomspace(0.65, 12, 300)
    for mass in (0.65, 1.0, 1.5):
        binding.semilogx(radius, gaussian_energy(radius, mass), label=f"Mass {mass:g}")
    binding.axhline(0, linewidth=1, linestyle=":", color="#686868")
    binding.set(xlabel="Gaussian width", ylabel="Energy in trial family", ylim=(-0.21, 0.3),
                title="Newtonian self-binding")
    binding.legend(fontsize=8)

    parameter = np.linspace(0, 1.3, 300)
    branch = np.sqrt(parameter)
    assert np.max(np.abs(pitchfork_flow(parameter, branch))) < 1e-12
    bifurcation.plot(np.linspace(-1.3, 0), np.zeros(50), color="#14667c", label="Stable")
    bifurcation.plot(parameter, np.zeros_like(parameter), "--", color="#993d36", label="Unstable")
    bifurcation.plot(parameter, branch, color="#14667c")
    bifurcation.plot(parameter, -branch, color="#14667c")
    bifurcation.set(xlabel="Control parameter", ylabel="Equilibrium amplitude",
                    title="Continuous-onset stability bifurcation")
    bifurcation.legend(fontsize=8)
    lengths = np.geomspace(0.7, 15, 350)
    for index in range(3):
        modes.loglog(lengths, dirichlet_modes(1, 3)[index] / lengths, label=f"Mode {index + 1}")
    modes.set(xlabel="Cavity length", ylabel="Dirichlet frequency",
              title="Boundary-dependent discrete modes")
    modes.legend(fontsize=8)

    detuning = np.linspace(-0.45, 0.2, 160)
    poles = [friedrichs_bound_state(crossing + d, edge, coupling) for d in detuning]
    residue = [pole[1] if pole is not None else 0 for pole in poles]
    dressed.plot(detuning, residue, color="#14667c")
    dressed.axvline(0, color="#686868", linestyle=":")
    dressed.set(xlabel="Bare energy relative to threshold", ylabel="Bound-state spectral weight",
                title="Dressed eigenstate meets continuum", ylim=(-0.03, 1))
    for axis in grid.flat:
        axis.grid(linewidth=0.4, alpha=0.32)
    fig.savefig(output / "configuration-controls.png", dpi=110)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/phase11"))
    run(parser.parse_args().output)


if __name__ == "__main__":
    main()
