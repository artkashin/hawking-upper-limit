"""Generate Phase 14 results with python -m experiments.continuous_mass."""

import csv
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from models.continuous_mass import (
    finite_surface_mode,
    flat_activation,
    isolated_zero_amplitude,
    leading_soft_factor,
    mass_packet,
    matching_spectral_moments,
    packet_overlap,
    pair_phase_space,
    scattering_matrix,
    surface_mode,
    threshold_weight,
)


def write_table(directory, filename, columns, rows):
    with (directory / filename).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow(f"{value:.12g}" if isinstance(value, (float, np.floating)) else value
                            for value in row)


def run(directory):
    directory.mkdir(parents=True, exist_ok=True)
    packet_rows = []
    for momentum in (0.0, 2.0):
        for time in (0, 1, np.pi, 2*np.pi, 20):
            norm = quad(lambda m: abs(mass_packet(m, time, momentum=momentum))**2, 1, 2)[0]
            middle_window = quad(lambda m: abs(mass_packet(m, time, momentum=momentum))**2, 1.2, 1.6)[0]
            packet_rows.append((momentum, time, norm, middle_window,
                                abs(packet_overlap(time, momentum=momentum))**2))
    write_table(directory, "mass-packets.csv", ("momentum", "time", "norm_squared", "window_probability",
                                                "autocorrelation_squared"), packet_rows)

    write_table(directory, "matching-spectra.csv", ("laplace_scale", "generalized_free", "free_pair", "abs_error"),
                ((scale, kl, pair, abs(kl - pair)) for scale in (0.1, 0.25, 0.5, 1.0, 2.0)
                 for kl, pair in [matching_spectral_moments(scale)]))

    write_table(directory, "analytic-boundaries.csv", ("energy", "entire_polynomial", "flat_profile",
                                                       "branch_weight"),
                ((e, isolated_zero_amplitude(e), flat_activation(e, 2), threshold_weight(e, 2))
                 for e in (0.5, 1.0, 1.5, 1.999999, 2.0, 2.000001, 2.01, 2.1, 2.5, 3.0)))

    scattering_rows = []
    for energy in (1.1, 1.5, 2.0, 2.000001, 2.001, 2.1, 3.0):
        mat = scattering_matrix(energy)
        scattering_rows.append((energy, mat.shape[0], pair_phase_space(energy, 1.5, 0.5),
                                abs(mat[0, 0] - 1)**2, abs(mat[1, 0])**2 if len(mat) == 2 else 0,
                                np.linalg.norm(mat.T.conj() @ mat - np.eye(len(mat)), ord=np.inf)))
    write_table(directory, "open-channel-scattering.csv", ("total_cm_energy", "open_channels", "daughter_phase_space",
                "elastic_t_matrix_proxy", "conversion_probability", "unitarity_residual"), scattering_rows)

    write_table(directory, "soft-factors.csv", ("soft_energy", "factor", "zero_hard_leading_norm_squared",
                                               "nonzero_hard_leading_norm_squared"),
                ((omega, factor, abs(factor * 0.0)**2, abs(factor * (0.2 + 0.1j))**2)
                 for omega in (0.1, 0.01, 0.001, 0.0001) for factor in [leading_soft_factor(omega)]))

    surface_rows = []
    for momentum in (np.pi/3, np.pi/2, 2*np.pi/3, np.pi):
        exact = surface_mode(momentum)
        for rows in (16, 32, 64, 128):
            energy, weight = finite_surface_mode(momentum, rows)
            surface_rows.append((momentum, rows, exact is not None, exact[0] if exact else "",
                                 exact[1] if exact else "", energy, weight))
    write_table(directory, "surface-branch.csv", ("crystal_momentum", "rows", "bound_mode_exists", "exact_energy",
                 "exact_boundary_weight", "finite_energy", "finite_boundary_weight"), surface_rows)


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[1] / "results" / "phase14")
