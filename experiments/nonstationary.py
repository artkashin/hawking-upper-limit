"""Produce nonstationary spectra, quadrature checks, and closure diagnostics."""

from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simpson

from models.nonstationary import SCENARIOS, beta, prescribed_map, soft_coefficient
from models.peeling_balance import evolve

OUT = Path(__file__).resolve().parents[1] / "results" / "phase2"
CASES = (*SCENARIOS, "mobius_segment")


def table(filename, columns, rows):
    with (OUT / filename).open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(columns)
        writer.writerows(rows)


def spectrum(ray, outgoing, incoming):
    """Integrate |beta|^2 over a finite incoming band in log coordinates."""
    return np.array([simpson(incoming*abs(beta(ray, w, incoming))**2,
                             x=np.log(incoming)) for w in outgoing])


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    summary = []
    convergence = []
    outgoing = np.geomspace(.001, 38., 109)
    incoming = np.geomspace(1e-6, 210., 221)
    check_frequencies = np.array([.002, .025, .25, 1., 3., 9.])
    for name in CASES:
        ray = prescribed_map(name, 240)
        particles = spectrum(ray, outgoing, incoming)
        flux_energy = simpson(ray.flux, x=ray.u)
        spectral_energy = simpson(outgoing**2*particles, x=np.log(outgoing))
        tail = soft_coefficient(ray.slope[0], ray.slope[-1])
        summary.append((name, ray.slope[-1], flux_energy, spectral_energy,
                        spectral_energy/flux_energy, min(ray.flux), tail,
                        outgoing[0]*particles[0]))
        table(f"{name}_rays.csv", ("u", "p", "p_prime", "kappa", "kappa_prime", "epsilon", "flux"),
              zip(*(values[::6] for values in (ray.u, ray.p, ray.slope, ray.kappa, ray.rate,
                                                ray.epsilon, ray.flux)), strict=True))
        table(f"{name}_spectrum.csv", ("omega", "dN_domega", "omega_dN_domega"),
              zip(outgoing, particles, outgoing*particles, strict=True))
        refined_incoming = np.geomspace(1e-7, 420., 469)
        fine_ray = prescribed_map(name, 480)
        fine = spectrum(fine_ray, check_frequencies, refined_incoming)
        time_only = spectrum(ray, check_frequencies, refined_incoming)
        frequency_only = spectrum(fine_ray, check_frequencies, incoming)
        for w, a, b, c in zip(check_frequencies, time_only, frequency_only, fine, strict=True):
            convergence.append((name, w, a, b, c, abs(a-c)/c, abs(b-c)/c))
        label = name.replace("_", " ")
        axes[0, 0].plot(ray.u, ray.kappa, label=label)
        axes[0, 1].plot(ray.u, ray.flux)
        axes[1, 0].loglog(outgoing, outgoing*particles)
    table("spectral_summary.csv", ("scenario", "late_slope", "signed_flux_energy", "band_particle_energy",
                                   "energy_ratio", "minimum_flux", "analytic_soft_coefficient",
                                   "omega_dN_domega_at_0.001"), summary)
    table("convergence.csv", ("scenario", "omega", "coarse_time", "coarse_incoming", "refined",
                              "relative_time_change", "relative_incoming_change"), convergence)
    if max(abs(row[4]-1) for row in summary) > .01:
        raise RuntimeError("Band-integrated energy disagrees with flux by over one percent.")
    if max(max(row[-2:]) for row in convergence) > .01:
        raise RuntimeError("Spectral convergence exceeds the stated tolerance.")

    packet_ray = prescribed_map("mobius_segment", 240)
    band = np.linspace(.1, .6, 121)
    centers = np.linspace(-12, 50, 125)
    coefficients = np.array([beta(packet_ray, w, incoming) for w in band])
    packet_counts = []
    for center in centers:
        weight = np.exp(1j*band*center)/np.sqrt(band[-1]-band[0])
        transformed = simpson(weight[:, None]*coefficients, x=band, axis=0)
        packet_counts.append(simpson(incoming*abs(transformed)**2, x=np.log(incoming)))
    table("mobius_packets.csv", ("packet_center_u", "band_low", "band_high", "expected_count"),
          ((center, band[0], band[-1], number)
           for center, number in zip(centers, packet_counts, strict=True)))

    for name, initial, end, coupling in [
        ("linear", 1., 40., .2), ("inverse", .4, 60., .01), ("flat_zero_flux", 1., 20., 1.)
    ]:
        values = evolve(name, initial, end, coupling=coupling)
        table(f"balance_{name}.csv", ("u", "kappa", "kappa_prime", "log_p_prime", "p", "flux",
                                      "state_energy", "radiated_energy", "balance_residual"),
              zip(*values, strict=True))
        axes[1, 1].plot(values[0], values[1], label=name.replace("_", " "))
    axes[0, 0].set(xlabel="Retarded time", ylabel="Peeling rate", title="Finite ray-map profiles")
    axes[0, 0].legend(fontsize="x-small")
    axes[0, 1].set(xlabel="Retarded time", ylabel="Signed flux", title="Schwarzian energy flux")
    axes[1, 0].set(xlabel="Outgoing frequency", ylabel="ω dN/dω", title="Bogoliubov spectra")
    axes[1, 1].set(xlabel="Retarded time", ylabel="Peeling rate", title="Energy-balance closures")
    axes[1, 1].legend(fontsize="small")
    fig.savefig(OUT / "diagnostics.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    main()
