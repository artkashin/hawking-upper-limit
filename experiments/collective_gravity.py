"""Generate Phase 17 diagnostics with python -m experiments.collective_gravity."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, trapezoid

from models.collective_gravity import (
    BosonDimer, CorpuscularInputs, OutgoingLead, finite_count_couplings,
    fragmentation_channels, gaussian_coulomb_energy, isotropic_pair_mass_density, lead_current,
    massless_invariant_mass_squared, self_energy_diagnostic,
)


def run():
    pair_mass_sq = {}
    for angle in (0, np.pi / 2, np.pi):
        momenta = [[0, 0, 1], [float(np.sin(angle)), 0, float(np.cos(angle))]]
        pair_mass_sq[str(round(angle, 6))] = float(massless_invariant_mass_squared(momenta))
    budgets_closed = {1: 1.0, 2: 1.1, 3: 2.8, 4: 3.2}
    source_models = {"in_band": OutgoingLead(3), "below_band": OutgoingLead(0.4)}
    times = np.linspace(0, 40, 401)
    sites = 24
    data = {}
    traces = {}
    for name, lead in source_models.items():
        state, derivative = lead.finite_evolution(times, 120)
        large, _ = lead.finite_evolution(times, 240)
        outgoing = np.sum(abs(state[:, sites:])**2, axis=1)
        probability_derivative = 2 * np.sum(
            (state[:, sites:].conj() * derivative[:, sites:]).real, axis=1,
        )
        current = lead_current(state[:, sites - 1], state[:, sites], lead.hopping)
        spectral = lead.source_amplitude(times)
        poles = lead.poles()
        profile = lead.stationary_profile(*poles[0], 120) if poles else None
        stationary = ({"lead_occupation": float(np.sum(abs(profile[1:])**2)),
                       "max_current": float(max(abs(lead_current(profile[1:-1], profile[2:])))),
                       "norm": float(np.sum(abs(profile)**2))} if poles else None)
        data[name] = {
            "band": lead.band, "source_spectral_atoms": poles, "continuum_weight": lead.continuum_weight(),
            "at_t40": {"source_survival": float(abs(state[-1, 0])**2),
                       "outgoing_probability_past_bond": float(outgoing[-1])},
            "max_norm_error": float(max(abs(np.sum(abs(state)**2, axis=1) - 1))),
            "max_current_balance_error": float(max(abs(probability_derivative - current))),
            "integrated_current_error": float(abs(trapezoid(current, times) - outgoing[-1])),
            "max_source_amplitude_120_vs_240_error": float(max(abs(state[:, 0] - large[:, 0]))),
            "max_outgoing_120_vs_240_error": float(max(abs(outgoing - np.sum(abs(large[:, sites:])**2, axis=1)))),
            "max_source_amplitude_exact_continuum_error": float(max(abs(state[:, 0] - spectral))),
            "stationary_dressed_state": stationary,
        }
        traces[name] = outgoing, abs(state[:, 0])**2

    counts = np.asarray([16, 32, 64, 128, 256, 512])
    critical = [BosonDimer(n, 1).ground_properties() for n in counts]
    critical_gaps = [row["gap"] for row in critical]
    gap_fit = float(np.polyfit(np.log(counts), np.log(critical_gaps), 1)[0])
    fixed_count = {str(g): {**BosonDimer(24, g).ground_properties(),
                             "harmonic_gap": BosonDimer(24, g).mean_field_gap()}
                   for g in (0.25, 0.75, 1, 1.25, 1.5)}
    crossing_tilts = np.linspace(-0.02, 0.02, 81)
    crossing = [BosonDimer(24, 1.5, tilt=t).ground_properties() for t in crossing_tilts]
    dimer = BosonDimer(32, 1.2)
    closed_state, closed_energy = dimer.evolve(times)
    returned, _ = dimer.evolve(-times[-1], closed_state[-1])
    depletion = dimer.minus_occupation(closed_state) / dimer.count
    pairs = {}
    for n in (1, 2, 8, 128, 1024):
        pair_only, with_extra = finite_count_couplings(n)
        pairs[str(n)] = {"a_squared": float(pair_only**2), "b_squared": float(with_extra**2),
                         "difference": float((with_extra**2 - pair_only**2))}
    scaling_rows = {}
    for name, assumptions in {
        "unit_coefficients": CorpuscularInputs(),
        "half_occupation_budget": CorpuscularInputs(energy_fraction=0.5),
        "two_radius_wavelength": CorpuscularInputs(radius_multiple=2),
        "high_vertex_and_frequency": CorpuscularInputs(frequency_coefficient=2, coupling_coefficient=3),
    }.items():
        scaling_rows[name] = dict(zip(("lambda", "E_c", "N", "alpha", "N_alpha"), assumptions.scaling(20)))

    summary = {
        "E01_relativistic_mass": {
            "pair_mass_squared_at_relative_angle": pair_mass_sq,
            "isotropic_pair_density_integral": quad(lambda m: isotropic_pair_mass_density(m, 1), 0, 2)[0],
            "isotropic_pair_mean_mass": quad(lambda m: m * isotropic_pair_mass_density(m, 1), 0, 2)[0],
        },
        "E02_binding": {
            "sharp_nonnegative_coulomb_threshold": 4 / np.pi,
            "gaussian_zero_coefficient": 2,
            "gaussian_energy_at_R1": {str(g): float(gaussian_coulomb_energy(1, g))
                                      for g in (1, 4 / np.pi, 1.5, 2.1)},
            "heuristic_maximum_R_for_K_B_equal_1": np.sqrt(3),
            "heuristic_energy_slope_curvature_at_maximum": self_energy_diagnostic(np.sqrt(3), 1, 1),
        },
        "E03_corpuscular_inputs_at_M20": scaling_rows,
        "E04_dimer_spectrum_at_N24": fixed_count,
        "E05_unitary_source_and_outgoing_lead": {
            **data, "closed_dimer_energy": closed_energy, "closed_dimer_count": dimer.count,
            "max_closed_depletion_fraction": float(max(depletion)),
            "max_closed_return_error": float(max(abs(returned - closed_state[0]))),
        },
        "E06_finite_size": {
            "critical_ground_properties": {str(n): row for n, row in zip(counts, critical)},
            "critical_gap_log_log_fit": gap_fit,
            "critical_gap_last_three_log_log_fit": float(np.polyfit(np.log(counts[-3:]),
                                                                     np.log(critical_gaps[-3:]), 1)[0]),
            "avoided_crossing_minimum_gap_N24_g1_5": min(row["gap"] for row in crossing),
            "max_absolute_tilted_ground_imbalance": max(abs(row["imbalance"]) for row in crossing),
        },
        "E07_count_vs_mass": {
            "fixed_asymptotic_particle_count": 2,
            "invariant_mass_interval": [0, 2],
            "closed_interacting_dimer_fixed_total_count": dimer.count,
            "closed_chosen_mode_occupation_change": float(max(depletion) * dimer.count),
        },
        "E08_fragmentation": {
            "rest_energies": budgets_closed,
            "binding_against_four_free_particles": 4 * budgets_closed[1] - budgets_closed[4],
            "two_fragment_excess_energy": fragmentation_channels(budgets_closed, 4),
            "two_fragment_excess_after_radiation": fragmentation_channels(budgets_closed, 4, 0.25),
            "open_kinematics_zero_coupling_survival_at_t40": float(abs(OutgoingLead(
                3, coupling=0).source_amplitude(40))**2),
        },
        "E09_uv_underdetermination": {
            "squared_couplings": pairs,
            "N1_A_continuum_weight": OutgoingLead(3, coupling=finite_count_couplings(1)[0]).continuum_weight(),
            "N1_B_continuum_weight": OutgoingLead(3, coupling=finite_count_couplings(1)[1]).continuum_weight(),
        },
    }
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), layout="constrained")
    ax = axes[0, 0]
    ax.loglog(counts, critical_gaps, "o-", label="Finite N")
    ax.loglog(counts, critical_gaps[0] * (counts / counts[0])**(-1 / 3), "--", label=r"$N^{-1/3}$")
    ax.set(xlabel="Boson count N", ylabel="Energy gap / J", title="Dimer at critical coupling")
    ax.legend()
    ax = axes[0, 1]
    ax.plot(crossing_tilts, [row["gap"] for row in crossing])
    ax.set(xlabel="Tilt", ylabel="Energy gap / J", title="Avoided crossing, N=24")
    ax = axes[1, 0]
    ax.plot(times, depletion, label="Closed dimer occupation loss")
    for name, (outgoing, _) in traces.items():
        ax.plot(times, outgoing, label=name.replace("_", " ") + " lead escape")
    ax.set(xlabel="Time × J", ylabel="Fraction or probability", title="Redistribution versus escape")
    ax.legend(fontsize=8)
    ax = axes[1, 1]
    for name, lead in source_models.items():
        energy = np.linspace(*lead.band, 500)
        ax.plot(energy, [lead.density(x) for x in energy], label=name.replace("_", " "))
        for pole, _ in lead.poles():
            ax.axvline(pole, linestyle="--", label="Bound atom (position)")
    ax.set(xlabel="Energy / J", ylabel="Source continuum density × J", title="Infinite-lead spectral measure")
    ax.legend(fontsize=8)
    return summary, fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/phase17"))
    opts = parser.parse_args()
    opts.out.mkdir(parents=True, exist_ok=True)
    summary, fig = run()
    (opts.out / "diagnostics.json").write_text(json.dumps(summary, indent=2) + "\n")
    fig.savefig(opts.out / "collective-gravity.png", dpi=125)
    plt.close(fig)


if __name__ == "__main__":
    main()
