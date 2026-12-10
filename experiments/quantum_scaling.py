"""Reproduce the Phase 16 scale, matching and spectral diagnostics."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from models.quantum_scaling import (
    action_dilation,
    cubic_horizon_observables,
    cubic_light_ring,
    cubic_metric,
    cubic_test_field_observables,
    cubic_validity,
    cutoff_binding_integral,
    cutoff_matched_coupling,
    distance_critical_mass,
    euclidean_propagator,
    improved_horizons,
    improved_metric,
    local_cubic_epsilon,
    mass_and_geometry_measure,
    matched_metric_profiles,
    matched_response,
    naive_cubic_f_roots,
    physical_log,
    two_center_edge,
    two_center_eigenvalues,
)


def write_table(directory, filename, columns, rows):
    with (directory / filename).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow(f"{v:.12g}" if isinstance(v, (float, np.floating)) else v for v in row)


PRESCRIPTIONS = ("areal", "distance", "curvature", "saturating")
CUBIC_STRESS_EPSILON = (6/7)**6/7


def eft_controls(directory):
    write_table(directory, "action-weights.csv", ("dilation", "cosmological", "einstein_hilbert", "quadratic",
                                                  "cubic", "cubic_over_einstein"),
                ((s, *action_dilation(s), s**-4) for s in (0.25, 0.5, 1, 2, 4, 10)))
    write_table(directory, "matched-running-log.csv", ("physical_momentum", "subtraction_scale", "local",
                                                        "nonlocal", "total"),
                ((q, mu, *physical_log(q, mu, 0.2, 0.03))
                 for q in (0.5, 2, 8) for mu in (0.25, 1, 4, 16)))

    def diagnostics():
        for mass in (1, 2, 3, 5, 8, 10, 20, 100):
            v, d, vm, dm, curvature = cubic_validity(mass)
            yield mass, local_cubic_epsilon(mass), v, d, v/vm, d/dm, curvature, v < vm and d < dm

    write_table(directory, "validity-bracket.csv", ("mass_in_planck_units", "epsilon_c6_one", "value_bound",
                "slope_bound", "bound_over_sign_margin", "bound_over_slope_margin", "ellP2_sqrtK_at_inner",
                "displayed_term_certifies_sign_and_slope"), diagnostics())

    def cubic_rows():
        for e in (-0.01, 0, 0.001, 0.01, 0.9*CUBIC_STRESS_EPSILON, CUBIC_STRESS_EPSILON,
                  1.02*CUBIC_STRESS_EPSILON):
            roots = naive_cubic_f_roots(e)
            first_order = 1-e
            f_at_first, g_at_first = cubic_metric(first_order, e)
            outer = roots[-1] if roots else None
            g_at_root = cubic_metric(outer, e)[1] if outer else ""
            yield e, first_order, 1+2*e/5, f_at_first, g_at_first, len(roots), outer or "", g_at_root

    write_table(directory, "cubic-geometry.csv", ("epsilon", "linearized_horizon_x", "linearized_temperature_ratio",
                "lapse_residual_at_linearized_horizon", "radial_residual_at_linearized_horizon",
                "formal_lapse_root_count_with_multiplicity", "formal_outer_lapse_root", "radial_at_formal_root"),
                cubic_rows())
    write_table(directory, "cubic-probe-observables.csv", ("mass_in_planck_units", "epsilon", "horizon_x",
                "temperature_ratio", "light_ring_x", "critical_impact_length_over_rs", "test_radius_x",
                "schwarzschild_K_times_rs4", "corrected_K_times_rs4", "schwarzschild_potential_times_rs2",
                "corrected_potential_times_rs2"),
                ((m, e, *cubic_horizon_observables(m), *cubic_light_ring(e), x, *cubic_test_field_observables(x, e))
                 for m in (10, 20, 100) for e in (local_cubic_epsilon(m),) for x in (1.5, 2.0, 4.0)))
    write_table(directory, "higher_derivative_resummation.csv", ("euclidean_z", "exact_rational",
                "low_energy_series", "relative_truncation_error"),
                ((z, exact, expansion, (expansion-exact)/exact) for z in (0.01, 0.1, 0.5, 1, 2)
                 for exact, expansion in (euclidean_propagator(z),)))


def running_controls(directory):
    def roots():
        for kind in PRESCRIPTIONS:
            for p in (0.25, 0.75, 1.2, 1.9, 2.1, 2.45, 2.50, 2.60, 2.8, 4, 8):
                positions = improved_horizons(p, kind)
                yield kind, p, p/2, improved_metric(p, p, kind), len(positions), (
                    positions[0] if positions else ""), (positions[-1] if positions else "")

    write_table(directory, "rg-scale-setting.csv", ("prescription", "p_twice_mass_in_rg_units", "mass_in_rg_units",
                "metric_at_reference_horizon", "positive_roots", "first_root", "last_root"), roots())
    write_table(directory, "rg-critical-comparison.csv", ("prescription", "distance_gamma", "p_extremal",
                                                          "radius_in_rg_units"),
                [("areal", "", 2, 1), ("curvature", "", 3*np.sqrt(3)/2, np.sqrt(3)),
                 ("saturating", "", "none", "")] +
                [("distance", gamma, *distance_critical_mass(gamma)) for gamma in (0, 0.5, 1, 4.5, 10, 100)])


def spectral_controls(directory):
    scale = 0.32
    edge = two_center_edge(scale)
    write_table(directory, "contact-renormalization.csv", ("cutoff", "matched_kappa", "bare_coupling",
                "independent_loop_integral", "coupling_times_loop"),
                ((cutoff, scale, coupling, integral, coupling*integral)
                 for cutoff in (2, 10, 100, 1000, 10000)
                 for coupling in (cutoff_matched_coupling(cutoff, scale),)
                 for integral in (cutoff_binding_integral(cutoff, scale),)))
    write_table(directory, "contact-two-center-spectrum.csv", ("distance_over_critical", "distance", "matched_kappa",
                "even_eigenvalue_over_kappa2", "odd_eigenvalue_over_kappa2"),
                ((ratio, edge*ratio, scale, even/scale**2, odd/scale**2 if odd is not None else "unbound")
                 for ratio in (0.5, 0.9, 0.999, 1, 1.0001, 1.001, 1.01, 1.05, 1.25, 2, 4)
                 for even, odd in (two_center_eigenvalues(edge*ratio, scale),)))
    write_table(directory, "matched-uv-poles.csv", ("euclidean_z", "one_pole", "two_positive_poles",
                                                   "difference_over_z_squared"),
                ((z, first, second, (second-first)/z**2) for z in (0.001, 0.01, 0.1, 1, 10)
                 for first, second in (matched_response(z),)))
    write_table(directory, "matched-uv-metrics.csv", ("radius_in_reference_units", "p", "regular_core_metric",
                                                     "singular_core_metric", "difference_times_x7"),
                ((x, p, regular, singular, (regular-singular)*x**7)
                 for p in (1.0, 2.8) for x in (0.02, 0.1, 1.0, np.sqrt(2), 5, 10, 30)
                 for regular, singular in (matched_metric_profiles(x, p),)))
    write_table(directory, "discrete-geometry-continuous-mass.csv", ("bin_lower", "bin_upper", "geometry_eigenvalue_1",
                "geometry_eigenvalue_2", "total_mass_probability"),
                ((a, b, *weights, weights.sum())
                 for a, b in ((1, 2), (1.2, 1.6), (1.3, 1.3), (1.3, 1.31), (1.3, 1.30001))
                 for weights in (mass_and_geometry_measure(1, 2, [0.6, 0.4], a, b),)))


def plot(directory):
    fig, axes = plt.subplots(1, 3, figsize=(13.1, 4), layout="constrained")
    x = np.linspace(0.65, 1.2, 450)
    f, g = cubic_metric(x, CUBIC_STRESS_EPSILON)
    axes[0].plot(x, f, label="Lapse coefficient", color="#196078")
    axes[0].plot(x, g, label="Radial coefficient", color="#AC432F", linestyle="--")
    axes[0].axhline(0, color="#253040", linewidth=0.8)
    axes[0].scatter([6/7], [0], color="#152033", facecolor="white", zorder=4)
    axes[0].set(xlabel=r"Areal radius $r/r_s$", ylabel="Metric coefficient",
                title="Extrapolated cubic truncation", ylim=(-0.6, 0.52))
    axes[0].legend(frameon=False, loc="lower right", fontsize=8)

    colors = ("#196078", "#6E6288", "#AC432F", "#3F775A")
    for kind, color in zip(PRESCRIPTIONS, colors):
        p = np.linspace(0.35, 3.6, 220)
        branch = [improved_horizons(point, kind) for point in p]
        outer = [rr[-1] if rr else np.nan for rr in branch]
        axes[1].plot(p, outer, label=kind.capitalize(), color=color)
    axes[1].set(xlabel=r"ADM parameter $2G_0 M/L$", ylabel=r"Outer root $r/L$", title="RG scale prescriptions")
    axes[1].legend(frameon=False, loc="upper left", fontsize=8)

    distance = np.linspace(0.6, 2.5, 200)
    eigen = [two_center_eigenvalues(d*two_center_edge(1), 1) for d in distance]
    axes[2].plot(distance, [pair[0] for pair in eigen], color="#196078", label="Even bound state")
    axes[2].plot(distance, [pair[1] if pair[1] is not None else np.nan for pair in eigen],
                 color="#AC432F", linestyle="--", label="Odd bound state")
    axes[2].axhline(0, color="#253040", linewidth=0.8)
    axes[2].scatter([1], [0], color="#152033", facecolor="white", zorder=4)
    axes[2].set(xlabel=r"Center separation $d/d_*$", ylabel=r"Energy $E/\kappa_0^2$",
                title="Renormalized contact model")
    axes[2].legend(frameon=False, loc="lower right", fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.19)
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(directory / "quantum-scaling-diagnostics.png", dpi=140)
    plt.close(fig)


def run(directory):
    directory.mkdir(parents=True, exist_ok=True)
    eft_controls(directory)
    running_controls(directory)
    spectral_controls(directory)
    plot(directory)


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[1] / "results" / "phase16")
