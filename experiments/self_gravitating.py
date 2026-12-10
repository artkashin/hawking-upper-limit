"""Reproduce the Phase 15 equilibria, branch diagrams, and dynamical controls."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar

from models.geometry_configurations import gaussian_energy
from models.self_gravitating import (
    boundary_oscillator_mode,
    evolve_width,
    outgoing_field_flux,
    solve_boson_star,
    width_energy,
    width_equilibria,
)


def write_table(directory, filename, columns, rows):
    with (directory / filename).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow(f"{value:.12g}" if isinstance(value, (float, np.floating)) else value
                            for value in row)


def star_values(star):
    return (star.central_field, star.mass, star.frequency, star.charge, star.mass - star.charge,
            star.radius_99, star.max_compactness, star.outer_radius, star.rms_residual, star.tail_fraction)


STAR_COLUMNS = ("central_field", "adm_mass", "frequency_at_infinity", "charge", "binding_energy",
                "radius_99", "max_2m_over_r", "outer_radius", "max_rms_residual", "relative_tail")


def plot_branches(directory, stars, peak, further_turn, equal_mass):
    stable = [s for s in stars if s.central_field < peak.central_field] + [peak]
    unstable = [peak] + [s for s in stars if peak.central_field < s.central_field < further_turn.central_field]
    further = [further_turn] + [s for s in stars if s.central_field > further_turn.central_field]
    unstable.append(further_turn)
    styles = [(stable, "Before first turning point", "#0D5D73", "-"),
              (unstable, "One unstable radial mode (literature)", "#A33E25", "--"),
              (further, "Further branch (unclassified here)", "#6E7580", ":")]
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.5), layout="constrained")
    for ax, field, label in zip(axes, ("radius_99", "frequency"),
                                (r"99% mass radius $\mu R_{99}$", r"Frequency $\omega/\mu$")):
        for section, legend, color, line in styles:
            ax.plot([getattr(s, field) for s in section], [s.mass for s in section],
                    label=legend, color=color, linestyle=line, linewidth=2)
        ax.scatter(getattr(peak, field), peak.mass, color="#152033", marker="D", s=34, zorder=4,
                   label="First maximum")
        ax.scatter([getattr(s, field) for s in equal_mass], [s.mass for s in equal_mass],
                   s=38, facecolors="white", edgecolors="#363A8A", linewidths=1.5, zorder=4,
                   label="Equal-mass pair")
        ax.set_xlabel(label)
        ax.grid(alpha=0.22)
        ax.spines[["right", "top"]].set_visible(False)
    axes[0].set_ylabel(r"ADM mass $G\mu M$")
    axes[0].set_xscale("log")
    axes[1].legend(loc="lower left", frameon=False, fontsize=8)
    fig.savefig(directory / "boson-star-diagrams.png", dpi=140)
    plt.close(fig)


def branch_controls(directory):
    central_fields = np.r_[np.geomspace(0.0005, 0.036, 20, endpoint=False),
                           np.linspace(0.036, 0.28, 38, endpoint=False), np.linspace(0.28, 0.92, 48)]
    stars = []
    for central_field in central_fields:
        tolerance = 3e-10 if central_field < 0.006 else 8e-9
        stars.append(solve_boson_star(central_field, previous=stars[-1] if stars else None, tolerance=tolerance))

    def solve_at(central_field, **options):
        nearest = min(stars, key=lambda s: abs(s.central_field - central_field))
        return solve_boson_star(central_field, previous=nearest, **options)

    def extremum(bracket, sign=1):
        search = minimize_scalar(lambda x: sign*solve_at(x).mass, method="bounded", bounds=bracket,
                                 options={"xatol": 1e-8})
        if not search.success:
            raise RuntimeError(search.message)
        return solve_at(search.x)

    peak = extremum((0.17, 0.22), sign=-1)
    further_turn = extremum((0.79, 0.86))

    def matching_pair(key, target):
        pairs = []
        for bracket in ((0.09, peak.central_field), (peak.central_field, 0.42)):
            central = brentq(lambda x: getattr(solve_at(x), key) - target, *bracket, xtol=2e-12)
            pairs.append(solve_at(central))
        return pairs

    equal_mass = matching_pair("mass", 0.6)
    equal_charge = matching_pair("charge", 0.62)
    write_table(directory, "boson-star-branch.csv", STAR_COLUMNS + ("radial_classification",),
                ((*star_values(s), "before_first_turn" if s.central_field < peak.central_field
                  else "one_unstable" if s.central_field < further_turn.central_field else "unclassified")
                 for s in stars))
    write_table(directory, "turning-points.csv", ("turn",) + STAR_COLUMNS + (
                "d_mass_d_field", "d_charge_d_field", "d2_mass_d_field2", "linear_scalar_sideband_gap"),
                (turn_row(name, s, solve_at) for name, s in (("first_mass_maximum", peak), ("next_mass_minimum", further_turn))))
    write_table(directory, "matched-equilibria.csv", ("matched_quantity", "side") + STAR_COLUMNS,
                ((quantity, side, *star_values(star))
                 for quantity, group in (("mass", equal_mass), ("charge", equal_charge))
                 for side, star in zip(("before_first_turn", "one_unstable"), group)))

    candidates = (("dilute", stars[0]), ("first_maximum", peak),
                  ("stable_mass_0.6", equal_mass[0]), ("unstable_mass_0.6", equal_mass[1]))
    checks = []
    for label, star in candidates:
        for radius_factor, tail, tolerance in ((1.0, "robin", 8e-9), (1.25, "robin", 3e-10),
                                               (1.5, "dirichlet", 3e-10)):
            checked = solve_at(star.central_field, outer_radius=star.outer_radius*radius_factor,
                               tail=tail, tolerance=tolerance)
            checks.append((label, tail, tolerance, *star_values(checked)))
    write_table(directory, "bvp-refinement.csv", ("case", "tail", "tolerance") + STAR_COLUMNS, checks)

    def sample_profiles():
        for label, star in candidates:
            for r in np.r_[0, np.geomspace(0.025, star.outer_radius, 80)]:
                field, _, ratio, lapse_ratio = star.profile.sol(r)
                yield label, r, field, r*ratio, 2*ratio, star.frequency*np.exp(-lapse_ratio)

    write_table(directory, "equilibrium-profiles.csv", ("case", "radius", "field", "enclosed_mass",
                "compactness", "lapse"), sample_profiles())
    mass_spline = CubicSpline(central_fields, [s.mass for s in stars])
    charge_spline = CubicSpline(central_fields, [s.charge for s in stars])
    write_table(directory, "branch-first-law.csv", ("central_field", "d_mass_d_field", "omega_d_charge_d_field",
                "difference"), ((f, dm, dq, dm-dq) for f, dm, dq in
                ((s.central_field, mass_spline(s.central_field, 1), s.frequency*charge_spline(s.central_field, 1))
                 for s in stars[6:-4])))
    write_table(directory, "dilute-limit.csv", ("central_field", "mass", "radius_99", "mass_times_radius_99",
                "max_2m_over_r", "one_minus_frequency"),
                ((s.central_field, s.mass, s.radius_99, s.mass*s.radius_99, s.max_compactness, 1-s.frequency)
                 for s in stars if s.central_field < 0.015))
    def charge_ledger():
        for parent_field, daughter_field in ((0.09, 0.06), (0.15, 0.09), (0.19, 0.15)):
            parent, daughter = solve_at(parent_field), solve_at(daughter_field)
            lost_charge = parent.charge - daughter.charge
            lost_mass = parent.mass - daughter.mass
            yield parent_field, daughter_field, lost_mass, lost_charge, lost_charge - lost_mass

    write_table(directory, "charged-emission-budget.csv", ("parent_field", "daughter_field", "available_energy",
                "minimum_free_carrier_energy", "energy_deficit"), charge_ledger())
    plot_branches(directory, stars, peak, further_turn, equal_mass)


def turn_row(name, star, solve_at):
    step = 0.0001
    options = dict(outer_radius=star.outer_radius*1.25, tolerance=3e-10)
    low = solve_at(star.central_field - step, **options)
    high = solve_at(star.central_field + step, **options)
    centre = solve_at(star.central_field, **options)
    return (name, *star_values(star), (high.mass-low.mass)/(2*step), (high.charge-low.charge)/(2*step),
            (high.mass + low.mass - 2*centre.mass)/step**2, 1-star.frequency)


def reduced_controls(directory):
    def scaling_rows():
        for mass in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0):
            radius = 1.5*np.sqrt(2*np.pi)/mass
            yield mass, radius, gaussian_energy(radius, mass), 2*mass/radius, mass*radius

    write_table(directory, "newtonian-scaling.csv", ("mass", "gaussian_radius", "minimum_energy",
                "formal_compactness", "mass_times_radius"), scaling_rows())

    coupling, gap = 0.3, 1.0
    rows = []
    for detuning in (-0.2, 0.0, 0.08, coupling**2/gap, 0.1, 0.3, 1.2):
        eigenvalue, decay, weight = boundary_oscillator_mode(detuning, coupling, gap)
        rows.append((detuning, eigenvalue, gap**2-eigenvalue, decay, weight,
                     eigenvalue + coupling**2/decay - detuning))
    write_table(directory, "coupled-mode.csv", ("bare_squared_frequency", "eigenvalue", "distance_to_continuum",
                "tail_decay", "oscillator_norm_fraction", "eigen_equation_residual"), rows)
    write_table(directory, "radiative-flux.csv", ("drive_frequency", "field_gap", "cycle_mean_flux"),
                ((omega, gap, outgoing_field_flux(omega, gap)) for omega in (0.1, 0.8, 0.9999, 1.0, 1.0001, 1.1)))

    inner, outer = width_equilibria()
    summary, traces = [], []
    examples = (("near_minimum", outer*1.05, 0), ("inner_inward", inner*0.97, 0),
                ("inner_outward", inner*1.03, 0), ("outward_unbound", outer, 0.9))
    for label, start, velocity in examples:
        sol = evolve_width(start, velocity)
        time = np.linspace(0, sol.t[-1], 121)
        radius, speed = sol.sol(time)
        total = speed**2/2 + width_energy(radius)
        turn_count = np.count_nonzero(speed[2:]*speed[1:-1] < 0)
        summary.append((label, time[-1], radius.min(), radius.max(), speed[-1], total[0],
                        np.max(abs(total-total[0])), turn_count, sol.status == 1))
        traces.extend((label, t, r, v, e) for t, r, v, e in zip(time, radius, speed, total))
    write_table(directory, "reduced-evolution.csv", ("case", "duration", "min_width", "max_width", "final_speed",
                "initial_energy", "max_energy_error", "sampled_turns", "early_focus_stop"), summary)
    write_table(directory, "width-trajectories.csv", ("case", "time", "width", "speed", "energy"), traces)


def run(directory):
    directory.mkdir(parents=True, exist_ok=True)
    branch_controls(directory)
    reduced_controls(directory)


if __name__ == "__main__":
    run(Path(__file__).resolve().parents[1] / "results" / "phase15")
