"""Reproduce the external-field channel and curvature comparisons."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

from models.critical_schwinger import (
    constant_logs, curvature_shell, deep_coefficient, flrw_beta, log_mode,
    match_scalar, pulse_mode, scales_si, stationary,
)


def main():
    out = Path("results/phase18")
    out.mkdir(parents=True, exist_ok=True)
    fig, grid = plt.subplots(2, 2, layout="constrained", figsize=(10, 7))
    records = {"scales": scales_si(), "critical": {}, "profiles": {}, "pulses": {},
               "flrw": [], "constant": {}}
    fields = np.geomspace(.04, 5, 120)
    delta = np.geomspace(1e-7, .4, 64)
    with (out/"support.csv").open("w") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["species", "L", "a", "support", "ln_pairs_per_area_time",
                         "ln_vacuum_exponent_per_area_time"])
        for spinor, species in [(True, "Dirac"), (False, "scalar")]:
            logs = np.array([constant_logs(f, spinor) for f in fields])
            grid[0, 0].plot(fields, logs[:, 0]/np.log(10), label=species)
            records["constant"][species] = {str(f): constant_logs(f, spinor)
                                             for f in (.001, .1, 1, 10)}
            for width in (.3, 1., 3.):
                key = f"{species}, L={width:g}"
                values = []
                errors = []
                for a in np.r_[.9, 1., 1+delta]:
                    rate = stationary(a, width, spinor)
                    writer.writerow([species, width, a, rate.open_channel,
                                     rate.log_pairs, rate.log_vacuum_decay])
                    if rate.open_channel:
                        values.append(rate.log_pairs)
                        errors.append(abs(rate.log_pairs - stationary(a, width, spinor, 80).log_pairs))
                coef = deep_coefficient(width, spinor)
                records["critical"][key] = {
                    "slope_first_12": np.polyfit(np.log(delta[:12]), values[:12], 1)[0],
                    "coefficient": coef, "measured_over_predicted_at_first":
                    np.exp(values[0])/(coef*delta[0]**3), "max_log_difference_40_80": max(errors)}
                grid[0, 1].loglog(delta, np.exp(values), label=key)
    for profile in ("sauter", "linear", "smooth"):
        records["profiles"][profile] = {
            str(w): match_scalar(1.5, 1, w, .1, profile) for w in (0., .2, .5)}
        omega = np.linspace(-.55, .55, 81)
        grid[1, 0].plot(omega, [match_scalar(1.5, 1, w, .1, profile) for w in omega],
                        label=profile)
    records["sauter_exact_midpoint"] = np.exp(log_mode(np.sqrt(1.24), np.sqrt(1.24), 1.5, 1, False))
    for label, pulses in {"slow": [(.15, 6.)], "fast": [(.03, .4)],
                          "combined": [(.15, 6.), (.03, .4)]}.items():
        records["pulses"][label] = [pulse_mode(pulses, tolerance) for tolerance in (1e-10, 1e-12)]
    for mass in (0., 1.):
        for change in (0., 1.):
            for k in (.4, 1.):
                exact, numerical = flrw_beta(k, mass, change, .6)
                records["flrw"].append(dict(k=k, mass=mass, change=change, exact=exact,
                                            numerical=numerical))
    r = np.linspace(2, 9, 300)
    grid[1, 1].plot(r, curvature_shell(r)*1e3, color="tab:purple", label="Escape ansatz")
    records["curvature_proposal_GM1"] = {
        "vacuum_exponent": quad(lambda x: 1/(30*x**4), 2, np.inf)[0],
        "count_proxy": quad(curvature_shell, 2, np.inf, epsabs=1e-14)[0],
        "peak_radius": minimize_scalar(lambda x: -curvature_shell(x), bounds=(2, 8),
                                       method="bounded").x}
    grid[0, 0].set(xscale="log", xlabel="|eE| / m²", ylabel="log₁₀(mean rate / m⁴)",
                   title="Uniform field, positive for E ≠ 0")
    grid[0, 1].set(xlabel="Excess half drop a − 1", ylabel="Pair rate / m³",
                   title="Stationary Sauter threshold")
    grid[1, 0].set(xlabel="Conserved energy / m", ylabel="Mean scalar occupation",
                   title="Fixed drop, different spatial profiles")
    grid[1, 1].set(xlabel="r / GM", ylabel="Proposed shell count × 10³ (GM)²",
                   title="Schwarzschild escape prescription")
    for ax in grid.flat:
        ax.legend(fontsize=8)
    fig.savefig(out/"thresholds.png", dpi=125)
    plt.close(fig)
    (out/"checks.json").write_text(json.dumps(records, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
