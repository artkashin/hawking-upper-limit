"""Reproduce the Phase 12 scalar, BIC, continuum and feedback controls."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from matplotlib import pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

from experiments.geometry_configurations import write_csv
from models.dressed_spectra import (
    ExponentialBand,
    dark_resonance,
    discretized_bare_survival,
    flat_band_defect,
    hartree_branch_bare,
    phase11_bare_survival,
    removable_node_bare,
    removable_node_sample,
)
from models.geometry_configurations import friedrichs_bound_state, friedrichs_continuum_density


def band_scan(output):
    rows = []
    for edge, exponent in [(1, p) for p in (-0.5, 0, 0.5, 1, 2)] + [(0, 0.5)]:
        band = ExponentialBand(edge, 0.16, exponent)
        critical = edge + band.edge_shift()
        for bare in ([critical - 0.02, critical, critical + 0.02]
                     if np.isfinite(critical) else [0.85, 1.5, 2.5]):
            pole = band.below_band_state(bare)
            rows.append((edge, exponent, critical, bare, *(
                pole if pole is not None else (np.nan, 0.0))))
    write_csv(output / "band-thresholds.csv",
              ["edge", "infrared_exponent", "critical_bare", "bare", "pole", "residue"], rows)

    rows = []
    for s in (-0.5, 0.5, 1, 2):
        band = ExponentialBand(1, 0.16, s)
        reference = band.shift(0.13)
        for low, high in ((1e-2, 5), (1e-4, 12), (1e-6, 25), (1e-8, 40)):
            shift = band.shift(0.13, low=low, high=high)
            edge = quad(lambda u: 0.16 * np.exp(s * u - np.exp(u)),
                        np.log(low), np.log(high), epsabs=1e-10)[0]
            no_uv_form_factor = quad(lambda x: x**0.5 / (x + 0.13), 1, high)[0]
            rows.append((s, low, high, shift, abs(reference - shift), edge, no_uv_form_factor))
    write_csv(output / "regulators.csv",
              ["exponent", "infrared", "ultraviolet", "regulated_shift", "shift_error",
               "regulated_edge_shift", "no_uv_cutoff_control"], rows)

    rows = []
    for label, bands, brackets in [
        (1, ((0, 1, 0.15),), ((-1, -1e-8), (1 + 1e-8, 2))),
        (2, ((0, 1, 0.15), (2, 3, 0.15)), ((1 + 1e-8, 2 - 1e-8),)),
    ]:
        for a, b in brackets:
            pole = brentq(lambda energy: flat_band_defect(energy, 0.5, bands), a, b)
            rows.append((label, a, b, pole))
    write_csv(output / "compact-and-multiple-bands.csv",
              ["band_count", "bracket_left", "bracket_right", "pole"], rows)

    mu, gamma = 1.0, 0.4
    critical = mu + gamma**2 * np.sqrt(np.pi)
    rows = []
    for bare in (critical - 0.08, critical, critical + 0.08):
        for x in np.geomspace(1e-6, 12, 72):
            rows.append((bare, x, friedrichs_continuum_density(x, bare, mu, gamma)))
    write_csv(output / "spectral-density.csv", ["bare", "excess_energy", "density"], rows)


def protected_models(output):
    mixes = np.geomspace(1e-4, 0.1, 23)
    widths = [-2 * dark_resonance(1.3, 0.8, 0.4, m).imag for m in mixes]
    rows = [(0.8, m, 0.0, w) for m, w in zip(mixes, widths)]
    rows += [(0.8, 0.0, extra, -2 * dark_resonance(1.3, 0.8, 0.4, 0, extra).imag)
             for extra in (0.0, 0.002, 0.01, 0.04, 0.08)]
    # For exact symmetry the bright and dark energies can each shift.
    rows += [(dark, 0.0, 0.0, -2 * dark_resonance(1.8, dark, 0.4, 0).imag)
             for dark in (0.2, 0.45, 1.2)]
    write_csv(output / "dark-poles.csv",
              ["dark_energy", "mixing", "independent_coupling", "width"], rows)

    node, g = 0.8, 0.4
    norm = quad(lambda x: removable_node_sample(x, node, g)**2, 0, np.inf)[0]
    rows = []
    for variation in (0.0, 1e-4, 0.01, 0.05):
        shifted = node - variation / g
        mismatch = removable_node_bare(shifted, g) - removable_node_bare(node, g)
        rows.append((variation, shifted, mismatch, 1 / (1 + norm) if variation == 0 else np.nan))
    write_csv(output / "removable-node-bic.csv",
              ["coupling_offset", "node", "bare_retuning_required", "initial_bic_residue"], rows)

    band = ExponentialBand(1, 0.16, 2)
    lo = band.shift(band.edge)
    hi = band.edge + band.edge_shift()
    rows = []
    for bare in np.r_[np.linspace(lo + 0.002, hi - 0.002, 32), hi, hi + 0.002]:
        pole = band.below_band_state(bare)
        rows.append((bare, hi, *(pole if pole else (np.nan, 0.0))))
    write_csv(output / "protected-branch.csv",
              ["bare", "critical_bare", "dressed_energy", "residue"], rows)
    return mixes, widths, np.array(rows)


def feedback_scan(output):
    band = ExponentialBand(1, 0.16, 0.5)
    gaps = np.geomspace(2e-6, 1.5, 92)
    strengths = [0.0, 0.08, 0.3]
    scans = [np.array([hartree_branch_bare(band, a, feedback) for a in gaps])
             for feedback in strengths]
    write_csv(output / "hartree-branches.csv",
              ["gap", "bare_feedback_0", "bare_feedback_0.08", "bare_feedback_0.3"],
              zip(gaps, *scans))
    fold = minimize_scalar(lambda loga: -hartree_branch_bare(band, np.exp(loga), strengths[-1]),
                           bounds=(-12, 0), method="bounded")
    peak = -fold.fun
    target = (peak + band.edge + band.edge_shift()) / 2
    roots = [brentq(lambda a: hartree_branch_bare(band, a, strengths[-1]) - target, lower, upper)
             for lower, upper in [(1e-8, np.exp(fold.x)), (np.exp(fold.x), 2)]]
    write_csv(output / "hartree-two-roots.csv", ["bare", "gap", "eigenvalue", "total_energy"],
              [(target, a, band.edge-a,
                band.edge-a + strengths[-1] / (2 * (1 + band.norm_correction(a))**2))
               for a in roots])
    return gaps, strengths, scans


def survival_scan(output):
    band = ExponentialBand(1, 0.16, 0.5)
    times = np.r_[0, np.geomspace(0.1, 700, 70)]
    bare = 1.48
    continuum = phase11_bare_survival(times, bare, 1, 0.4)
    below = phase11_bare_survival(times, 0.9, 1, 0.4, friedrichs_bound_state(0.9, 1, 0.4))
    write_csv(output / "survival-and-drive.csv",
              ["t", "bare_above_survival", "bare_below_survival", "dressed_pole_survival",
               "radiation_no_drive", "radiation_half_transfer", "radiation_full_transfer"],
              [(t, abs(a)**2, abs(b)**2, 1, 0, (1 - abs(a)**2) / 2, 1 - abs(a)**2)
               for t, a, b in zip(times, continuum, below)])
    check_times = np.array([3, 12, 30, 120, 330, 650])
    exact = phase11_bare_survival(check_times, bare, 1, 0.4)
    rows = []
    for bins, cutoff in ((120, 12), (240, 12), (480, 12), (480, 24), (960, 24)):
        approx = discretized_bare_survival(check_times, bare, band, bins, cutoff)
        rows.extend((bins, cutoff, t, abs(u - v), abs(u)**2, abs(v)**2)
                    for t, u, v in zip(check_times, approx, exact))
    write_csv(output / "finite-volume-survival.csv",
              ["bins", "upper_excess_energy", "t", "amplitude_error",
               "finite_survival", "continuum_survival"], rows)
    return times[1:], abs(continuum[1:])**2, abs(below[1:])**2


def run(output):
    output.mkdir(parents=True, exist_ok=True)
    band_scan(output)
    mixes, widths, branch = protected_models(output)
    gaps, strengths, scans = feedback_scan(output)
    times, continuum, below = survival_scan(output)

    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), layout="constrained")
    a, b, c, d = axes.flat
    a.plot(branch[:, 0], branch[:, 2], label="Localized dressed eigenvalue")
    a.axhline(1, linestyle="--", color="#6e6e6e", label="Coupled continuum edge")
    a.axvline(branch[-1, 1], linestyle=":", color="#6e6e6e")
    a.set(xlabel="Bare level energy", ylabel="Dressed energy",
          title="A protected branch inside the global continuum")
    a.legend(fontsize=8)
    b.loglog(mixes, widths, label="Continued dark pole")
    b.loglog(mixes, widths[0] * (mixes / mixes[0])**2, "--", label="Quadratic scaling")
    b.set(xlabel="Bright–dark mixing", ylabel="Resonance width", title="Breaking exact protection")
    b.legend(fontsize=8)
    for feedback, scan in zip(strengths, scans):
        c.semilogx(gaps, scan, label=f"Feedback {feedback:g}")
    c.set(xlabel="Binding gap", ylabel="Bare control energy", title="Nonlinear stationary branches")
    c.legend(fontsize=8)
    d.loglog(times, continuum, label="Bare initial state above edge")
    d.loglog(times, below, label="Bare initial state below edge")
    d.loglog(times, np.ones_like(times), "--", label="Dressed eigenstate")
    d.set(xlabel="Time", ylabel="Survival probability", title="Bare and dressed preparations")
    d.legend(fontsize=8)
    for axis in axes.flat:
        axis.grid(linewidth=0.4, alpha=0.35)
    fig.savefig(output / "dressed-spectra.png", dpi=110)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/phase12"))
    run(parser.parse_args().output)


if __name__ == "__main__":
    main()
