"""Reproduce the Phase 26 benchmarks."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigvals
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from models.cyclic_interference import (
    B, G, V, T, chain, cross_level, doublet_pair, evolve, fixed_residual,
    invariant_dim, leading_width, lindblad, local, oscillation, pulse_floor,
    resonance, small_separation, spatial_residual, spectral_residual, tidal_vector)
from models.graviton_threshold import grid

OUT = Path("results/phase26")


def table(name, header, rows):
    with (OUT/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    OUT.mkdir(exist_ok=True, parents=True)
    stats = {}
    links = [[0., 0., V]]
    stats["invariant_dimensions"] = {
        "identical": invariant_dim(local(), links),
        "shift_both_paths": invariant_dim(local(detuning=.3), links),
        "split_paths": invariant_dim(local(.01), links),
        "new_exit": invariant_dim(local(), links+[[0, .01, 0]])}
    stats["outside_band_norm_bound"] = max(np.linalg.norm(local(e), 2)
                                            for e in (-.1, .1))+V**2
    rows = []
    for eps in (0., .001, .01, .05, .1):
        for bright in (0., .1) if eps == 0 else (0.,):
            t, p, lead, energy = chain(eps, 192, 8*T, 641, bright)
            _, big, far, _ = chain(eps, 384, 8*T, 641, bright)
            rows.append([eps, bright, lead[-1], max(abs(p.sum(axis=1)+lead-1)),
                         np.ptp(energy), np.max(abs(p-big)), max(abs(lead-far))])
            if eps == bright == 0:
                stats["closed_conversion_error"] = max(abs(p[:, 1]-np.sin(G*t)**2))
    table("lead", "split_half bright_seed lead_at_8T norm_error energy_span local_change lead_change", rows)
    eta = np.geomspace(1e-6, .1, 21)
    widths = np.array([[e, *[-2*resonance(e, s).imag for s in (-1, 1)]] for e in eta])
    stats["pole_slopes"] = np.polyfit(np.log(eta[:10]), np.log(widths[:10, 1:]), 1)[0].tolist()
    stats["width_coefficients"] = [leading_width(s) for s in (-1, 1)]
    table("resonance", "split_half lower_width upper_width", widths)
    table("contrast", "detuning gap contrast pair_projector_squared",
          ([d, *oscillation(d)] for d in (0., .01, .1, .35, .7, 1.4)))
    series = {}
    rows = []
    for name, args in [('protected', {}), ('split', dict(error=.01)),
                       ('phase_flips', dict(kappa=.001)), ('resolved', dict(direct=.0001))]:
        generator = lindblad(**args)
        series[name] = np.array([evolve(generator, x*T) for x in np.linspace(0, 2, 201)])
        for cycles in (1, 10, 100, 1000, 10000):
            rows.append([name, cycles, *evolve(generator, cycles*T),
                         -max(eigvals(generator[:9, :9]).real)])
    table("survival", "model cycles compact dark_pair bright_pair escaped asymptotic_exponent", rows)
    stats["max_probability_error"] = max(abs(sum(row[2:6])-1) for row in rows)
    x = tidal_vector()
    fine = tidal_vector(order=96)
    stats["reference_C"] = x[1]@x[1]
    stats["spatial_coefficient"] = small_separation(x)
    spatial = np.geomspace(1.e-6, 20., 60)
    values = np.array([[d, spatial_residual(d, x), spatial_residual(d, fine, 160)]
                       for d in spatial])
    stats["spatial_max_change"] = max(abs(values[:, 1]-values[:, 2]))
    table("spatial", "gap_times_distance antisymmetric_64x96 antisymmetric_96x160", values)
    rows = []
    xv = tidal_vector(solver=grid)
    for s in (0., 1e-6, 1e-5, .0001, .001, .01, .05, .1):
        a = tidal_vector(s)[1]
        rows.append([s, spectral_residual(x[1], a), spectral_residual(xv[1], tidal_vector(s, solver=grid)[1]),
                     spectral_residual(fine[1], tidal_vector(s, 96)[1])])
    table("virtual", "relative_shift min_width min_width_grid min_width_96", rows)
    table("records", "overlap phase fixed_width optimal_width",
          ([r, ph, fixed_residual(ph, r), 1-r] for r in (1., .999, .9, .5, 0.)
           for ph in (0., .001, .1, 1.)))
    table("delay", "mean_times_delay shape leakage_after_optimal_phase",
          ([s, k, pulse_floor(s, k)] for k in (2, 8, 32, 128)
           for s in (0., .01, .1, 1., 2*np.pi, 4*np.pi)))
    probe = []
    for e in (0., 1e-5, .0001, .001, .01, .1, .5):
        for kind in ("offset", "vertex"):
            hd, qd = (1+e, 1.) if kind == "offset" else (1., 1+e)
            probe.append([kind, e, doublet_pair(1., hd, qd=qd),
                          doublet_pair(1., hd, qd=qd, order=96)])
    table("doublet", "change mismatch width_64 width_96", probe)
    stats["pair_only_doublet_width"] = doublet_pair(1., 1., qc=0.)
    stats["projector_matrix_squared"] = cross_level(0., G, 0., 1.)
    (OUT/"checks.json").write_text(json.dumps(stats, indent=2)+"\n")
    plot(series, widths, values)


def plot(series, widths, spatial):
    teal, blue, red = "#067966", "#28599c", "#b74721"
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 7.7), layout="constrained")
    a, b, c, d = axes.flat
    for ax in axes.flat:
        ax.spines[['right', 'top']].set_visible(False)
        ax.grid(alpha=.16)
        ax.set_axisbelow(True)
    t = np.linspace(0, 2, 201)
    a.plot(t, series['protected'][:, 0], label="Compact", color=blue)
    a.plot(t, series['protected'][:, 1], label="Two components", color=teal)
    a.plot(t, series['protected'][:, 3], '--', label="Escaped", color=red)
    a.set(xlim=(0, 2), ylim=(-.04, 1.2), xlabel="Periods", ylabel="Probability",
          title="Protected cycle in the symmetric model")
    a.legend(frameon=False, loc='upper center', ncol=3, fontsize=9)
    for i, label, col in [(1, "Lower", teal), (2, "Upper", blue)]:
        b.loglog(widths[:, 0], widths[:, i], label=label, color=col)
    b.set(xlabel="Half of the path energy splitting", ylabel="Resonance width",
          title="Two embedded levels become resonances")
    b.legend(frameon=False)
    n = np.geomspace(1, 10000, 110)
    for kw, label, col in [({'error':.01}, "Splitting", blue),
                           ({'kappa':.001}, "Phase flips", red),
                           ({'direct':.0001}, "Extra exit", teal)]:
        gen = lindblad(**kw)
        c.semilogx(n, [evolve(gen, x*T)[3] for x in n], color=col, label=label)
    c.set(xlabel="Elapsed periods", ylabel="Escape probability", ylim=(-.03, 1.04),
          title="Loss accumulates in the Markov model")
    c.legend(frameon=False, loc="upper left")
    d.loglog(spatial[:, 0], spatial[:, 1], color=blue, label="Angular average")
    d.loglog(spatial[:, 0], small_separation(tidal_vector())*spatial[:, 0]**2,
             '--', color=red, label="Small separation")
    d.set(xlabel="Separation × released energy  (ℏ = c = 1)", ylabel="Width / single path",
          title="Two-graviton waves resolve distinct paths", ylim=(2e-14, 3.))
    d.legend(frameon=False)
    fig.savefig(OUT/"interference.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
