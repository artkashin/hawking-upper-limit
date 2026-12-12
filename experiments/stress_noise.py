"""Reproduce the Phase 23 fluctuation controls and convergence checks."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from models.stress_noise import (SPECTRAL, chiral_corr, conditional_escape, crossing_bounds, far_photons,
                                 first_passage, oscillator_control, screen_variance, slope_laws, sphere_variance)


def experiment():
    out = Path("results/phase23")
    out.mkdir(exist_ok=True, parents=True)
    data = {"one_window": [], "passage": [], "sphere": [], "screen": [], "photons": []}
    fig, grid = plt.subplots(2, 2, layout="constrained", figsize=(11, 7.8))
    for n in (24, 240, 2400, 9600):
        for width in (.5, .75, 1., 1.5):
            data["one_window"].append(dict(N=n, width=width, **slope_laws(n, width)))
    ax = grid[0, 0]
    widths = np.linspace(.35, 1.25, 100)
    for law, label in [("exact", "Exact chiral law"), ("gaussian", "Matched Gaussian"),
                       ("cantelli", "Moment upper bound")]:
        ax.semilogy(widths, [slope_laws(2400, s)[law] for s in widths], label=label)
    ax.set(title="A. Single stress measurement, N = 2400",
           xlabel="Gaussian width σ", ylabel="Probability of exceeding N/48")
    lag = np.linspace(0., 5., 121)
    data["lag"] = dict(lag_over_width=lag.tolist(), sym_corr=chiral_corr(lag, 1.).tolist())
    ax = grid[0, 1]
    ax.plot(lag, data["lag"]["sym_corr"], label="Symmetrized vacuum covariance")
    ax.axhline(0, lw=.5, color="grey")
    ax.set(title="B. Correlated chiral source", xlabel="Lag / σ", ylabel="Normalized covariance")
    ax = grid[1, 0]
    margins = [.01, .05, .2]
    samples = 65536
    for n, width in [(240, 1.), (2400, .5), (2400, .75), (2400, 1.), (9600, .5)]:
        counts, t, paths = first_passage(n, width, margins, samples=samples)
        for margin, hits in zip(margins, counts):
            base = crossing_bounds(n, width, margin)
            fine = crossing_bounds(n, width, margin, order=144, time_order=512)
            data["passage"].append(dict(N=n, width=width, margin=margin, samples=samples,
                                        seed=2301, end=4, steps=[64, 128, 256],
                                        counts=hits.tolist(), bounds=base, refined=fine))
        if n == 2400 and width == .5:
            ax.plot(t, .05-np.expm1(-t), label="Mean")
            for key, label in (("first", "First draw"), ("largest_drop", "Selected crossing")):
                s = .05-paths[key]
                stop = np.argmax(s < 0)+1 if np.any(s < 0) else len(s)
                ax.plot(t[:stop], s[:stop], label=label)
            ax.axhline(0, lw=.6, color="grey")
            ax.set(title="C. Gaussian response, N = 2400, σ = 0.5",
                   xlabel="Elapsed affine-vacuum coordinate", ylabel="Scaled outgoing derivative")
    ax = grid[1, 1]
    sigma = np.linspace(.43, 1., 64)
    bounds = [crossing_bounds(2400, s, .05) for s in sigma]
    ax.fill_between(sigma, [x["lower"] for x in bounds], [x["upper"] for x in bounds],
                    alpha=.35, label="Pointwise to Rice bounds")
    ax.semilogy(sigma, [x["fixed_end"] for x in bounds], ls="--", label="Negative at end")
    ax.set(title="D. Gaussian crossing control, initial margin 0.05",
           xlabel="Gaussian width σ", ylabel="Probability", ylim=(1e-10, 1))
    for ax in grid.flat:
        ax.legend(fontsize=8, loc="best")
    fig.savefig(out/"fluctuations.png", dpi=140)
    plt.close(fig)

    fig, grid = plt.subplots(1, 2, layout="constrained", figsize=(11, 4))
    a = np.geomspace(.0001, 10., 100)
    for w in (.1, 1., 10.):
        v = [screen_variance(h, 1., w) for h in a]
        grid[0].loglog(a, v, label=f"Transverse width {w:g}")
        data["screen"].append(dict(b=1., w=w, a=a.tolist(), variance=v))
    grid[0].set(title="A. Minkowski null component, b = 1",
                xlabel="Width a in the other null direction", ylabel="Variance")
    for radius in np.r_[0., np.geomspace(.1, 32, 54)]:
        var = sphere_variance(radius, 1., 256)
        high = sphere_variance(radius, 1., 384)
        data["sphere"].append(dict(radius=radius, duration=1., variance=var, refined=high,
                                   scaled=radius**2*high/(8*np.pi*SPECTRAL)))
    grid[1].semilogx([p["radius"] for p in data["sphere"][1:]],
                     [p["scaled"] for p in data["sphere"][1:]], label="Full sphere")
    grid[1].axhline(1.6, color="grey", ls="--", label="Large-radius limit")
    grid[1].set(title="B. Angular average at fixed radius",
                xlabel="Radius / sampling time", ylabel="Scaled variance  (R/σ)² J(R/σ)")
    for ax in grid:
        ax.legend(fontsize=8)
    fig.savefig(out/"resolution.png", dpi=140)
    plt.close(fig)

    data["same_covariance"] = [dict(N=240, width=1., margin=.05,
                                     **oscillator_control(240, 1., .05, active=p))
                               for p in (1., .25)]
    table = np.loadtxt("results/phase4/greybody.csv", delimiter=",", skiprows=1)
    for limit, nodes in ((1, 8), (3, 8), (9, 4), (9, 8), (9, 16)):
        data["photons"].append(dict(limit=limit, nodes=nodes, **far_photons(table, limit, nodes)))
    data["conditional_dipole"] = [dict(x=x, transmission=g, returned=b,
                                        chance=conditional_escape(x, g, b))
                                  for x, g in table[:, :2] if .19 <= x <= .61
                                  for b in (0, 1, 10)]
    (out/"checks.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    experiment()
