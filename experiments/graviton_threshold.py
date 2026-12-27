"""Reproduce Phase 25. See research/69-graviton-threshold.md."""
import csv
import json
from functools import partial
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from models.graviton_threshold import (
    DELTA, ENDPOINT, kerr_control, charged_shape, dressed_channels, return_control, coefficient, contact_width, cut_fraction, cycle,
    endpoint_exact, even_witness, grid, mass_scan, mixing, radial_sum,
    rigorous_coefficient, spectrum, sturm)

OUT = Path("results/phase25")


def table(name, header, rows):
    with (OUT/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    OUT.mkdir(exist_ok=True, parents=True)
    ref = coefficient(solver=partial(sturm, order=48), order=64)
    stats = dict(endpoint_exact_over_sqrt2=str(endpoint_exact()),
                 endpoint_numeric=radial_sum(0.),
                 endpoint_residual=abs(radial_sum(0.)-ENDPOINT),
                 ref=ref, lower_bound=rigorous_coefficient())
    convergence = []
    for n in (4, 6, 10, 16, 24, 32):
        v = coefficient(solver=partial(sturm, order=n))
        convergence.append(["sturm", n, 40, "", v, abs(v/ref-1)])
    for n in (8, 12, 16, 24, 32):
        v = coefficient(order=n)
        convergence.append(["frequency", 32, n, "", v, abs(v/ref-1)])
    for radius in (40., 80., 120.):
        for h in (.1, .05, .025, .0125):
            v = coefficient(solver=partial(grid, step=h, radius=radius))
            convergence.append(["grid", h, 40, radius, v, abs(v/ref-1)])
    stats["richardson_grid_rel"] = abs((4*convergence[-1][-2]-convergence[-2][-2])/(3*ref)-1)
    table("convergence", "method basis_or_step frequency_nodes radius C rel", convergence)

    d = .004
    rows = []
    for g in (0., 1e-6, 1e-5, .0001, .0005, .001, .002, .004, .008):
        s, p = mixing(d, g)
        period = 2*np.pi/np.hypot(d, 2*g)
        peak, returned = cycle(d, g, np.array([.5, 1.])*period)
        C = coefficient(s, p)
        check = coefficient(s, p, partial(grid, step=.025))
        bound = rigorous_coefficient(s, p, window=.003)
        rows.append([d, g, s, p, period, peak, returned, C, check, bound])
    table("mixing", "detuning g shift weight period peak_pair end_pair C grid_C positive_bound", rows)
    stats["mixing_max_grid_rel"] = max(abs(row[8]/row[7]-1) for row in rows[1:])
    stats["mixed_reference"] = rows[5][7]
    channels = dressed_channels(d, .001)
    stats["dressed_channels"] = channels.tolist()
    stats["dressed_40_vs_64_rel"] = np.max(abs(channels/dressed_channels(d, .001, 64)-1))
    table("return", "M periods escape internal_given_no_jump",
          ([m, n, *return_control(m, d, .001, channels, n)]
           for m in (.5, .25, .1, .01) for n in (1, 1000, 10**20, 10**30, 10**40)))
    s, p = mixing(d, .001)
    freq = np.linspace(0, DELTA, 161)
    spec = np.array([[x/DELTA, radial_sum(x), spectrum(x), spectrum(x, s, p)]
                     for x in freq])
    table("spectrum", "energy_fraction radial_sum pure mixed", spec)

    masses = np.geomspace(.0001, .5, 61)
    mass_rows = np.array([[m, *mass_scan(m, ref), mass_scan(m, rows[5][7])[-1]]
                          for m in masses])
    table("bound", "M_planck alpha a_planck E0 gap width mixed_width", mass_rows)
    stats["mass_slope"] = np.polyfit(np.log(masses), np.log(mass_rows[:, 5]), 1)[0]
    e = np.geomspace(1e-6, 1e-2, 17)
    ph, gr = [np.array([charged_shape(z, power) for z in e]) for power in (3, 5)]
    table("charged", "excess_over_break photon_integral spin2_integral shape_ratio",
          zip(e, ph, gr, gr/ph))
    stats["charged_slopes"] = [np.polyfit(np.log(e), np.log(vals), 1)[0]
                               for vals in (ph, gr, gr/ph)]
    table("angular", "M max_single_energy_if_kerr pair_energy_each_for_m_over_M_0p9",
          ([m, kerr_control(m), .05*m] for m in (.01, .1, .5, 1., 1.5, 1.56, 1.57, 2., 10., 100.)))
    table("contact", "M fraction width_unit_coupling",
          ([m, f, contact_width(m, f)] for m in (.001, .01, .1, 1.)
           for f in (1e-8, 1e-6, .0001, .01, .1, .5, .9)))
    table("cutoff", "floor_over_gap retained_fraction",
          ([b, cut_fraction(b*.1, .1)] for b in (0., .1, .3, .45, .48, .49, .499, .5, .6)))
    rows = []
    for n in (2, 4, 6, 8, 16, 32, 64, 128, 256, 512, 1024):
        k = even_witness(1., .1, n)
        rows.append([n, k[0, 0], np.linalg.norm(np.sum(k[:, 1:], axis=0)),
                     abs(np.sum(k[:, 0])-.1), max(abs(k[:, 0]**2-np.sum(k[:, 1:]**2, axis=1)))])
    table("multiplicity", "N energy_each momentum_residual energy_residual shell_residual", rows)
    stats["max_momentum_residual"] = max(r[2] for r in rows)
    (OUT/"checks.json").write_text(json.dumps(stats, indent=2)+"\n")
    plot(spec, mass_rows, d)


def plot(spec, masses, d):
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.45), layout="constrained")
    teal, blue, red = "#067966", "#28599c", "#b74721"
    for ax in axes:
        ax.spines[['right', 'top']].set_visible(False)
        ax.grid(alpha=.18)
        ax.set_axisbelow(True)
    a, b, c = axes
    a.plot(spec[:, 0], spec[:, 2]/max(spec[:, 2]), color=blue, lw=2.3)
    a.set(title="Energy shared by two gravitons", xlabel="First graviton energy / release",
          ylabel="Spectrum / peak", xlim=(0, 1), ylim=(0, 1.06))
    for j, color, label in [(5, blue, "Bound pair"), (6, teal, "Mixed states")]:
        b.loglog(masses[:, 0], masses[:, j], color=color, label=label, lw=2)
    b.set(title="Suppression at small mass", xlabel="Constituent mass sum / Planck mass",
          ylabel="Pair width (Planck units)")
    b.legend(loc="upper left", frameon=False)
    t = np.linspace(0, 2, 401)
    for g, color in [(.001, teal), (.004, red)]:
        period = 2*np.pi/np.hypot(d, 2*g)
        c.plot(t, cycle(d, g, t*period), color=color, label=f"g = {g:g}", lw=2)
    c.set(title="Return with radiation disabled", xlabel="Time / return period",
          ylabel="Two-body probability", xlim=(0, 2), ylim=(0, 1.05))
    c.legend(loc="upper right", ncol=2, frameon=False)
    fig.suptitle("Phase 25    |    Weak binding without a horizon", fontsize=15, color="#183149")
    fig.savefig(OUT/"pairs.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
