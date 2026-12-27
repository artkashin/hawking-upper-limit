"""Reproduce the Phase 27 calculations from the repository root."""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from models.quantum_birkhoff import (
    GAP, H, K, brute_tensor, factorized, four_amplitudes, four_width,
    ladder, lens_shape, pair_bridge, phase_distance, projected_channel,
    ray_integral, relational_clock, response_span, response_word, scalar_defect, simplex,
    tensor_norm, width_bounds)

OUT = Path("results/phase27")


def table(name, header, rows):
    with (OUT/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    OUT.mkdir(exist_ok=True, parents=True)
    stats = {}
    rows = []
    for impact in (1.01, 1.1, 1.5, 2., 3., 5., 10., 20., 50., 100., 200.):
        a, b = [lens_shape(lam, impact) for lam in (4, 8)]
        errors = [abs(ray_integral(lam, impact)-v) for lam, v in [(4, a), (8, b)]]
        rows.append([impact, a, b, (a-b)/impact**3, max(errors)])
    table("lensing", "b_over_R F4 F8 scaled_deflection_difference abs_ray_error", rows)
    stats["ray_max_abs"] = max(row[-1] for row in rows)
    stats["far_field_slope"] = np.polyfit(np.log(np.array(rows)[-4:, 0]),
                                         np.log(np.array(rows)[-4:, 3]), 1)[0]
    rows = []
    for n in range(2, 21, 2):
        e, q = ladder(n)
        depth, rank = response_span(e, q)
        # One explicit product with identical components at equal times.
        w = response_word(e, q, [0]*n, np.zeros(n))
        rows.append([n, len(e), depth, rank, abs(w[0, 1])])
    table("hierarchy", "edges dimension first_failure pivots_at_stop offdiagonal_witness", rows)
    stats["factorized"] = response_span(*factorized())
    stats["doublet_gap"] = GAP
    e, q = ladder(4)
    table("response", "insertions diagonal_upper diagonal_lower offdiagonal scalar_defect",
          ([n, v[0, 0].real, v[1, 1].real, abs(v[0, 1]), scalar_defect(v)]
           for n in range(1, 7)
           for v in [response_word(e, q, [0]*n, np.zeros(n))]))
    rows = []
    for gap in (.01, .1, GAP, 1.4):
        low, high = width_bounds(gap)
        ref = four_width(gap, order=24)
        for order in (2, 4, 6, 8, 12, 16, 20, 24):
            value = four_width(gap, order=order)
            rows.append([gap, order, low, value, high, abs(value/ref-1)])
    table("quadrature", "gap order analytic_lower width analytic_upper rel_to_24", rows)
    # Independent check at each node, retaining all 625 tensor components.
    shares, _ = simplex(4)
    checks = [abs(brute_tensor(GAP*y)/tensor_norm(four_amplitudes(GAP*y))-1)
              for y in shares]
    stats["tensor_max_relative"] = max(checks)
    stats["four_width"] = four_width()
    stats["width_bounds"] = list(width_bounds())
    stats["parameters"] = dict(upper_offset=H, middle_offset=K)
    stats["unit_bridge"] = pair_bridge()
    stats["bridge_crossover_per_coupling"] = np.sqrt(four_width()/pair_bridge())
    gaps = np.geomspace(.001, 1.4, 58)
    sweep = np.array([[x, four_width(x, order=16), *width_bounds(x), pair_bridge(x)]
                      for x in gaps])
    table("widths", "gap width lower upper two_unit_bridge", sweep)
    stats["small_gap_slope"] = np.polyfit(np.log(gaps[:10]), np.log(sweep[:10, 1]), 1)[0]
    rows = []
    for p in (0., 1e-8, .0001, .01, .1, .25, .5, .99, 1.):
        for v in (0., .5, 1.):
            a, b = projected_channel(p), projected_channel(p, np.pi)
            energy_distance = np.sum(abs(np.diag(a-b)))/2
            distance = phase_distance(p, v)
            rows.append([p, v, p/2, energy_distance, distance, (1+distance)/2])
    table("readout", "conditional_p visibility packet_probability number_distance full_distance success", rows)
    table("clock", "angle sign clock_probability conditional_compact",
          ([a, s, *relational_clock(a, s)] for a in np.linspace(0, 2*np.pi, 17)
           for s in (1, -1)))
    (OUT/"checks.json").write_text(json.dumps(stats, indent=2)+"\n")
    plot(sweep)


def plot(sweep):
    teal, blue, red, ink = "#00715d", "#215893", "#b74721", "#183149"
    fig = plt.figure(figsize=(12.2, 7.6), layout="constrained")
    gs = fig.add_gridspec(2, 2)
    a = fig.add_subplot(gs[0, :])
    a.axis("off")
    a.set(xlim=(-.55, 4.55), ylim=(-.68, 1.4))
    a.set_title("First allowed transition in the model with four tidal interactions",
                fontsize=15, color=ink, pad=4)
    labels = ["Upper level", "Virtual spin 2", "Virtual scalar", "Virtual spin 2", "Lower level"]
    for i, label in enumerate(labels):
        color = teal if i in (0, 4) else blue
        y = .37
        a.text(i, y, "J = 0" if i % 2 == 0 else "J = 2", ha="center", va="center",
               color="white", fontsize=12, bbox=dict(boxstyle="round,pad=.65", fc=color, ec="none"))
        a.text(i, -.09, label, ha="center", color=ink, fontsize=11)
        if i < 4:
            a.annotate("", (i+.81, y), (i+.19, y),
                       arrowprops=dict(arrowstyle="->", color=red, lw=2))
            a.text(i+.5, y+.17, "Q", color=red, ha="center", weight="bold")
    a.text(2, 1.02, "One virtual path  •  24 orders of emission  •  All final energies summed",
           color="#405670", ha="center", fontsize=11)
    a.text(2, -.47, "Arrows show insertions in one amplitude. Intermediate states cannot be populated on shell.",
           color="#405670", ha="center", fontsize=10)
    b, c = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    for ax in (b, c):
        ax.spines[['right', 'top']].set_visible(False)
        ax.grid(alpha=.2)
        ax.set_axisbelow(True)
    b.loglog(sweep[:, 0], sweep[:, 1], color=blue, lw=2.3)
    b.set(xlabel="Level separation (model units)", ylabel="Reduced four-graviton width",
          title="A small gap suppresses emission")
    b.text(.06, .83, "Small-gap slope ≈ 23", transform=b.transAxes, color=blue)
    p = np.linspace(0, 1, 501)
    for visibility, label, color in [(1., "Phase reference", teal), (.5, "Half visibility", blue),
                                      (0., "Counts only", red)]:
        c.plot(p, .5*(1+visibility*np.sqrt(p)), color=color, label=label, lw=2.2)
    c.set(xlim=(0, 1), ylim=(.47, 1.02), title="Can an observer tell the two phases apart?",
          xlabel="Emission probability given the upper level", ylabel="Best success probability")
    c.legend(frameon=False, loc="upper left", fontsize=9)
    fig.savefig(OUT/"birkhoff.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
