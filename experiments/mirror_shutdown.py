"""Reproduce Phase 24. Run from repository root."""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from models.mirror_shutdown import (K, vacuum, integrate_vacuum, transparent,
                                    formal_pole, induced, internal)
from models.micro_waves import spin2, scales, RING
from models.semiclassical import M_PLANCK

OUT = Path("results/phase24")


def table(name, header, rows):
    with (OUT/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    OUT.mkdir(exist_ok=True, parents=True)
    stats = {}
    rows = []
    for m in np.logspace(-3, 3, 13):
        for b in (.01, .1, .5, .99):
            q = K/m
            t, (w, a, e, u, v) = integrate_vacuum(m, -b/q)
            W, acc, f, dressed = vacuum(m, -b/q, t)
            rows.append([m, b, q, q*a[-1], f[-1]*q*q/K, e[-1]/m,
                         np.max(abs(w/W-1)), np.max(q*abs(a-acc)),
                         np.max(abs((e+dressed)/m-(1-b)))])
    table("vacuum", "m b q final_qa final_scaled_flux E_over_m rel_w err_qa err_balance", rows)
    stats["vacuum_max_errors_w_qa_balance"] = np.max(np.array(rows)[:, -3:], axis=0).tolist()
    rows = []
    # Keep the preparation fixed in physical units across masses.
    for m in np.logspace(-3, 3, 13):
        q = K/m
        for a0 in (-.01, -.005):
            t, (w, a, e, u, v) = integrate_vacuum(m, a0, 24)
            b = -a0*q
            rows.append([m, a0, b, q*a[-1], e[-1]/m, (1-b)/2,
                         q*np.log(999*(1-b)/b)])
    table("fixed", "m a0 b final_qa E_over_m limit_over_m tau_to_99_9pct", rows)
    # Exact two-sided mode growth, measured in the same proper time as above.
    table("symmetric", "m e_fold_time amplification_at_tau_12q",
          ([m, 2*K/m, np.exp(6.)] for m in np.logspace(-3, 3, 13)))
    rows = []
    for omega in (.25, 1., 4.):
        for ratio in (.1, .5, .9, .99, 1., 1.01, 2., 10., 100., 1000., 10000.):
            m = ratio*induced(omega)
            rows.append([omega, m, ratio, 3*omega/m, formal_pole(m, omega)])
    table("poles", "Omega m m_over_mu recoil_parameter formal_positive_pole", rows)
    rows = []
    for m in (300., 1000., 3000.):
        for n in (16, 32, 64):
            d = transparent(m, 1., n)
            rows.append([m, n, d['v'][-1], d['loss'][-1], d['loss'][-1]-d['loss'][200],
                         d['power'][-1]/d['power'][200], d['a'][200], d['a'][-1],
                         max(abs(d['stored']+d['loss']-d['work']))/d['work'][-1]])
            if m == 300 and n == 64:
                pulse = d
    table("pulse", "m nodes v_final loss loss_after_release power_ratio a_release a_end rel_balance", rows)
    stats["pulse_max_relative_balance_error"] = max(row[-1] for row in rows)
    stats["pulse_loss_32_vs_64_relative"] = max(abs(rows[i][3]/rows[i+1][3]-1)
                                                  for i in (1, 4, 7))
    table("conversion", "width_rad width_frag time parent internal escaped_rad escaped_frag",
          ([a, b, t, *internal(t, radiation=a, fragments=b)]
           for a, b in [(0., 0.), (.001, 0.), (0., .001), (.001, .001)]
           for t in (np.pi/2, np.pi, 10*np.pi, 1000*np.pi)))
    table("waves", "kg M_over_mP radius_m Hz wavelength_m quantum_over_Mc2",
          ([m, m/M_PLANCK, *scales(m)] for m in (1e9, 1., .001, 1e-6, 100*M_PLANCK,
                                                   10*M_PLANCK, M_PLANCK)))
    rows = []
    for x in (.001, .002, .005, .01, .02, .05, .1, .2, .4, .6, 2*RING, .9, 1., 1.2):
        coarse = spin2(x)[0]
        t, r = spin2(x, 480., 2e-11)
        rows.append([x, 2*np.pi/x, t, t/x**6, abs(t+r-1), abs(coarse/t-1)])
    table("barrier", "x lambda_over_rs T T_over_x6 abs_unitarity rel_change", rows)
    stats["barrier_max_change"] = max(row[-1] for row in rows)
    stats["low_x_log_slope"] = np.log2(rows[1][2]/rows[0][2])
    (OUT/"checks.json").write_text(json.dumps(stats, indent=2)+"\n")
    plot(pulse, np.array(rows))


def plot(d, barrier):
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.6), layout="constrained")
    teal, blue, red = "#067966", "#28599c", "#b74721"
    for a in ax.flat:
        a.spines[['right', 'top']].set_visible(False)
        a.grid(alpha=.18)
        a.set_axisbelow(True)
    a, b, c, e = ax.flat
    t = np.linspace(0, 12, 300)
    w, acc, f, _ = vacuum(K, -.1, t)
    a.plot(t, -acc, label="Acceleration magnitude × q", color=blue)
    a.plot(t, f/f.max(), label="Right flux / peak", color=teal)
    a.set(title="One side • acceleration persists", xlabel="Proper time / q")
    a.legend(frameon=False)
    b.semilogy(d['t'], d['power']/max(d['power']), color=teal)
    b.axvspan(0, 4, color=blue, alpha=.12, label="Drive on")
    b.set(title="Transparent mirror • relaxation", xlabel="Time × Ω",
          ylabel="Dissipation rate / peak")
    b.legend(frameon=False)
    t = np.linspace(0, 5, 401)
    for width, color in [(0, blue), (.1, red)]:
        p = np.array([internal(x*np.pi, radiation=width) for x in t])
        c.plot(t, p[:, 0], label=f"Parent, width {width:g}", color=color)
        if width:
            c.plot(t, p[:, 2], '--', label="Escaped", color=red)
    c.set(title="Two internal states • illustrative", xlabel="Time / return period",
          ylabel="Probability")
    c.legend(frameon=False, loc='upper left', ncol=3, fontsize=8)
    c.set_ylim(-.03, 1.23)
    e.loglog(barrier[:, 1], barrier[:, 2], 'o-', color=blue, ms=4)
    e.axvline(np.pi/RING, linestyle='--', color=red, label="Ringdown scale")
    e.set(title="4D quadrupole • exterior scattering", xlabel="Wavelength / Schwarzschild radius",
          ylabel="Transmission")
    e.legend(frameon=False)
    fig.savefig(OUT/"shutdown.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
