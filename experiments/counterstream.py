"""Phase 22. Counterpropagation, renormalized focusing and positive-infall controls."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from models.counterstream import (BETA, FITS, Packet, capture_threshold, certificate,
                                  optical_budget, outgoing_history, projection, shell_crossing,
                                  stress, thermal_channels)
from models.photon_greybody import transmission


def experiment():
    out = Path("results/phase22")
    out.mkdir(parents=True, exist_ok=True)
    table = np.loadtxt("results/phase4/greybody.csv", delimiter=",", skiprows=1)
    data = {"packets": [], "multipoles": {}, "fits": {}, "positive_controls": []}
    fig, grid = plt.subplots(2, 2, layout="constrained", figsize=(11, 7.6))
    for ell, center, step, boundary in [(1, .2, .1, 330), (1, .6, .1, 330),
                                        (2, .4, .1, 330), (1, .4, .2, 330),
                                        (1, .4, .1, 410), (1, .4, .1, 330), (1, .4, .05, 330)]:
        packet = Packet(center=center, ell=ell)
        wave = packet.wave(step, boundary)
        t, ret, current = wave["time"], wave["returning"], wave["signed"]
        left, right = np.trapezoid(current, t, axis=0)
        reflected = np.trapezoid(ret, t)
        transmitted, reflected_mono = transmission(center, ell, outer_cycles=60)
        data["packets"].append(dict(ell=ell, center=center, h=step, boundary=boundary,
                                    max_energy_error=wave["energy_error"],
                                    net_inner=left, net_outer=right, returned=reflected,
                                    transmission_prediction=packet.forecast(table),
                                    monochromatic=[transmitted, reflected_mono],
                                    peak_return_time=t[np.argmax(ret)]))
    grid[0, 0].plot(t, current[:, 0], label="Net at q = −20")
    grid[0, 0].plot(t, current[:, 1], label="Net at q = 40")
    grid[0, 0].plot(t, ret, ls="--", label="Inward at q = −20")
    grid[0, 0].axhline(0, color="grey", lw=.65)
    grid[0, 0].set(xlabel="Time / (2M)", ylabel="Current per initial energy",
                   title="A. Dipole test pulse, central 2Mω = 0.4")
    for ell in (1, 2, 3, 5, 9):
        inc, esc = thermal_channels(ell, table)
        data["multipoles"][ell] = dict(reference=inc, escaping=esc, subtracted=inc-esc)
    z = np.linspace(.001, .99999, 500)
    for name, coeff in FITS.items():
        _, _, _, f, q = stress(z, coeff)
        values = {str(r): dict(radial=stress(2/r, coeff)[-1],
                               tangential=projection(2/r, 0., coeff),
                               extra_inward_over_luminosity=-stress(2/r, coeff)[-1]/(4*f),
                               optical_at_mass_100=optical_budget(name, 2/r, 100.))
                  for r in (2.1, 2.5, 3., 4., 8., 20.)}
        data["fits"][name] = dict(certificate=certificate(name), samples=values,
                                  luminosity_coefficient=16*np.pi*BETA*f)
        grid[0, 1].plot(z, q, label=name)
    grid[0, 1].axhline(0, color="grey", lw=.65)
    grid[0, 1].axvline(2/3, ls=":", color="grey")
    grid[0, 1].set(xlabel="2M / R", ylabel="Scaled radial projection Q",
                   title="B. Unruh stress along outgoing rays")
    angles = np.linspace(0, 1, 121)
    for rad in (2.1, 3., 4., 30.):
        grid[1, 0].plot(angles, projection(2/rad, angles, FITS["Maxwell-2018"]),
                        label=f"R/M = {rad:g}")
    grid[1, 0].axhline(0, color="grey", lw=.7)
    grid[1, 0].set(xlabel="Outward direction cosine", ylabel="Scaled null projection",
                   title="C. Revised Maxwell fit")
    for start, fraction, delay, stride in [(72, .01, 0, 1), (72, .01, 0, 2),
                                           (72, .01, 0, 4), (72, .01, 4, 1),
                                           (72, .0001, 0, 1), (72, .1, 0, 1),
                                           (68, .01, 0, 1), (76, .01, 0, 1)]:
        mask = (t >= start) & (t <= 170)
        v, profile = t[mask]-start, ret[mask]
        result = capture_threshold(v, profile, fraction, delay, stride)
        threshold = result["threshold"]
        row = dict(start=start, fraction=fraction, delay=delay, stride=stride,
                   threshold=threshold, linear=result["linear"], upper=result["upper"],
                   window_weight=np.trapezoid(profile, v)/reflected)
        if not data["positive_controls"]:
            row["forward"] = {str(x): outgoing_history(v, profile, fraction, x*threshold)
                              for x in (.9, 1.1)}
            grid[1, 1].plot(v, result["ray"], label="Critical outgoing ray")
            grid[1, 1].plot(v, result["marginal"], ls="--", label="Marginal surface")
            grid[1, 1].set(xlim=(0, 56), xlabel="Advanced time since cut / (2m)",
                           ylabel="R / (2m) − 1", title="D. Positive infall control, I/m = 0.01")
        data["positive_controls"].append(row)
    data["shells"] = {str(r): shell_crossing(8., 1., 1., r) for r in (17., 18., 19., 21.)}
    for ax in grid.flat:
        ax.legend(fontsize=8)
    fig.savefig(out/"counterstream.png", dpi=135)
    plt.close(fig)
    (out/"checks.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    experiment()
