"""Phase 21. Crossing estimates, post-collapse rays, fluxes and non-retrapping."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

from models.evaporating_rays import Collapse, crossing, greybody_table, radiating_exterior
from models.photon_budget import POWER_COEFF
from models.backreaction import expansions
from models.recollapse import dust_shell


def diagnostics(c):
    end = c.end
    left = np.log(c.shocks[-1][0]/c.a)+.01
    right = end-.5
    u = np.linspace(left, right, 201)
    field = c.tube(u, c.a)
    f, b = c.radiation(u)
    energy = quad(lambda t: c.radiation(t)[0], -np.inf, right, epsabs=1e-11)[0]
    B = np.geomspace(1.05*c.a, 64*c.a, 501)
    rays = c.tube(u[:, None], B)
    check = c.geometry(B*np.exp(u[:, None]), -c.momentum-np.exp(-u[:, None]))
    errors = {}
    for n in (32, 64, 128, 256):
        t = np.linspace(left, right, n+1)
        ref = c.tube(t, c.a)
        rk = c.advance_tube(t, c.a)
        errors[str(n)] = dict(area=max(abs(rk[:, 0]-ref["area"])),
                              bondi=max(abs(rk[:, 2]-ref["bondi"])),
                              radial=max(abs(c.evolve(t, 2*c.a, 64*c.a, n)
                                             -c.tube(t, 64*c.a)["area"])))
    return dict(shocks=c.shocks, a=c.a, M=c.mass, P=c.momentum, end=end,
                cuts=[left, right], horizon_area=[field["area"][0], field["area"][-1]],
                min_exterior_plus=np.min(rays["plus"]), max_exterior_minus=np.max(rays["minus"]),
                max_area_coordinate_error=np.max(abs(check-rays["area"])),
                min_flux=min(f), balance_error=abs(b[-1]+energy-c.mass),
                outer_local_flux_errors={str(i): max(abs(c.tube(u, c.a*i)["local"]-f))
                                         for i in (100, 1000, 10000)},
                convergence=errors)


def main():
    out = Path("results/phase21")
    out.mkdir(exist_ok=True, parents=True)
    grey = greybody_table()
    critical = np.sqrt(2*POWER_COEFF)
    photon = np.sqrt(crossing(1., grey)["radiation"]["schwarzschild"])
    examples = [Collapse(((1., m),)) for m in (8., 12., 20.)]
    examples += [Collapse(((1., 8.), (1.5, 4.))), Collapse(((1., 120.),), 10.)]
    record = dict(reference_root=critical, greybody_root=photon,
                  ideal_copies={str(n): critical*np.sqrt(n) for n in (1, 2, 10, 100)},
                  crossing={str(x): crossing(x, grey) for x in [critical, .1, 1., 10., 100.]},
                  collapse=[diagnostics(c) for c in examples],
                  controls=dict(dust_velocity_and_turn=dust_shell(1, 1.15, 3),
                                null={k: list(map(float, expansions(2/3, k)))
                                      for k in ("outgoing", "ingoing")}))
    fig, grid = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    x = np.geomspace(.003, 30, 151)
    budget = [crossing(m, grey)["radiation"] for m in x]
    for key in budget[0]:
        grid[0, 0].loglog(x, [row[key] for row in budget], label=key.replace("_", " "))
    grid[0, 0].axhline(1, color="k", ls=":")
    grid[0, 0].axvspan(.003, 1, color="gray", alpha=.13)
    grid[0, 0].set(title="4D formal estimates, shaded M ≤ Planck mass",
                   xlabel="M / Planck mass", ylabel="Energy fraction per crossing")
    c = examples[1]
    u = np.linspace(.05, c.end-.05, 401)
    for offset in (1., 4., 64., 10000.):
        data = c.tube(u, offset)
        grid[0, 1].plot(u, data["local"], label=f"B={offset:g}")
    flux, bondi = c.radiation(u)
    grid[0, 1].plot(u, flux, "k--", label="Null infinity")
    grid[0, 1].set(yscale="log", xlabel="Retarded time u", ylabel="Outward frame flux",
                   title="RST local measurements and asymptotic flux")
    B = np.geomspace(.25, 16., 361)
    for time in (2., 6., 9.):
        ray = c.tube(time, B)
        line, = grid[1, 0].semilogx(B, ray["plus"], label=f"u={time:g}")
        grid[1, 0].plot(B, ray["minus"], ls="--", color=line.get_color())
    grid[1, 0].axhline(0, color="k", lw=.7)
    grid[1, 0].axvline(1, color="k", ls=":")
    grid[1, 0].set(title="RST outgoing (solid) and ingoing (dashed)",
                   xlabel="B along an outgoing ray", ylabel="Null derivatives of log A")
    grid[1, 1].plot(u, c.tube(u, 1.)["area"], label="Marginal dilaton A")
    grid[1, 1].plot(u, bondi, label="Bondi energy")
    grid[1, 1].plot(u, c.mass-bondi, label="Integrated escape")
    grid[1, 1].axhline(0, color="k", lw=.7)
    grid[1, 1].set(title="RST before terminal matching", xlabel="Retarded time u",
                   ylabel="Model units, λ=a=1")
    for ax in grid.flat:
        ax.legend(fontsize=8)
    fig.savefig(out/"rays.png", dpi=130)
    plt.close(fig)
    # Finite exterior control on spacelike t=u+r slices.
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained")
    M = 100.
    r = np.linspace(3*M, 24*M, 1261)
    control = {}
    for t in (8*M, 14*M, 20*M):
        d = radiating_exterior(r, t, M, duration=8*M)
        label = f"t/M={t/M:g}"
        axes[0].plot(r/M, (d["enclosed"]-M)*1e6, label=label)
        axes[1].plot(r/M, d["flux"]*1e9, label=label)
        control[label] = dict(min_enclosed=min(d["enclosed"]),
                              shell_energy=d["emitted"][0]-d["emitted"][-1],
                              max_compactness=max(2*d["enclosed"]/r))
    axes[2].plot(r/M, M*d["plus"], label="outgoing")
    axes[2].plot(r/M, M*d["minus"], label="ingoing")
    for ax, label in zip(axes, ["(Misner–Sharp mass − M) × 10⁶",
                                 "Luminosity × 10⁹", "M × null expansion at t/M=20"]):
        ax.set(xlabel="R / initial M", ylabel=label)
        ax.legend(fontsize=8)
    fig.suptitle("4D outgoing null dust outside 3M, assumed power law, Planck units")
    fig.savefig(out/"exterior.png", dpi=130)
    plt.close(fig)
    record["exterior"] = control
    (out/"checks.json").write_text(json.dumps(record, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
