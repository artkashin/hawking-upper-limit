"""Phase 20. Resolve outgoing harmonics of two self-gravitating radial modes."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from models.radiating_modes import core, harmonics, potential, time_check


def diagnose(star, mode, distance):
    w, a, b = mode
    h = star.h
    v = potential(star.r, star.u*(a+b))
    residual = max(max(abs(-.5*np.diff(np.r_[0., x, 0.], 2)/h**2
                           +(star.field-star.energy-sign*w)*x+v*star.u))
                   for x, sign in ((a, 1), (b, -1)))
    terms = harmonics(star, mode, distance)
    opened = terms[-1]
    eps = np.array([.005, .01, .02])
    return dict(omega=w, linear_residual=residual, norm_projection=h*star.u@(a+b),
                first_open=opened["order"], energies=[t["energy"] for t in terms],
                fluxes=[t["flux"] for t in terms], work=opened["work"],
                max_forced_residual=max(t["residual"] for t in terms),
                current_at_30_45=[np.interp(r, star.r, opened["current"]) for r in (30, 45)],
                peak_sideband_ratio_at_eps01=.01*max(abs(terms[0]["outward"]))/max(abs(a)),
                leading_norm_flux={str(x): opened["flux"]*x**(2*opened["order"]) for x in eps})


def main():
    out = Path("results/phase20")
    out.mkdir(exist_ok=True, parents=True)
    records = []
    fig, axes = plt.subplots(2, 2, layout="constrained", figsize=(10, 7))
    for radius, step, width, distance in [
            (60, .1, 4, 12), (120, .1, 4, 12), (90, .1, 6, 12),
            (90, .1, 4, 4), (90, .1, 4, 32),
            (90, .2, 4, 12), (90, .1, 4, 12), (90, .05, 4, 12)]:
        star = core(radius, step, width)
        modes = star.spectrum(3)
        kinetic = .5*np.sum(np.diff(np.r_[0., star.u, 0.])**2)/step
        grav = .5*step*star.field@(star.u**2)
        records.append(dict(radius=radius, step=step, width=width, distance=distance,
                            chemical_potential=star.energy, residual=star.residual,
                            norm=step*(star.u@star.u), virial=2*kinetic+grav,
                            energy_error=kinetic+2*grav-star.energy,
                            detuning=modes[2][0]-2*modes[0][0],
                            modes=[diagnose(star, mode, distance) for mode in modes[:2]]))
    axes[0, 0].plot(star.r, np.cumsum(star.u**2)*step, color="k", label="Background")
    for j, (omega, a, b) in enumerate(modes[:2]):
        label = f"Mode {j+1}"
        axes[0, 0].plot(star.r, 2*np.cumsum(star.u*(a+b))*step, label=label)
        n = np.arange(1, 5)
        axes[0, 1].plot(n, star.energy+n*omega, "o-", label=label)
        last = harmonics(star, modes[j])[-1]
        axes[1, 0].plot(star.r, last["current"]/last["flux"], label=label)
        cases = records[-3:]
        axes[1, 1].plot([row["step"]**2 for row in cases],
                        [row["modes"][j]["fluxes"][-1] for row in cases], "o-", label=label)
    axes[0, 0].set(xlim=(0, 32), xlabel="Radius", ylabel="Enclosed norm or first variation")
    axes[0, 1].axhline(0, c="k", ls=":", label="Continuum edge")
    axes[0, 1].set(xticks=n, xlabel="Harmonic n", ylabel="Energy E + nω")
    axes[1, 0].set(xlabel="Radius", ylabel="Current / asymptotic current")
    axes[1, 1].set(xlabel="Grid spacing squared", ylabel="Outgoing coefficient", yscale="log")
    for ax in axes.flat:
        ax.legend()
    fig.savefig(out/"harmonics.png", dpi=130)
    plt.close(fig)
    initial = core(72, .2)
    first = initial.spectrum(1)[0]
    checks = []
    baseline = None
    for radius, dt, eps in [(240, .1, .005), (360, .1, .005), (240, .05, .005),
                            (240, .05, .0025)]:
        t, history, linear = time_check(initial, first, eps=eps, radius=radius, dt=dt)
        if baseline is None:
            baseline = history[:, 0]
        checks.append(dict(radius=radius, dt=dt, eps=eps, stop=t[-1],
                           max_difference_from_linear=max(abs(history[:, 0]-linear)),
                           max_norm_error=max(abs(history[:, 1]-1)),
                           max_energy_error=max(abs(history[:, 2]-history[0, 2])),
                           max_difference_from_first=max(abs(history[:, 0]-baseline))
                           if dt == .1 else None))
    (out/"transient.json").write_text(json.dumps(checks, indent=2, allow_nan=False)+"\n")
    (out/"checks.json").write_text(json.dumps(records, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
