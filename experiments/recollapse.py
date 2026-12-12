"""Generate discharge, shell, collapse, recurrence and escape diagnostics."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simpson

from models.backreaction import expansions
from models.recollapse import (
    Conversion, discharge, dust_shell, homogeneous_flow, leakage_logs, open_center, pair_budget, roberts,
)


def maxabs(x):
    return float(np.max(np.abs(x)))


def main():
    out = Path("results/phase19")
    out.mkdir(parents=True, exist_ok=True)
    fig, grid = plt.subplots(3, 2, layout="constrained", figsize=(11, 10))
    times = np.linspace(0, 60, 1201)
    exact = open_center(times)
    record = {"discharge": {}, "conversion": {}, "retention": {}}
    flow = homogeneous_flow(np.arange(5)*np.pi/2)
    record["homogeneous_quarters"] = {key: value.tolist() for key, value in flow.items()}
    grid[0, 0].plot(times, exact, label="Open integral")
    for length, step in [(40, .125), (160, .25), (160, .125), (160, .0625), (240, .125)]:
        data = discharge(times, length, step)
        residual = data["interior"][-1]-data["interior"][0]+simpson(data["flux"], x=times)
        record["discharge"][f"L={length} dx={step}"] = {
            "initial": data["total"][0], "max_energy_error": maxabs(data["total"]-np.sqrt(np.pi)),
            "center_error_before_t25": maxabs((data["center"]-exact)[times < 25]),
            "center_error": maxabs(data["center"]-exact),
            "field_min_fraction": min(data["field"])/data["total"][0],
            "interior_fraction_final": data["interior"][-1]/data["interior"][0],
            "integrated_current_residual": residual}
        if length == 40:
            grid[0, 0].plot(times, data["center"], ls="--", label="Periodic L=40")
        if length == 160 and step == .125:
            for field in ("field", "interior", "total"):
                grid[0, 1].plot(times, data[field], label=field)
            grid[0, 1].plot(times, data["flux"], label="outward current")
    record["gravity"] = {
        "dust_speed_and_turn": {str(mu): dust_shell(1, mu, 3) for mu in (.9, 1.15)},
        "balanced_pair_momentum": [pair_budget(10, 3, n, 1, 1, .2) for n in range(1, 5)],
        "null_expansions": {f"{direction} {c}": list(map(float, expansions(c, direction)))
                            for direction in ("ingoing", "outgoing") for c in (.5, 1.2)},
        "scalar_radius_mass_expansions": {f"p={p} u={u} v=1": roberts(p, u, 1)
                                          for p, u in [(.8, -.32), (1.2, -.6), (1.2, -.32)]}}
    times = np.linspace(0, 36, 721)
    for label, model in {
        "closed": Conversion(couplings=(0., 0.)), "serial": Conversion(),
        "two atoms": Conversion(.48, .18, (0., .32)),
        "embedded": Conversion(couplings=(.35, .35))}.items():
        amplitude, atoms = model.spectral(times)
        survival = abs(amplitude[:, 0])**2
        local = np.sum(abs(amplitude)**2, axis=1)
        data = {"atoms_E_and_G_weight": atoms, "escaped_weight": 1-sum(w for _, w in atoms),
                "final_local": local[-1], "final_survival": survival[-1],
                "largest_recovery_local": max(local-np.minimum.accumulate(local))}
        grid[1, 0].plot(times, survival, label=label)
        for length in (16, 96, 192):
            finite = model.finite(times, length, cut=6 if length == 16 else 18)
            data[str(length)] = {
                "max_amplitude_difference": maxabs(amplitude-finite["local"]),
                "max_norm_error": maxabs(finite["norm"]-1),
                "max_energy_error": maxabs(finite["energy"]-model.center),
                "energy_outside": finite["outside"][-1],
                "current_residual": simpson(finite["current"], x=times)-finite["outside"][-1]}
            if length == 96:
                grid[1, 1].plot(times, finite["current"], label=label)
            if label == "serial" and length == 16:
                grid[2, 0].plot(times, np.sum(abs(finite["local"])**2, axis=1), ls="--",
                                label="Short lead")
        if label == "serial":
            data["second_sheet_Re_Im"] = model.resonance().tolist()
            grid[2, 0].plot(times, local, label="Infinite lead")
        if label == "two atoms":
            period = 2*np.pi/(atoms[1][0]-atoms[0][0])
            total = sum(w for _, w in atoms)
            data["normalized_bound_projection"] = {
                "period": period, "G_max": total, "G_min": (atoms[1][1]-atoms[0][1])**2/total}
        record["conversion"][label] = data
    n = np.arange(1, 10001, dtype=float)
    for label, fractions in {"1%": n*0+.01, "harmonic": 1/(1+n),
                             "summable": 1/(1+n)**2}.items():
        log = leakage_logs(fractions)
        grid[2, 1].semilogx(n, np.exp(log), label=label)
        record["retention"][label] = np.exp(log[-1])
    for ax, title, ylabel in zip(grid.flat, [
            "Screening and periodic images", "QED₂ energy and flow at |x|=6",
            "Source survival in infinite volume", "Net energy flow past lead site 18",
            "False recurrence from a wall", "Irreversible fractional losses"],
            ["E(t,0)", "Natural units", "|G(t)|²", "Current", "|G|² + |P|²", "Energy retained"]):
        ax.set(title=title, ylabel=ylabel, xlabel="Cycle" if ax == grid[2, 1] else "Time")
        ax.legend(fontsize=8)
    fig.savefig(out/"recurrence.png", dpi=125)
    plt.close(fig)
    (out/"checks.json").write_text(json.dumps(record, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
