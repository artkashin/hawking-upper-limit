"""Generate deterministic CSVs, plots, and dimensional checks."""
import csv
from pathlib import Path
import platform

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
import sympy as sp

from models import backreaction as back
from models import dispersion, modes
from models.dimensions import EXPRESSIONS
from models import semiclassical as sc

RESULTS = Path(__file__).resolve().parents[1] / "results"


def save_csv(stem, headers, columns):
    with (RESULTS / f"{stem}.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(headers)
        writer.writerows(zip(*columns, strict=True))


def scales():
    masses = np.geomspace(0.1, 1e4, 101)
    values = sc.schwarzschild(masses * sc.M_PLANCK)
    save_csv("01_scales", ["mass_over_planck", *values], [masses, *values.values()])


def mixing_and_precursors(axes):
    ratios = np.geomspace(1e-5, 5, 180)
    log_ratio = modes.bogoliubov_log_ratio(ratios)
    save_csv("02_bogoliubov", ["omega_over_kappa", "log_beta2_over_alpha2"],
             [ratios, log_ratio])

    times = np.linspace(-12, 45, 600)
    frequencies = [1e-5, 1e-2, 1]
    # Use kappa=A=1 in scaled units. The relative shift is independent of units.
    curves = [modes.affine_log_frequency(w, 1, times) for w in frequencies]
    slope, peeling = modes.horizonless_profile(times, 1e-8)
    save_csv("03_precursors", ["kappa_u", *(f"log_precursor_omega_{w:g}" for w in frequencies),
                             "horizonless_p_prime", "horizonless_peeling_over_kappa"],
             [times, *curves, slope, peeling])
    for frequency, curve in zip(frequencies, curves, strict=True):
        axes.plot(times, curve, label=f"ω/κ = {frequency:g}")
    axes.axhline(np.log(1e4), ls=":", color="black", label="Example incoming cap")
    axes.set(xlabel="κu", ylabel="log(Ω/κ)", title="Backward ray tracing")
    axes.legend(fontsize="small")


def constrained_spectrum(axes):
    z = np.geomspace(1e-8, 0.02, 160)
    log_photon = sc.photon_log_soft_proxy(z)
    f = np.geomspace(1e-9, 0.999, 300)
    weights = [sc.log_tunneling_weight(mu, f) for mu in (0.5, 1, 10)]
    save_csv("04_soft_photons", ["omega_rs_over_c", "log_per_mode_proxy"], [z, log_photon])
    save_csv("04_shell_weight", ["fraction", "log_weight_mu_0.5", "log_weight_mu_1",
                                "log_weight_mu_10"], [f, *weights])
    axes.loglog(z, np.exp(log_photon), label="Low-frequency greybody proxy")
    axes.loglog(z, z**3/(4*np.pi), "--", label="Cubic asymptote")
    axes.set(xlabel="ω rₛ/c", ylabel="Number-rate proxy", title="Soft photon tail")
    axes.legend(fontsize="small")


def dispersive_branches():
    names = ("linear", "bounded", "superluminal")
    b = 0.7
    maximum = dispersion.turning_frequency(b)
    rows = [(w, p, dispersion.comoving_frequency(p, "bounded"),
             (1-np.tanh(p)**2)-b)
            for w in np.geomspace(maximum/1e4, maximum*2, 101)
            for p in dispersion.bounded_roots(w, b)]
    save_csv("05_bounded_roots", ["lab_frequency", "momentum", "comoving_frequency",
                                 "lab_group_velocity"], list(zip(*rows, strict=True)))
    cases = [(name, w, kap, r, dispersion.inverse_ray_residue(name, w, kap, r))
             for name in names for w in (0.001, 0.05, 0.3)
             for kap in (0.01, 0.5) for r in (0.2, 0.8)]
    save_csv("05_dispersion_residue", ["dispersion", "omega_over_uv", "kappa_over_uv",
                                      "contour_radius", "residue_real", "residue_imag"],
             list(zip(*[(n,w,k,r,v.real,v.imag) for n,w,k,r,v in cases], strict=True)))


def backreaction(axes):
    radii = np.linspace(0.5, 3, 251)
    compactness = back.shell_compactness(radii)
    inward = back.expansions(compactness, "ingoing")
    outward = back.expansions(compactness, "outgoing")
    save_csv("06_shell_expansions", ["R_over_rs", "compactness", "in_theta_plus",
                                    "in_theta_minus", "out_theta_plus", "out_theta_minus"],
             [radii, compactness, *inward, *outward])
    a = 1/(15360*np.pi)
    t = np.linspace(0, 0.999999, 251) * (8/(3*a))
    mass = back.mass_proxy(t, 2, a)
    save_csv("06_mass_loss_proxy", ["time_over_planck_time", "mass_over_planck",
                                   "adiabaticity"], [t, mass, back.adiabaticity(mass, a)])
    axes.plot(radii, inward[0], label="Ingoing: outgoing expansion")
    axes.plot(radii, outward[1], label="Outgoing: ingoing expansion")
    axes.axvline(1, color="black", ls=":")
    axes.axhline(0, color="black", lw=0.5)
    axes.set(xlabel="R/rₛ", ylabel="Scaled expansion", title="Compactness and causal branch")
    axes.legend(fontsize="small")


def upper_limits(axes):
    q = np.geomspace(0.03, 30, 301)
    models = ("standard", "smooth", "hard")
    logs = [modes.flux_gate(q, model) for model in models]
    x = np.linspace(-60, 60, 401)
    save_csv("07_rate_gates", ["Q_over_threshold", *[f"log_weight_{m}" for m in models]],
             [q, *logs])
    save_csv("07_precursor_packet_gate", ["scaled_log_cap", "retained_packet_weight"],
             [x, modes.rectangular_packet_cutoff(x)])
    for model, weight in zip(models, logs, strict=True):
        axes.semilogx(q, np.maximum(weight/np.log(10), -25), label=model)
    axes.set(xlabel="Q / threshold", ylabel="log₁₀(weight), floor −25",
             title="Only the assumed hard gate has an exact zero")
    axes.legend(fontsize="small")


def main():
    RESULTS.mkdir(exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    scales()
    mixing_and_precursors(axes[0, 0])
    constrained_spectrum(axes[0, 1])
    dispersive_branches()
    backreaction(axes[1, 0])
    upper_limits(axes[1, 1])
    fig.savefig(RESULTS / "diagnostics.png", dpi=160)
    plt.close(fig)
    checks = {name: sp.simplify(value/expected) == 1
              for name, (value, expected) in EXPRESSIONS.items()}
    if not all(checks.values()):
        raise RuntimeError(checks)
    (RESULTS / "dimensions.txt").write_text(
        "\n".join(f"{key}: {'PASS' if passed else 'FAIL'}" for key, passed in checks.items())+"\n"
    )
    versions = {"Python": platform.python_version(), "NumPy": np.__version__,
                "SciPy": scipy.__version__, "SymPy": sp.__version__,
                "Matplotlib": matplotlib.__version__}
    (RESULTS / "environment.txt").write_text(
        "\n".join(f"{key}: {value}" for key, value in versions.items())+"\n"
    )


if __name__ == "__main__":
    main()
