"""Generate Phase 4 tables and plots. Existing greybody data are reusable."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import minimize_scalar

from models.photon_budget import (E_PLANCK, ENERGY_COEFF, MODELS, POWER_COEFF, P_PLANCK,
                                 RATE_COEFF, UNRESTRICTED, baseline_thresholds, density_kernel,
                                 limit, moments)
from models.photon_greybody import Greybody, build_table, transmission
from models.photon_jumps import channel_rates, trajectory
from models.semiclassical import M_PLANCK, T_PLANCK

OUT = Path(__file__).resolve().parents[1]/"results"/"phase4"


def table(name, header, rows):
    with (OUT/name).open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows([format(value, ".11g") if isinstance(value, (float, np.floating)) else value
                          for value in row] for row in rows)


def greybody_data(rebuild):
    path = OUT/"greybody.csv"
    if rebuild or not path.exists():
        np.savetxt(path, build_table(), delimiter=",",
                   header="x,"+",".join(f"ell_{i}" for i in range(1,10))+",weighted_sum", comments="")
    grey = Greybody(np.loadtxt(path, delimiter=",", skiprows=1))
    checks = []
    for x, ell in [(.015,1), (.05,1), (.3,1), (.5,2), (.9,3), (1.2,4)]:
        base, reflected = transmission(x, ell)
        fine, _ = transmission(x, ell, outer_cycles=72, rtol=2e-10)
        checks.append((x, ell, base, fine, abs(base/fine-1), abs(base+reflected-1)))
    table("greybody_convergence.csv", ("x","ell","base","refined","relative_change","unitarity_error"), checks)
    return grey


def model_grid(grey):
    masses = np.geomspace(1e-4, 1e4, 193)
    rows, bundles = [], {}
    for model in MODELS:
        vals = [moments(mu, grey, model) for mu in masses]
        n,p,drift,mean,interval = (np.array([getattr(v,attr) for v in vals])
                                   for attr in ("number","power","mass_drift","mean","interval"))
        if model in UNRESTRICTED:
            lifetime = masses/(3*p)
            photons = masses/(2*mean)
        else:
            lifetime = photons = np.full_like(masses, np.inf)
        finite_time = cumulative_trapezoid(masses/p, x=np.log(masses), initial=0)
        finite_count = cumulative_trapezoid(masses/mean, x=np.log(masses), initial=0)
        bundles[model] = (mean,n,p,interval,lifetime,photons,finite_time,finite_count)
        rows.extend(zip([model]*len(masses), masses, masses*M_PLANCK, masses*E_PLANCK,
                        mean, mean*E_PLANCK, n, n/T_PLANCK, p, p*P_PLANCK,
                        interval, interval*T_PLANCK, drift, 4*masses*n, 2*masses*n,
                        lifetime, lifetime*T_PLANCK, photons, finite_time, finite_count, strict=True))
    table("moments.csv", ("model","mass_mp","mass_kg","rest_energy_J","mean_energy_ep","mean_energy_J",
                         "photons_per_tp","photons_per_s","power_pp","power_W","interval_tp","interval_s",
                         "invariant_mass_drift_mp_per_tp","photons_per_peeling_time","photons_per_crossing",
                         "remaining_time_tp","remaining_time_s","remaining_photons","time_to_floor_tp",
                         "photons_to_floor"), rows)
    return masses, bundles


def plots(masses, bundles, grey):
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), layout="constrained")
    fig.suptitle("Photon-only Schwarzschild models | shaded: formal extrapolation")
    for model, (mean,n,p,interval,life,count,to_floor,count_floor) in bundles.items():
        series = (mean,n,p,interval,np.where(np.isfinite(life), life, to_floor),
                  np.where(np.isfinite(count), count, count_floor))
        for ax, values in zip(axes.flat, series, strict=True):
            ax.loglog(masses, np.where(values>0, values, np.nan), label=model)
    axes[0,0].loglog(masses,masses,"k--",label="remaining energy")
    titles = ["Rest and mean photon energy [Eₚ]","Photon rate [1/tₚ]","Power [Pₚ]",
              "Mean interval [tₚ]","Lifetime or time to numerical floor [tₚ]",
              "Future photons or count to numerical floor"]
    for ax,title in zip(axes.flat, titles, strict=True):
        ax.axvspan(masses[0],1,color="0.93",zorder=-10)
        ax.set(xlabel="Mass [mₚ]",title=title)
    axes[0,0].legend(fontsize="x-small")
    fig.savefig(OUT/"scaling.png",dpi=120)
    plt.close(fig)

    f = np.geomspace(.0002,2.,450)
    fig,ax = plt.subplots(figsize=(8,5),layout="constrained")
    rows = []
    mu = .25
    for model in MODELS:
        maximum = np.inf if model in UNRESTRICTED else (.5 if model=="recoil" else 1)
        support = f <= maximum
        spectrum = np.zeros_like(f)
        spectrum[support] = density_kernel(mu,f[support],grey,model)
        ax.loglog(f,np.where(support,spectrum,np.nan),label=model)
        rows.extend(zip([model]*len(f), f, spectrum))
    ax.set(xlabel="Photon energy / parent rest energy",ylabel="dN/(dt dE) [Planck units]",
           title="Formal spectra at M = 0.25 mₚ")
    ax.axvline(1,ls="--",color="black",lw=1)
    ax.legend(fontsize="small")
    fig.savefig(OUT/"spectra.png",dpi=120)
    plt.close(fig)
    table("spectra.csv",("model","energy_fraction","number_density_planck"),rows)


def limits_and_jumps(grey):
    fig,axes = plt.subplots(1, 3, figsize=(14,4.7),layout="constrained")
    mass = np.geomspace(1e-3, 10., 145)
    rows = []
    for model in ("truncated_blackbody","truncated_greybody"):
        for profile in ("none","constant_rate","mass_rate","energy_rate","orthogonal_proxy",
                        "constant_power","low_constant_power"):
            modified = [limit(moments(m,grey,model),m,profile) for m in mass]
            rows.extend((model, profile, m, val.number, val.power) for m,val in zip(mass,modified))
            if profile in ("none","mass_rate","energy_rate","low_constant_power"):
                axes[0].loglog(mass,[v.number for v in modified],label=f"{model}: {profile}")
                axes[1].loglog(mass,[v.power for v in modified],label=f"{model}: {profile}")
    axes[0].loglog(mass,RATE_COEFF/mass,"k--",label="unrestricted ideal")
    axes[1].loglog(mass,POWER_COEFF/mass**2,"k--",label="unrestricted ideal")
    table("limits.csv",("model","limit","mass_mp","rate_per_tp","power_pp"),rows)
    for ax,label in zip(axes[:2],("Rate [1/tₚ]","Power [Pₚ]")):
        ax.axvspan(mass[0],1,color="0.93",zorder=-10)
        ax.legend(fontsize=5)
        ax.set(xlabel="Mass [mₚ]",ylabel=label)

    initial,floor = .75,.035
    rng = np.random.default_rng(4113)
    trajectories,summary,continuous = [],[],[]
    cases = [("one_photon",0.,np.inf,np.inf,0.),
             ("pair_mixture",.35,np.inf,np.inf,0.),
             ("rate_and_power_cap",.35,8e-5,1.8e-6,1.)]
    for color,(name,pairs,rate,power,dead) in enumerate(cases):
        for index in range(48):
            ray,status = trajectory(initial,floor,grey,rng,pair_weight=pairs,
                                    max_rate=rate,max_power=power,dead_time=dead)
            trajectories.extend((name,index,*row) for row in ray)
            summary.append((name,index,status,ray[-1][1],ray[-1][2],sum(r[3] for r in ray)))
            if index < 3:
                values = np.asarray(ray)
                axes[2].step(values[:,1]+1,values[:,2],where="post",alpha=.7,
                             label=name if index==0 else None,color=f"C{color}")
        m = np.geomspace(initial,floor,200)
        drift = np.array([channel_rates(v,grey,pairs,rate,power)[-1] for v in m])
        t = -cumulative_trapezoid(m/drift,x=np.log(m),initial=0)
        axes[2].plot(t+1,m,"--",color=f"C{color}")
        continuous.extend(zip([name]*len(m),m,t,drift,strict=True))
    axes[2].set(xscale="log",yscale="log",xlabel="Current-rest-frame proxy time [tₚ] + 1",
                ylabel="Invariant mass [mₚ]",title="Formal jumps and drift ODE")
    axes[2].legend(fontsize=6)
    table("trajectories.csv",("case","trial","event","time_tp","mass_mp","photons","radiated_ep","net_momentum_planck"),trajectories)
    table("trajectory_summary.csv",("case","trial","stop","time_tp","mass_mp","photons"),summary)
    table("continuous_drift.csv",("case","mass_mp","elapsed_time_tp","mass_drift_mp_per_tp"),continuous)
    fig.savefig(OUT/"limits_and_jumps.png",dpi=120)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild-greybody",action="store_true")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True,parents=True)
    grey = greybody_data(args.rebuild_greybody)
    thresholds = baseline_thresholds()
    actual = moments(1,grey,"schwarzschild")
    thresholds |= {
        "blackbody_mean_equals_single_photon_recoil_cap": np.sqrt(2*ENERGY_COEFF),
        "schwarzschild_mean_equals_single_photon_recoil_cap": np.sqrt(2*actual.mean),
        "schwarzschild_mean_equals_rest_energy": np.sqrt(actual.mean),
        "schwarzschild_lifetime_equals_planck_time": (3*actual.power)**(1/3),
        "schwarzschild_rate_equals_orthogonality_proxy": np.sqrt(np.pi*actual.number/2),
        "schwarzschild_power_equals_planck_power": np.sqrt(actual.power),
        "schwarzschild_mean_interval_equals_planck_time": actual.number,
    }
    table("thresholds.csv", ("criterion","mass_mp","mass_kg"),
          [(key,value,value*M_PLANCK) for key,value in
           sorted(thresholds.items(),key=lambda item:-item[1])])
    peaks = []
    for mode in MODELS.keys()-UNRESTRICTED:
        for quantity in ("number","power"):
            optimum = minimize_scalar(lambda log_mass: -getattr(moments(np.exp(log_mass),grey,mode),quantity),
                                      method="bounded",bounds=(-3.,2.))
            if not optimum.success:
                raise RuntimeError(optimum.message)
            peaks.append((mode,quantity,np.exp(optimum.x),-optimum.fun))
    table("turnovers.csv",("model","quantity","mass_mp","peak_planck"),sorted(peaks))
    masses,bundles = model_grid(grey)
    plots(masses,bundles,grey)
    limits_and_jumps(grey)


if __name__ == "__main__":
    main()
