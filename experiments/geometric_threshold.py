"""Generate reproducible domain, precursors, endpoint, and cycle comparisons."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from models.geometric_threshold import (absorbed_photon_mass, admissible_band, crossing_mass,
                                        evaporation, gap_coefficient, log_precursor, merger_mass)
from models.photon_budget import ENERGY_COEFF
from models.semiclassical import M_PLANCK

OUT = Path(__file__).resolve().parents[1]/"results"/"phase6"


def save(name, headers, rows):
    with (OUT/name).open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(headers)
        writer.writerows(tuple(format(v,".12g") if isinstance(v,(float,np.floating)) else v
                               for v in row) for row in rows)


def domain_and_precursors(axes):
    eta, cap = 10., .7
    mass = np.geomspace(.01, 100, 161)
    gap = gap_coefficient(eta)/mass
    for series,label in [(mass,"rest energy / zero-recoil total cap"), (mass/2,"one photon recoil cap"),
                         (ENERGY_COEFF/mass,"unchanged ideal Hawking mean"), (gap,"postulated wavelength gap"),
                         (np.full_like(mass,cap),"hypothetical rest-frame cap")]:
        axes[0].loglog(mass,series,label=label)
    ceiling = np.minimum(cap,mass/2)
    axes[0].fill_between(mass,gap,ceiling,where=(gap<ceiling),alpha=.19,label="open individual band")
    axes[0].axvspan(mass[0],1,color="0.9",zorder=-10)
    axes[0].set(xlabel="Invariant mass [mP]",ylabel="Energy [EP]",
                title="Characteristic energies and kinematic support")
    axes[0].legend(fontsize="x-small")
    save("domain.csv", ("mass_mp","rest_energy","one_photon_cap","canonical_mean","assumed_min","assumed_max",
                        "joint_upper","open_band"),
         ((m,m,m/2,ENERGY_COEFF/m,lo,cap,hi,lo<hi)
          for m in mass for lo,hi in [admissible_band(m,eta,cap)]))
    rows = []
    for shape in (.1,1,2*np.pi,10,100,1000):
        for limit in (.1,.7,1.,np.inf):
            for channel,individual in (("individual_or_pair_per_photon",True),("zero_momentum_total",False)):
                value = crossing_mass(shape,limit,individual=individual)
                rows.append((shape,limit,channel,value,value*M_PLANCK*1e9))
    save("thresholds.csv", ("eta","energy_cap_ep","channel","critical_mp","critical_micrograms"),rows)

    time = np.linspace(-4,30,69)
    save("precursors.csv", ("kappa_u","omega_asymptotic","log_precursor","wait_to_cap_kappa_u"),
         ((t,w,log_precursor(w,t),-np.log(w)) for w in (1e-10,1e-6,.01,1.) for t in time))
    save("collective.csv", ("mass_mp","total_ep","count","energy_per_quantum_ep","individual_gap_ep",
                           "individual_admitted","collective_floor_admitted","recoil_mass_mp"),
         ((m,.8*m,n,.8*m/n,gap_coefficient(eta)/m,
           .8*m/n>=gap_coefficient(eta)/m,.8*m>=gap_coefficient(eta)/m,.2*m)
          for m in (.46,.56,.7,.8,1,2) for n in (2,4,8,32,128)))


def histories_and_cycles(axes):
    eta = 10.
    crit = crossing_mass(eta)
    rng = np.random.default_rng(41167)
    histories, endpoints, cycles, examples = [], [], [], []
    for initial in (1.01*crit,1.3*crit,2*crit,4*crit):
        for pair in (0.,.5):
            for trial in range(160):
                path = evaporation(initial,eta,rng,pair_probability=pair)
                final = path[-1][0]
                histories.extend((initial,pair,trial,j,*row) for j,row in enumerate(path))
                endpoints.append((initial,pair,trial,len(path)-1,final,final/crit))
                if pair == .5 and initial >= 2*crit and trial < 80:
                    examples.append(final)
    save("histories.csv", ("initial_mp","pair_probability","trial","step","daughter_mp","radiation_ep",
                            "net_momentum_planck","photon_count"), histories)
    save("endpoints.csv", ("initial_mp","pair_probability","trial","steps","terminal_mp","relative_to_gate"),
         endpoints)
    for initial in (1.01*crit,2*crit,4*crit):
        final = [r[-1] for r in endpoints if r[0]==initial and r[1]==.5]
        axes[1].hist(final,bins=np.linspace(0,1,30),histtype="step",label=f"initial={initial/crit:.2g} gate masses")
    axes[1].set(xlabel="Terminal mass / parent threshold",ylabel="Histories",
                title="Parent-only gap does not select one mass")
    axes[1].legend(fontsize="small")

    for index, (first,second) in enumerate(zip(examples[::2],examples[1::2],strict=True)):
        for mode, value, excitation in (
            ("absorb_soft",absorbed_photon_mass(first,.1*crit),.1*crit),
            ("absorb_hard",absorbed_photon_mass(first,crit),crit),
            ("merger_proxy",merger_mass(first,second,.45),.45),
        ):
            path = evaporation(value,eta,rng,pair_probability=.5)
            final = path[-1][0]
            cycles.append((index,mode,first,second if mode=="merger_proxy" else 0,
                           excitation,value,len(path)>1,final,len(path)-1))
    save("cycles.csv", ("trial","mode","participant_1_mp","participant_2_mp",
                         "absorbed_ep_or_merger_loss_parameter","excited_mass_mp","reactivated",
                         "terminal_mass_mp","outgoing_events"),cycles)


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    fig,axes = plt.subplots(1,2,figsize=(11,4.4),layout="constrained")
    domain_and_precursors(axes)
    histories_and_cycles(axes)
    fig.savefig(OUT/"thresholds.png",dpi=117)
    plt.close(fig)


if __name__ == "__main__":
    main()
