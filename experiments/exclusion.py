"""Generate Phase 5 tables and diagnostics without external input data."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from models.exclusion import (DIMENSIONS, ETA, admissible_fraction, collective_transfer, critical_mass,
                              dynamics, energy_density, natural_scale, null_stress,
                              plane_diamond, schwarzschild, three_state_transition,
                              transfer_ratio)
from models.photon_budget import ENERGY_COEFF, POWER_COEFF

OUT = Path(__file__).resolve().parents[1]/"results"/"phase5"


def save(name, header, rows):
    with (OUT/name).open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(tuple(format(v,".10g") if isinstance(v,(float,np.floating)) else v
                               for v in row) for row in rows)


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    save("dimensions.csv", ("scale","kg","m","s","G_power","c_power","hbar_power","SI"),
         ((name,*dimensions,*powers,value)
          for name,dimensions in DIMENSIONS.items()
          for powers,value in [natural_scale(dimensions)]))
    rapidity = np.linspace(-5,5,81)
    stress = null_stress(1)
    save("boosts.csv", ("rapidity","measured_density","trace","quadratic_invariant"),
         ((y,energy_density(stress,np.array([np.cosh(y),np.sinh(y),0.,0.])),
           np.trace(stress@ETA),np.trace(stress@ETA@stress@ETA)) for y in rapidity))
    save("diamonds.csv", ("duration","density","geometric_volume","entry_energy","net_energy","entry_rate_density"),
         ((t,1.,*plane_diamond(t,1.)) for t in np.geomspace(.01,10,61)))

    mu = np.geomspace(.001,100,121)
    shape = 4*np.pi/3
    families = [
        ("stored_energy",1/32,-3),("fixed_fraction_0.4",.4/32,-3),
        ("canonical_characteristic",ENERGY_COEFF/32,-5),
        ("canonical_mean_power_per_volume",POWER_COEFF/8,-5),
        ("truncated_blackbody_mean_power_per_volume",1/(48*np.pi**2),1),
        ("truncated_greybody_mean_power_per_volume",1/(15*np.pi**2),5),
        ("horizon_kretschmann",.75,-4),
    ]
    rows = []
    for name,prefactor,exponent in families:
        for threshold in (.01,1.,100.):
            for a,b,v in ((1.,1.,1.),(1.,1.,shape),(2.,1.,1.),(1.,10.,1.)):
                volume_rates = name in {"stored_energy","fixed_fraction_0.4","canonical_characteristic"}
                averaged_rates = name.endswith("_mean_power_per_volume")
                divisor = a**3*v*(b if volume_rates else 1.) if volume_rates or averaged_rates else 1.
                rows.append((name,threshold,a,b,v,prefactor/divisor,exponent,
                             critical_mass(prefactor/divisor,exponent,threshold),
                             "small_mass_exceeds" if exponent<0 else "large_mass_exceeds_formally"))
    save("critical_masses.csv", ("candidate","threshold","radius_factor","window_factor","shape_factor",
         "coefficient","mass_power","crossing_mp","side_exceeding"), rows)
    measurements = []
    for m in mu:
        measurements.append((m,*schwarzschild(m).values(),transfer_ratio(m,.4*m),
                             transfer_ratio(m,ENERGY_COEFF/m),admissible_fraction(m)))
    save("schwarzschild.csv", ("mass_mp",*schwarzschild(1), "fixed_fraction_Q",
         "canonical_characteristic_Q","max_allowed_fraction"), measurements)
    save("collective.csv", ("mass_mp","energy_fraction","count","per_particle_Q",
                           "overlapping_Q","sequential_each_Q"),
         ((m,.4,n,*collective_transfer(m,.4*m,n))
          for m in (.03,.1,.3,1.) for n in (1,2,10,100,10000)))
    time = np.linspace(0,8,121)
    save("transitions.csv", ("time","standard_at_Q2","smooth_at_Q2","hard_at_Q2",
                             "relay_final","protected_final"),
         ((t,*(dynamics(2,t,k) for k in ("standard","smooth","hard")),
           three_state_transition(t)[0][-1],three_state_transition(t,protect=True)[0][-1])
          for t in time))
    figure,axes = plt.subplots(1,3,figsize=(11,3.8),layout="constrained")
    axes[0].semilogy(rapidity,np.exp(-2*rapidity))
    axes[0].set(xlabel="Observer rapidity",ylabel="Measured beam energy density",
                title="Null stress: trace and quadratic invariant = 0")
    for policy in ("standard","smooth","hard"):
        axes[1].plot(time,dynamics(2,time,policy),label=policy)
    axes[1].set(xlabel="Time",ylabel="Transition probability",title="Suppression and exclusion")
    axes[1].legend()
    axes[2].loglog(mu,[admissible_fraction(m) for m in mu],label="fixed region and duration")
    axes[2].loglog(mu,[admissible_fraction(m,duration_factor=100) for m in mu],label="100x longer")
    axes[2].set(xlabel="Mass [mP]",ylabel="Largest allowed energy fraction",
                title="Every positive mass admits a soft channel")
    axes[2].legend(fontsize="small")
    figure.savefig(OUT/"diagnostics.png",dpi=100)
    plt.close(figure)


if __name__ == "__main__":
    main()
