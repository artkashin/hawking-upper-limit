"""Produce Phase 8 endpoint, coagulation, marked-gravity and inverse diagnostics."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.constants import G

from models.granularity import GEV_CM3, holtsmark_quantile
from models.marked_gravity import (MassMarks, direct_poisson, indistinguishable_pair,
    interval_constraints, power_law_moment, reach_expectation, theory)
from models.photon_greybody import Greybody
from models.subcritical import (SpectralKernel, cm_energy, evaporation, evolve_population,
                                merger_outcome, unsupported_canonical_fraction)

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"results"/"phase8"


def save(name,headers,rows):
    with (OUT/name).open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(headers)
        writer.writerows(tuple(format(v,".10g") if isinstance(v,(float,np.floating)) else v
                               for v in row) for row in rows)


def terminal_experiments(rng,ax):
    grey=Greybody(np.loadtxt(ROOT/"results/phase4/greybody.csv",delimiter=",",skiprows=1))
    cutoff=np.sqrt(2*np.pi/10)
    spectra={name:SpectralKernel(grey,cutoff,name,144)
             for name in ("ideal_thermal","grey_thermal","microcanonical")}
    parents=(1.01,1.3,2.,5.,12.,32.,48.)
    kernels=("recoil_uniform","collective_uniform","inverse_mass_gap","fixed_fraction",
             "ideal_thermal","grey_thermal","microcanonical","explicit_disappearance")
    all_rows,bins,cdf=[],[],[]
    benchmark={}
    for name in kernels:
        for parent in parents:
            n=1300 if parent<=12 else 600
            kernel="recoil_uniform" if name=="explicit_disappearance" else name
            result,jumps,wait=evaporation(np.full(n,parent),kernel,rng,spectral=spectra.get(name),
                                        disappearance=.25 if name=="explicit_disappearance" else 0.)
            alive=result[result>0]
            stats=np.quantile(alive,[.05,.25,.5,.75,.95]) if alive.size else np.full(5,np.nan)
            all_rows.append((name,parent,n,len(alive),np.mean(result==0),np.mean(alive) if alive.size else np.nan,
                             *stats,np.mean(result>.9),np.mean((result>0)&(result<.1)),
                             np.mean(result),np.mean(jumps),np.median(wait)))
            edges=np.linspace(0,1,51)
            counts=np.histogram(alive,bins=edges)[0]
            mass=np.histogram(alive,bins=edges,weights=alive)[0]
            bins.extend((name,parent,lo,hi,num/n,num/n/(hi-lo),weight/np.sum(alive) if alive.size else 0.)
                        for lo,hi,num,weight in zip(edges[:-1],edges[1:],counts,mass,strict=True))
            cdf.extend((name,parent,r,np.mean((result>0)&(result<r))) for r in (.001,.01,.03,.1,.3))
            if parent==5 and name!="explicit_disappearance":
                ax.stairs(counts/(n*np.diff(edges)),edges,label=name)
                benchmark[name]=alive
    save("terminal_summary.csv",("kernel","initial_mc","trials","survived","zero_atom","positive_mean",
        "q05","q25","median","q75","q95","fraction_gt_0.9","fraction_positive_lt_0.1",
        "unconditional_retained_mass_mc","mean_jumps","median_time"),all_rows)
    save("terminal_histograms.csv",("kernel","initial_mc","left","right","number_per_initial",
                                   "normalized_bin_number_density","mass_fraction_of_survivors"),bins)
    save("near_zero.csv",("kernel","initial_mc","mass_upper","fraction_positive_below"),cdf)
    save("canonical_support.csv",("parent_mc","parent_mp","fraction_unrestricted_outside_recoil_budget"),
         ((p,p*cutoff,unsupported_canonical_fraction(p,cutoff,grey)) for p in parents))
    refinements=[]
    for name,kernel in spectra.items():
        fine=SpectralKernel(grey,cutoff,name,288)
        for mass in (1.01,1.3,3.,12.,48.):
            for q in (.05,.25,.5,.75,.95):
                m=np.array([mass])
                u=np.array([q])
                x=kernel.remaining_ratio(m,u)[0]
                y=fine.remaining_ratio(m,u)[0]
                refinements.append((name,mass,q,x,y,abs(x-y)))
    save("spectral_refinement.csv",("kernel","parent_mc","energy_quantile","daughter_coarse",
                                   "daughter_refined","difference"),refinements)
    onset=[]
    for profile,power in (("step",1.),("power",.5),("power",1.),("power",2.),("narrow",1.)):
        f,j,time=evaporation(np.full(24000,1.2),"recoil_uniform",np.random.default_rng(815),
                              onset=profile,onset_exponent=power)
        onset.append((profile,power,np.median(f),*np.quantile(time,[.5,.9,.99]),np.mean(time)))
    save("onset.csv",("profile","exponent","terminal_median","median_wait","q90_wait","q99_wait","sample_mean"),onset)
    with (ROOT/"results/phase6/endpoints.csv").open() as stream:
        historical=list(csv.DictReader(stream))
    baseline=[]
    for parent in sorted({float(r["initial_mp"]) for r in historical}):
        rows=[float(r["relative_to_gate"]) for r in historical if float(r["initial_mp"])==parent]
        baseline.append((parent,len(rows),min(rows),np.mean(rows),np.median(rows),max(rows)))
    save("phase6_reinterpretation.csv",("parent_mp","historical_count","min_mc","mean_mc","median_mc","max_mc"),baseline)
    ax.set(xlabel="Terminal mass [Mc]",ylabel="Number density",title="Same threshold, different terminal laws")
    ax.set_ylim(0,9)
    ax.legend(fontsize=5)
    return benchmark


def population_experiments(rng, axes):
    initial=rng.beta(2,1.6,size=160)
    diagnostics, outcomes=[],[]
    for name,absorb,vanish in [(k,0.,0.) for k in ("constant","geometric","focusing","product")]+[
            ("constant",8.,.3)]:
        label=name if not absorb else "constant_with_absorption_and_loss"
        final,rows=evolve_population(initial,name,rng,event_limit=175,absorption=absorb,disappearance=vanish)
        diagnostics.extend((label,*row) for row in rows)
        outcomes.extend((label,m) for m in final)
        data=np.asarray([(row[0], row[3], row[4]) for row in rows])
        axes[0].plot(data[:,0],data[:,1],label=label)
        axes[1].plot(data[:,0],data[:,2],label=label)
    save("population.csv",("kernel","event","model_time","kind","count","retained_mass",
         "external_energy","prompt_loss","cascade_and_recoil_loss","balance_error","activated"),diagnostics)
    save("population_final.csv",("kernel","mass_mc"),outcomes)
    # Conditional driven stationary example: no pair mergers and a bath that
    # supplies enough energy to reset each object to the same excited mass.
    stationary=[]
    current=.6
    elapsed=0.
    for event in range(5000):
        elapsed+=rng.exponential()
        energy=(1.5**2-current**2)/(2*current)
        next_mass=evaporation(1.5,"recoil_uniform",rng)[0][0]
        stationary.append((event,elapsed,current,energy,next_mass,current+energy-next_mass))
        current=next_mass
    waiting=np.diff(np.r_[0.,[row[1] for row in stationary]])
    save("driven_stationary.csv",("trials","event_average_mass","time_weighted_mass",
                                  "analytic_stationary_mean","mean_external_energy_per_event"),
         [(len(stationary),np.mean([row[4] for row in stationary]),
           np.average([row[2] for row in stationary],weights=waiting),2/3,
           np.mean([row[3] for row in stationary]))])

    mergers=[]
    for m1,m2,p,rad,kick in ((.3,.4,0.,.05,0.),(.85,.85,0.,.15,0.),
                             (.4,.5,.45,.12,.08),(.75,.75,.2,.3,.2)):
        energy=cm_energy(m1,m2,p)
        m=merger_outcome(energy,rad,kick)
        daughter,jumps,_=evaporation(np.full(5000,m),"recoil_uniform",rng)
        mergers.append((m1,m2,p,energy,rad,kick,m,m>1,np.mean(daughter),np.mean(jumps),np.hypot(m1,m2)))
    save("merger_examples.csv",("m1","m2","incoming_opposite_momentum","cm_energy","prompt_radiation",
                               "recoil","merged","activated","mean_post_mass","mean_jumps","area_floor_if_applicable"),
         mergers)
    axes[0].set(xlabel="Event",ylabel="Objects retained",title="Coagulation reduces count")
    axes[0].legend(fontsize=6)
    axes[1].set(xlabel="Event",ylabel="Mass retained [Mc]",title="Energy tracked separately")


def mark_experiments(rng,ax,benchmark):
    u=(np.arange(1000)+.5)/1000
    probs=np.full_like(u,1/len(u))
    x,y=indistinguishable_pair()
    marks={"monodisperse":MassMarks(np.array([.5]),np.array([1.])),
           "uniform":MassMarks(u,probs),
           "power_slope_0.6":MassMarks(u**2.5,probs),
           "concentrated_at_ceiling":MassMarks(u**(1/7),probs),
           "phase6_gap_kernel":MassMarks(benchmark["inverse_mass_gap"],
                                         np.full_like(benchmark["inverse_mass_gap"],1/len(benchmark["inverse_mass_gap"]))),
           "mixture":MassMarks(np.array([.12,.8,1.]),np.array([.8,.15,.05])),
           "moment_match_A":x,"moment_match_B":y}
    density=.4*GEV_CM3
    mass_unit=1e-8
    units=G*density**(2/3)*mass_unit**(1/3)
    moments=[]
    for name,m in marks.items():
        h,p=m.effective()
        hits=reach_expectation(m,mass_unit,density,1e-18,"acceleration")
        tide=reach_expectation(m,mass_unit,density,1e-18,"principal_tide")
        moments.append((name,m.moment(0),m.moment(1),m.moment(1.5),m.moment(2),
                        1/m.moment(0),h,p,max(m.masses),m.holtsmark_scale(),
                        m.holtsmark_scale()*holtsmark_quantile(.5)*units,hits,tide))
    save("moments.csv",("model","I0","I1","I1.5","I2","number_mean_mass_mc","M_eff_H_mc","M_eff_P_mc",
                        "max_sampled_mc","gH_dimensional_factor","median_g_m_s2",
                        "expected_snapshot_hits_g_gt_1e-18","expected_snapshot_hits_tide_gt_1e-18"),moments)
    def truncated_power(slope,p,epsilon):
        exponent=p+1-slope
        return (2-slope)*(-np.expm1(exponent*np.log(epsilon))/exponent if exponent else -np.log(epsilon))

    save("near_zero_integrals.csv",("number_slope","lower_bound_mc","I0_above","I1_above","I2_above"),
         ((s,e,*[truncated_power(s,p,e) for p in (0,1,2)])
          for s in (.6,1.,1.5) for e in (1e-1,1e-3,1e-6,1e-10)))
    save("power_law.csv",("number_slope","I0","I1","I1.5","I2"),
         ((s,*[power_law_moment(s,p) for p in (0,1,1.5,2)]) for s in (0,.6,.99,1.,1.5,1.9)))
    save("moment_matches.csv",("case","mass_mc","number_probability","number_density"),
         ((key,m,p,p*marks[key].moment(0)) for key in ("moment_match_A","moment_match_B")
          for m,p in zip(marks[key].masses,marks[key].probabilities,strict=True)))
    inverse=[]
    for upper in np.linspace(.4,1.4,101):
        support=np.linspace(0,upper,501)
        fit=interval_constraints(x,support)
        inverse.append((upper,fit.success,np.max(abs(fit.eqlin.residual)) if fit.success else np.nan))
    save("inverse_grid.csv",("assumed_maximum_mc","moment_feasible","max_constraint_error"),inverse)
    mc=[]
    for label in ("uniform","moment_match_A","moment_match_B"):
        mark=marks[label]
        for radius in (3.,6.):
            results=direct_poisson(mark,2400,radius,.6,rng)
            scale,loc,width,var=theory(mark,.6)
            quartiles=np.quantile(results[:,3],[.25,.5,.75])
            magnitude=np.linalg.norm(results[:,:3],axis=1)
            mc.append((label,radius,np.median(magnitude),scale*holtsmark_quantile(.5),
                       np.mean(np.cos(results[:,2]/scale)),np.exp(-1),quartiles[1],loc,
                       (quartiles[2]-quartiles[0])/2,width,np.var(results[:,4]),var))
        k=np.linspace(0,1.5,150)
        ax.plot(k,mark.characteristic(k),label=label)
    save("marked_mc.csv",("model","radius","median_g_mc","median_g_analytic","cf_mc_k1_scaled","cf_exact_k1_scaled",
        "tidal_median_mc","tidal_location_exact","tidal_width_mc","tidal_width_exact",
        "smoothed_var_mc","smoothed_var_exact"),mc)
    ax.set(xlabel="Wave number [model units]",ylabel="Characteristic function",title="Matched moments, identical one-point force")
    ax.legend(fontsize=6)


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    rng=np.random.default_rng(282024)
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout="constrained")
    benchmark=terminal_experiments(rng,ax[0,0])
    population_experiments(rng,ax[1,:])
    mark_experiments(rng,ax[0,1],benchmark)
    fig.savefig(OUT/"subcritical.png",dpi=114)
    plt.close(fig)


if __name__=="__main__":
    main()
