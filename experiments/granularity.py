"""Produce spatial Poisson diagnostics and separate conditional flyby table."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.constants import G, k, atomic_mass

from models.granularity import (BALL, GEV_CM3, HOLTSMARK_SCALE, flyby, holtsmark_pdf,
    holtsmark_quantile, nearest_acceleration_tail, nearest_cdf, nearest_quantile,
    periodic_corr, poisson_trials, scales, shot_corr, stable_vectors, tidal_cauchy)

OUT=Path(__file__).resolve().parents[1]/"results"/"phase7"


def table(name, header, rows):
    with (OUT/name).open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(header)
        writer.writerows(tuple(format(v,".10g") if isinstance(v,(float,np.floating)) else v
                               for v in row) for row in rows)


def spatial(axes):
    rng=np.random.default_rng(411711)
    radii=(1.,2.,4.,8.)
    baselines=(.01,.1,.5,1.,2.,4.)
    radius=.5
    count_rng=np.random.default_rng(411712)
    table("counts.csv",("volume_over_d3","analytic_mean_and_variance","mc_mean","mc_variance","mc_empty","analytic_empty"),
          ((v,v,np.mean(counts),np.var(counts),np.mean(counts==0),np.exp(-v))
           for v in (.01,.1,1.,10.,100.) for counts in [count_rng.poisson(v,size=100000)]))
    mag,diff,tide,nearest,pairs=poisson_trials(9000,radii[-1],radii,baselines,radius,rng)
    mag=np.linalg.norm(mag,axis=2)/HOLTSMARK_SCALE
    exact=[holtsmark_quantile(p) for p in (.05,.5,.9,.95,.99)]
    rows=[(r,*np.quantile(mag[:,i],[.05,.5,.9,.95,.99]))
          for i,r in enumerate(radii)]
    table("convergence.csv",("radius_over_d","q05","q50","q90","q95","q99"),[*rows,("infinite_exact",*exact)])
    table("nearest.csv",("quantile","mc_over_d","analytic_over_d"),
          [(p,np.quantile(nearest,p),nearest_quantile(p)) for p in (.01,.05,.5,.9,.95,.99)])
    p=(.05,.25,.5,.75,.9,.95)
    loc,width=tidal_cauchy()
    table("tidal.csv",("quantile","mc_over_G_rho","analytic_over_G_rho"),
          ((z,np.quantile(tide,z),loc+width*np.tan(np.pi*(z-.5))) for z in p))
    n,d,scale,t=scales(10,.4)
    table("differential.csv",("baseline_over_d","baseline_m","signed_q05_in_g0","signed_median_in_g0",
                              "signed_q95_in_g0","abs_q50_in_g0","abs_q95_in_g0","abs_q50_SI","abs_q95_SI"),
          ((b,b*d,*np.quantile(diff[:,j,2],[.05,.5,.95]),*np.quantile(abs(diff[:,j,2]),[.5,.95]),
            *np.quantile(abs(diff[:,j,2]),[.5,.95])*scale/HOLTSMARK_SCALE) for j,b in enumerate(baselines)))

    g=np.linspace(.001,12,240)
    axes[0].hist(mag[:,-1],bins=np.linspace(0,12,120),density=False,
                 weights=np.full(len(mag),1/(len(mag)*(12/119))),alpha=.35,label="finite R=8d")
    axes[0].plot(g,[holtsmark_pdf(x) for x in g],label="Holtsmark")
    axes[0].set(xlabel="Acceleration magnitude / gH",ylabel="Density",title="Spatial field")
    axes[0].legend(fontsize="small")
    reference=np.linalg.norm(stable_vectors(450000,rng),axis=1)*HOLTSMARK_SCALE
    threshold=np.geomspace(5,4000,37)
    observed=np.array([np.mean(reference>x) for x in threshold])
    table("tails.csv",("acceleration_over_g0","stable_survival_MC","nearest_only_exact","leading_total_asymptote"),
          zip(threshold,observed,nearest_acceleration_tail(threshold),BALL/threshold**1.5,strict=True))
    axes[1].loglog(threshold,np.where(observed>0,observed,np.nan),"o",ms=2,label="stable sample")
    axes[1].loglog(threshold,nearest_acceleration_tail(threshold),label="nearest only")
    axes[1].set(xlabel="Acceleration magnitude / g0",ylabel="Survival",title="Rare high fields")
    axes[1].legend(fontsize="small")
    separation=np.r_[0,np.geomspace(.05,8,90)]
    correlations=[(r,shot_corr(r,radius,True),shot_corr(r,radius,False)) for r in separation]
    table("correlation.csv",("separation_over_d","parallel_covariance","transverse_covariance"),correlations)
    a=np.asarray(correlations)
    axes[2].plot(a[:,0],a[:,1],label="parallel")
    axes[2].plot(a[:,0],a[:,2],label="transverse")
    axes[2].set(xlabel="Separation / d",ylabel="Covariance / g0²",title="Finite spherical detectors")
    axes[2].legend(fontsize="small")
    pv=np.cov(pairs[:,0,2],pairs[:,1,2],ddof=0)
    px=np.cov(pairs[:,0,0],pairs[:,1,0],ddof=0)
    rows=[("sphere_mc_R8",1.,pv[0,0],pv[0,1],px[0,1]),
          ("infinite_fourier",1.,shot_corr(0,radius,True),shot_corr(1,radius,True),shot_corr(1,radius,False))]
    for box in (4.,8.,12.):
        rows.append((f"periodic_box_{box:g}",1.,periodic_corr(0,radius,box)[0],*periodic_corr(1,radius,box)))
    table("boundary_and_smoothing.csv",("limit","separation_over_d","variance","cov_parallel","cov_transverse"),rows)


def benchmarks(axes):
    n,d,g_h,t=scales(10,.4)
    range_m=np.geomspace(.00001,1e5,121)
    for m in (1,10,30):
        n1,_,_,_=scales(m,.4)
        axes[3].loglog(range_m,nearest_cdf(range_m,n1),label=f"{m:g} μg")
    axes[3].set(xlabel="Radius [m]",ylabel="Probability of at least one object",title="Static occupancy")
    axes[3].legend(fontsize="small")
    table("parameter_grid.csv",("mass_microgram","rho_GeV_cm3","n_m-3","d_m","gH_m_s-2",
                               "tidal_unit_s-2","P_in_1m","P_in_1km","nearest_median_m"),
          ((m,r,n1,d1,g1,t1,nearest_cdf(1,n1),nearest_cdf(1000,n1),nearest_quantile(.5,n1))
           for m in (1,3,10,30) for r in (.1,.4,1.)
           for n1,d1,g1,t1 in [scales(m,r)]))
    rows=[(b,BALL*b**3,n*BALL*b**3,nearest_cdf(b,n),G*1e-8/b**2,2*G*1e-8/b**3)
          for b in (.001,.01,.1,1,10,100,1000,nearest_quantile(.5,n),d)]
    table("occupancy.csv",("radius_m","volume_m3","mean_count","P_nonempty","one_object_g","one_object_max_tide"),rows)

    _,c_width=tidal_cauchy()
    bg=[
        ("DM_one_point","Holtsmark median magnitude","m/s^2",holtsmark_quantile(.5)*g_h),
        ("DM_gradient","Tzz Cauchy interquartile halfwidth","s^-2",c_width*t),
        ("Earth","surface g","m/s^2",9.81),
        ("Earth","spherical vertical gradient","s^-2",2*9.81/6.371e6),
        ("1 kg at 1 m","absolute acceleration scale","m/s^2",G),
        ("70 kg at 5 m","absolute acceleration scale","m/s^2",G*70/25),
        ("70 kg at 5 m","maximum principal gradient","s^-2",2*G*70/125),
        ("air density contrast 0.01 kg/m3 at R=1 m","sphere surface acceleration","m/s^2",BALL*G*.01),
        ("vertical reference displacement 1 nm","Earth gradient times displacement","m/s^2",2*9.81/6.371e6*1e-9),
        ("ground motion 1 nm at 1 Hz","kinematic acceleration scaling","m/s^2",(2*np.pi)**2*1e-9),
        ("resonator trial","Brownian white acceleration ASD, 1 g, 1 Hz, 300 K, Q=1e6",
         "m/s^2/sqrt(Hz)",np.sqrt(4*k*300*(2*np.pi)/(.001*1e6))),
        ("1m baseline at 1 Hz","quasistatic displacement for DM gradient scale","m",c_width*t/(2*np.pi)**2),
        ("lattice 0.3 nm separation","DM differential acceleration scale","m/s^2",c_width*t*.3e-9),
        ("1m continuum c_s=5000 m/s","illustrative DM strain scale","dimensionless",c_width*t/5000**2),
        ("87 amu","force for one atom at median absolute g","N",87*atomic_mass*holtsmark_quantile(.5)*g_h),
    ]
    table("detector_and_background.csv",("case","observable","units","value"),bg)
    table("conditional_dynamics.csv",("speed_m_s","impact_m","peak_m_s2","time_scale_s",
                                      "velocity_impulse_m_s","access_rate_per_s"),
          ((v,b,*flyby(1e-8,.4*GEV_CM3,b,v))
           for v in (.01,1,1000,220000) for b in (.01,1,100,1000)))


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout="constrained")
    spatial(ax.flat)
    benchmarks(ax.flat)
    fig.savefig(OUT/"granularity.png",dpi=115)
    plt.close(fig)


if __name__=="__main__":
    main()
