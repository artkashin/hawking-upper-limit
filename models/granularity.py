"""Poisson gravity statistics. Sampling units have n=GM=1."""

import numpy as np
from scipy.constants import G, c, electron_volt
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gamma, spherical_jn

GEV_CM3 = 1e15*electron_volt/c**2
HOLTSMARK_A = 4*(2*np.pi)**1.5/15
HOLTSMARK_SCALE = HOLTSMARK_A**(2/3)
BALL = 4*np.pi/3


def scales(micrograms, density_gev_cm3):
    mass = micrograms*1e-9
    density = density_gev_cm3*GEV_CM3
    n = density/mass
    return n,n**(-1/3),G*mass*n**(2/3)*HOLTSMARK_SCALE,G*density


def nearest_cdf(r, n=1.):
    return -np.expm1(-n*BALL*np.asarray(r)**3)


def nearest_quantile(p, n=1.):
    return np.cbrt(-np.log1p(-np.asarray(p))/(n*BALL))


def nearest_mean(n=1.):
    return gamma(4/3)/(BALL*n)**(1/3)


def holtsmark_pdf(g):
    """Radial density in units g_H such that phi(k)=exp(-|k|^1.5)."""
    return 2*g/np.pi*quad(lambda q: q*np.exp(-q**1.5)*np.sin(q*g),0,28,
                           epsabs=1e-10,limit=400)[0]


def holtsmark_cdf(g):
    def integrand(q):
        return np.exp(-q**1.5)*g*(np.sinc(q*g/np.pi)-np.cos(q*g))
    return 2/np.pi*quad(integrand,0,28,epsabs=1e-10,limit=400)[0]


def holtsmark_quantile(p):
    return brentq(lambda g: holtsmark_cdf(g)-p,.00001,120,xtol=1e-9)


def stable_vectors(size, rng):
    """Independent exact sampler via positive-alpha stable Gaussian mixture."""
    a=.75
    u=rng.uniform(0,np.pi,size)
    w=rng.exponential(size=size)
    s=np.sin(a*u)/np.sin(u)**(1/a)*(np.sin((1-a)*u)/w)**((1-a)/a)
    return rng.normal(size=(size,3))*np.sqrt(2*s[:,None])


def nearest_acceleration_tail(g):
    """Exact nearest contribution survival for n=GM=1; total uses asymptotically."""
    return -np.expm1(-BALL/np.asarray(g)**1.5)


def tidal_cauchy():
    """Location and scale of trace-free spherical-limit T_zz for n=GM=1."""
    root=1/np.sqrt(3)
    def angular(x):
        a=3*x*x-1
        return a*np.log(abs(a)) if a else 0.
    shift = -4*np.pi/3*quad(angular,0,1,points=[root])[0]
    width = 8*np.pi**2/(9*np.sqrt(3))
    return shift,width


def field(points, location, detector_radius=0.):
    """Field from points on a uniform spherical test body or point sensor."""
    offset=points-np.asarray(location)
    radii=np.linalg.norm(offset,axis=-1)
    return np.sum(offset/np.maximum(radii,detector_radius)[:,None]**3,axis=0)


def shot_corr(r, radius, parallel):
    """Component covariance in n=GM=1, with uniform ball window."""
    def shape(x):
        window=3*spherical_jn(1,x)/x if x else 1.
        y=x*r/radius
        factor=(spherical_jn(0,y)+(-2 if parallel else 1)*spherical_jn(2,y))/3
        return window**2*factor
    return 8/radius*quad(shape,0,96,limit=1800,epsabs=2e-8)[0]


def periodic_corr(r, radius, box, kmax=28):
    """Discrete Fourier estimate of (Cparallel,Ctransverse), no k=0 mode."""
    levels=np.arange(-kmax,kmax+1)
    x,y,z=np.meshgrid(levels,levels,levels,indexing="ij")
    k2=(x*x+y*y+z*z).astype(float)
    k2[k2==0]=np.inf
    q=2*np.pi/box*np.sqrt(k2)
    q[x*x+y*y+z*z==0]=1.
    window=3*spherical_jn(1,q*radius)/(q*radius)
    factor=window**2*np.cos(2*np.pi/box*r*z)/k2**2
    return 4/box*np.array([np.sum(factor*z*z),np.sum(factor*x*x)])


def poisson_trials(trials, outer, radii, baselines, detector_radius, rng):
    """Nested Poisson spheres around midpoint, with explicit mean conventions."""
    accelerations=np.zeros((trials,len(radii),3))
    differences=np.zeros((trials,len(baselines),3))
    tidal=np.zeros(trials)
    nearest=np.full(trials,np.inf)
    pair_values=np.zeros((trials,2,3))
    for j in range(trials):
        count=rng.poisson(BALL*outer**3)
        direction=rng.normal(size=(count,3))
        distance=outer*np.cbrt(rng.random(count))
        unit=direction/np.linalg.norm(direction,axis=1)[:,None]
        points=unit*distance[:,None]
        terms=unit/distance[:,None]**2
        nearest[j]=min(distance,default=np.inf)
        for i,r in enumerate(radii):
            accelerations[j,i]=np.sum(terms[distance<r],axis=0)
        tidal[j]=np.sum((3*unit[:,2]**2-1)/distance**3)
        for i,length in enumerate(baselines):
            start=np.array([0,0,-length/2])
            end=-start
            differences[j,i]=field(points,end)-field(points,start)+BALL*(end-start)
        start=np.array([0,0,-.5])
        pair_values[j,0]=field(points,start,detector_radius)+BALL*start
        pair_values[j,1]=field(points,-start,detector_radius)-BALL*start
    return accelerations,differences,tidal,nearest,pair_values


def flyby(mass, density, impact, speed):
    """Ideal straight line; accelerations in inertial detector frame."""
    return G*mass/impact**2,impact/speed,2*G*mass/(impact*speed),density/mass*np.pi*impact**2*speed
