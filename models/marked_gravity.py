"""Marked Poisson gravity and finite-moment inverse counterexamples."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import linprog
from sympy import Matrix, Rational

from models.granularity import BALL, HOLTSMARK_A, HOLTSMARK_SCALE, tidal_cauchy


@dataclass(frozen=True)
class MassMarks:
    """Finite quadrature/empirical measure with total mass density rho in model units."""
    masses: np.ndarray
    probabilities: np.ndarray
    rho: float = 1.

    def moment(self, power):
        return self.rho*(self.probabilities@self.masses**power)/(self.probabilities@self.masses)

    def effective(self):
        return (self.moment(1.5)/self.rho)**2,self.moment(2)/self.rho

    def holtsmark_scale(self):
        return HOLTSMARK_SCALE*self.moment(1.5)**(2/3)

    def characteristic(self,k):
        return np.exp(-HOLTSMARK_A*self.moment(1.5)*np.abs(k)**1.5)


def power_law_moment(slope, power, upper=1., rho=1.):
    """Analytic (possibly infinite) moment for f(m)=C*m^(-slope) on (0,upper)."""
    if slope>=2 or upper<=0:
        raise ValueError("Positive finite mass density needs slope < 2 and upper > 0.")
    if power+1<=slope:
        return np.inf
    return rho*(2-slope)/(power+1-slope)*upper**(power-1)


def indistinguishable_pair():
    """Exact nullspace for n,rho,I_3/2,I_2, differing maximal occupied mass."""
    roots=[Rational(x,5) for x in range(1,6)]
    matrix=Matrix([[t**p for t in roots] for p in (0,2,3,4)])
    v=matrix.nullspace()[0]
    if v[-1]<0:
        v=-v
    masses=np.array([float(t*t) for t in roots])
    weights=np.array(v,dtype=float).ravel()
    positive,negative=np.maximum(weights,0.),np.maximum(-weights,0.)
    return (MassMarks(masses[positive>0],positive[positive>0]/sum(positive)),
            MassMarks(masses[negative>0],negative[negative>0]/sum(negative)))


def interval_constraints(marks, support):
    """Find a nonnegative measure matching the supplied moment data on a grid."""
    powers=(0,1,1.5,2)
    a=np.asarray([support**p for p in powers])
    b=np.asarray([marks.moment(p) for p in powers])
    result=linprog(np.zeros(len(support)),A_eq=a,b_eq=b,bounds=(0,None),method="highs")
    return result


def direct_poisson(marks,trials,radius,detector_radius,rng):
    """Monte Carlo at a single point with specified spherical detector kernel, G=1."""
    output=np.zeros((trials,5))
    for j in range(trials):
        count=rng.poisson(BALL*radius**3*marks.moment(0))
        distance=radius*np.cbrt(rng.random(count))
        unit=rng.normal(size=(count,3))
        unit=unit/np.linalg.norm(unit,axis=1)[:,None]
        m=rng.choice(marks.masses,p=marks.probabilities,size=count)
        raw=np.sum(unit*(m/distance**2)[:,None],axis=0)
        tide=np.sum(m*(3*unit[:,2]**2-1)/distance**3)
        smooth=np.sum(m*unit[:,2]*distance/np.maximum(distance,detector_radius)**3)
        output[j]=(*raw,tide,smooth)
    return output


def theory(marks,detector_radius):
    loc,width=tidal_cauchy()
    return (marks.holtsmark_scale(),loc*marks.rho,width*marks.rho,
            8*np.pi/5*marks.moment(2)/detector_radius)


def reach_expectation(marks,local_mass_unit,density,threshold,kind):
    """Expected snapshot hits in ideal point sensor reach, SI."""
    from scipy.constants import G
    if kind == "acceleration":
        return BALL*(G/threshold)**1.5*density*np.sqrt(local_mass_unit)*marks.moment(1.5)/marks.rho
    if kind == "principal_tide":
        return BALL*2*G/threshold*density
    raise ValueError(kind)
