"""Conditional threshold-crossing and coagulation in units M_c=1 and c=1."""

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad

from models.photon_budget import occupation


class SpectralKernel:
    """Conditional recoil photon-energy sampler, not a physical rate.

    Off a positive-mass grid interpolate inverse CDFs in log parent mass.
    Integrate in x=omega*r_s/c, where x <= m_planck^2 by single-photon recoil.
    """

    def __init__(self, greybody, cutoff_planck, mode, resolution=256):
        self.parents = np.linspace(0, np.log(64), resolution)
        self.quantiles = np.linspace(0, 1, resolution*2+1)
        self.inverse = []
        self.greybody = greybody
        self.cutoff_planck = cutoff_planck
        self.mode = mode
        for parent in np.exp(self.parents):
            m = parent*cutoff_planck
            upper = min(m*m, 6.)
            x = upper*np.linspace(0,1,resolution*3+1)[1:]
            geometry = x*x if mode == "ideal_thermal" else greybody(x)
            if mode == "microcanonical":
                n = np.arange(1.,257.)[:,None]
                # Apply the entropy weight to the invariant recoiling daughter
                # after an effective n*energy removal in one collinear cluster.
                # This gives Delta S = -4 pi n x; a conditional prescription.
                available = n*x <= m*m
                population = np.sum(np.where(available,np.exp(-4*np.pi*n*x),0),axis=0)
            else:
                population = occupation(x)
            x = np.r_[0.,x]
            cumulative = cumulative_trapezoid(np.r_[0.,geometry*population],x,initial=0)
            self.inverse.append(np.interp(self.quantiles,cumulative/cumulative[-1],x/(m*m)))
        self.inverse = np.array(self.inverse)

    def remaining_ratio(self, parents, u):
        logm = np.log(parents)
        if np.any((logm < 0)|(logm > self.parents[-1])):
            raise ValueError("Spectral kernel evaluated outside compiled parent range.")
        p = logm/self.parents[-1]*(len(self.parents)-1)
        q = u*(len(self.quantiles)-1)
        i = np.minimum(p.astype(int),len(self.parents)-2)
        j = np.minimum(q.astype(int),len(self.quantiles)-2)
        t, w = p-i, q-j
        first = (1-w)*self.inverse[i,j]+w*self.inverse[i,j+1]
        second = (1-w)*self.inverse[i+1,j]+w*self.inverse[i+1,j+1]
        argument = 1-((1-t)*first+t*second)
        return np.sqrt(np.maximum(0.,argument))


def unsupported_canonical_fraction(parent, cutoff_planck, greybody):
    """Fraction of unrestricted canonical number beyond single-photon recoil."""
    def weight(x):
        return greybody(x)*occupation(x)
    limit = (parent*cutoff_planck)**2
    if limit >= 7:
        return 0.  # Outside the chosen numerical spectral range; document.
    loss = quad(weight,limit,7,epsabs=1e-12)[0]
    return loss/quad(weight,1e-10,7,epsabs=1e-11)[0]


def response(mass, profile, exponent=1.):
    """Toy hazard; exact zero below or at the independently chosen gate."""
    m=np.asarray(mass)
    x=np.maximum(m-1,0.)
    if profile == "step":
        return (m>1).astype(float)
    if profile == "power":
        return x**exponent/(1+x**exponent)
    if profile == "narrow":
        return -np.expm1(-x/.04)
    raise ValueError(profile)


def evaporation(initial, kernel, rng, *, spectral=None, onset="step",
                onset_exponent=1., disappearance=0., max_steps=50000):
    """Return terminal mass, jump count and time in arbitrary hazard units.

    Positive mass outcomes are not clipped at either end of the stable interval.
    An explicitly enabled disappearance channel emits a balanced radiation state.
    """
    masses=np.atleast_1d(np.asarray(initial,dtype=float)).copy()
    if np.any(masses<0) or not 0 <= disappearance <= 1:
        raise ValueError("Invalid masses or terminal probability.")
    waits=np.zeros_like(masses)
    jumps=np.zeros(masses.size,dtype=int)
    indices=np.flatnonzero(masses>1)
    for _ in range(max_steps):
        if indices.size == 0:
            return masses,jumps,waits
        parents=masses[indices]
        waits[indices]+=rng.exponential(size=indices.size)/response(parents,onset,onset_exponent)
        jumps[indices]+=1
        # Reverse uniform orientation keeps 0 out of the endpoint law.
        u=1.-rng.random(indices.size)
        if kernel == "recoil_uniform":
            ratio = np.sqrt(u)
        elif kernel == "collective_uniform":
            ratio = u
        elif kernel == "inverse_mass_gap":
            ratio = np.sqrt(u*(1-parents**-2))
        elif kernel == "fixed_fraction":
            ratio = np.full_like(u,.73)
        elif kernel in {"ideal_thermal","grey_thermal","microcanonical"} and spectral is not None:
            ratio = spectral.remaining_ratio(parents,u)
        else:
            raise ValueError(kernel)
        if disappearance:
            # One extra, explicit terminal atom, only in the turn-on region.
            vanish = (parents<1.4)&(rng.random(indices.size)<disappearance)
            ratio = np.where(vanish,0.,ratio)
        masses[indices]=parents*ratio
        indices=indices[masses[indices]>1]
    raise ArithmeticError("Iteration limit reached; no endpoint inferred.")


def cm_energy(m1,m2,cm_momentum):
    """Total incoming energy for two opposite momenta in the CM frame."""
    return np.hypot(m1,cm_momentum)+np.hypot(m2,cm_momentum)


def merger_outcome(energy,prompt_radiation,recoil=0.):
    """Invariant mass from the CM four-momentum after prompt radiation."""
    if not 0 <= recoil <= prompt_radiation or energy-prompt_radiation < recoil:
        raise ValueError("Radiation and daughter must both be future causal.")
    rest_energy=energy-prompt_radiation
    return np.sqrt((rest_energy-recoil)*(rest_energy+recoil))


def pair_kernel(a,b,kernel):
    """Relative hazards, not astrophysical merger rates or cross sections."""
    total=a+b
    if kernel == "constant":
        return np.ones_like(total)
    if kernel == "geometric":
        # R proportional to total for a Schwarzschild-area proxy.
        return total**2
    if kernel == "focusing":
        # A mass-dependent relative-speed proxy; at fixed v its shape coincides
        # with geometric for R proportional to total.
        speed=total**(-.35)
        return total**2*speed*(1+4/speed**2)
    if kernel == "product":
        return a*b
    raise ValueError(kernel)


def evolve_population(initial,kernel,rng,*,event_limit=150,absorption=0.,disappearance=0.):
    """Finite Gillespie model at unit effective volume with mass-only bookkeeping.

    The population assumes retained products rejoin the reservoir at rest.
    Report final-state kinetic+radiation energy as an energy sink after each
    cascade. No geometric cut sets the microscopic probability of merger.
    """
    m=np.array(initial,dtype=float)
    initial_mass=np.sum(m)
    external,prompt,post,time=0.,0.,0.,0.
    rows=[(0,time,"initial",len(m),initial_mass,external,prompt,post,0.,False)]
    for event in range(1,event_limit+1):
        a,b=np.triu_indices(len(m),1)
        rates=pair_kernel(m[a],m[b],kernel)
        sum_pairs=np.sum(rates)
        total=sum_pairs+absorption*len(m)
        if total<=0:
            break
        time+=rng.exponential()/total
        if rng.random()*total<sum_pairs:
            i=np.searchsorted(np.cumsum(rates),rng.random()*sum_pairs,side="right")
            first,second=m[a[i]],m[b[i]]
            # Head-on, zero total recoil, classical benchmark area bracket.
            start=first+second
            radiation=.25*(start-np.hypot(first,second))
            excited=merger_outcome(start,radiation)
            prompt+=radiation
            m=np.delete(m,[a[i],b[i]])
            kind="merge"
        else:
            i=rng.integers(len(m))
            start=m[i]
            energy=.55
            external+=energy
            excited=cm_absorption(start,energy)
            # Kinetic recoil remains in the external reservoir after reset.
            post+=start+energy-excited
            m=np.delete(m,i)
            kind="absorb"
        end=evaporation(excited,"recoil_uniform",rng,disappearance=disappearance)[0][0]
        post+=excited-end
        if end>0:
            m=np.append(m,end)
        residual=initial_mass+external-prompt-post-np.sum(m)
        rows.append((event,time,kind,len(m),np.sum(m),external,prompt,post,residual,excited>1))
    return m,rows


def cm_absorption(mass,energy):
    """Invariant mass after rest-frame capture of one massless quantum."""
    return np.sqrt(mass*(mass+2*energy))
