"""Exact kinematic domains and conditional geometric-gap experiments.

Use m_P, E_P, l_P, t_P and c=1. A fixed geometric gap is a test
postulate. It is not applied to the standard Hawking spectrum.
"""

import numpy as np


def quantum_energy_from_wavelength(wavelength):
    """E/E_P for the ordinary wavelength lambda/l_P, not reduced wavelength."""
    return 2*np.pi/np.asarray(wavelength)


def gap_coefficient(eta):
    if eta <= 0:
        raise ValueError("eta must be positive.")
    return np.pi/eta


def cluster_energy(parent, daughter, cluster_mass=0):
    """Rest-frame energy of an outgoing cluster with invariant mass w."""
    if parent <= 0 or min(daughter, cluster_mass) < 0 or daughter+cluster_mass > parent:
        raise ValueError("Kinematically inadmissible masses.")
    return ((parent-daughter)*(parent+daughter)+cluster_mass**2)/(2*parent)


def daughter_mass(parent, energy, net_momentum):
    """Return invariant mass left by an outgoing system."""
    if parent <= 0 or not 0 <= net_momentum <= energy <= parent:
        raise ValueError("Invalid parent or outgoing energy-momentum.")
    residual = parent-energy
    if net_momentum > residual:
        raise ValueError("The recoil daughter would be spacelike.")
    return np.sqrt((residual-net_momentum)*(residual+net_momentum))


def photon_daughter(parent, energy):
    """One final photon and an on-shell recoiling residual state."""
    if parent <= 0 or not 0 <= energy <= parent/2:
        raise ValueError("Single photon is outside recoil support.")
    return np.sqrt(parent*(parent-2*energy))


def admissible_band(parent, eta, emax=np.inf, channel="single"):
    """Test a per-photon 1/M gap in a single or equal opposite photon pair.

    For the pair this returns the energy of each photon. General multiparticle
    support must be evaluated using total energy and net momentum.
    """
    if parent <= 0 or emax <= 0 or channel not in {"single", "opposite_pair"}:
        raise ValueError("Invalid parameters.")
    return gap_coefficient(eta)/parent, min(emax, parent/2)


def crossing_mass(eta, emax=np.inf, *, individual=True, daughter_floor=0.):
    """Formal onset mass; nonempty continuum requires a positive band width.

    individual=False instead assumes one gap on total zero-net-momentum
    radiation energy. Emax then also refers to total outgoing energy.
    A nonzero daughter floor is an explicit comparison, not model dynamics.
    """
    if emax <= 0 or daughter_floor < 0:
        raise ValueError("Invalid cap or daughter floor.")
    a = gap_coefficient(eta)
    recoil_crossing = (np.sqrt(daughter_floor**2+2*a) if individual else
                       (daughter_floor+np.sqrt(daughter_floor**2+4*a))/2)
    return max(recoil_crossing, a/emax)


def absorbed_photon_mass(rest_mass, energy):
    """Invariant mass of parent plus incoming photon if completely captured."""
    if rest_mass <= 0 or energy < 0:
        raise ValueError("Invalid absorption kinematics.")
    return np.sqrt(rest_mass*(rest_mass+2*energy))


def merger_mass(first, second, loss_fraction):
    """Head-on, zero total recoil, classical area comparison only."""
    total = first+second
    lower = np.hypot(first,second)
    if min(first,second) <= 0 or not 0 <= loss_fraction <= 1:
        raise ValueError("Invalid merger comparison.")
    return total-loss_fraction*(total-lower)


def log_precursor(omega, kappa_u, kappa_a=1.):
    """Log omega_in for the ideal affine exponential map, shared units."""
    return np.log(omega)-np.log(kappa_a)+np.asarray(kappa_u)


def evaporation(initial, eta, rng, *, emax=np.inf, pair_probability=0.):
    """Conditional gap toy with unrestricted daughter states and no mass clipping.

    Uniform sampling inside the assumed band is illustrative, not Hawking.
    Returns (mass, radiated energy, radiated momentum, photon count) per step.
    """
    if initial <= 0 or not 0 <= pair_probability <= 1:
        raise ValueError("Invalid initial state or pair probability.")
    rows = [(initial,0.,0.,0)]
    while True:
        parent = rows[-1][0]
        if parent == 0:
            return rows
        low, high = admissible_band(parent,eta,emax)
        if high <= low:
            return rows
        photon = rng.uniform(low,high)
        if rng.random() < pair_probability:
            total = 2*photon
            rows.append((parent-total,total,0.,2))
        else:
            rows.append((photon_daughter(parent,photon),photon,photon,1))
