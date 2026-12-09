"""Phase 5 dimensional, relativistic, and transition-sector diagnostics."""

import numpy as np
from scipy.linalg import expm
from scipy.constants import G, c, hbar
from sympy import Matrix

# Columns are dimensions of G, c, hbar in the kg, m, s basis.
CONSTANTS = Matrix([[-1, 0, 1], [3, 1, 2], [-2, -1, -1]])
DIMENSIONS = {
    "energy": (1, 2, -2), "length": (0, 1, 0), "time": (0, 0, 1),
    "momentum": (1, 1, -1), "force": (1, 1, -2), "power": (1, 2, -3),
    "energy_density": (1, -1, -2), "energy_per_length": (1, 1, -2),
    "energy_per_area": (1, 0, -2), "transfer_density": (1, -1, -3),
    "energy_per_geometric_four_volume": (1, -2, -2),
    "energy_per_time_cubed": (1, 2, -5), "action": (1, 2, -1),
    "action_density_geometric": (1, -2, -1),
    "curvature": (0, -2, 0), "curvature_squared": (0, -4, 0),
    "spatial_stress_gradient": (1, -2, -2), "temporal_stress_gradient": (1, -1, -3),
    "mass_per_volume": (1, -3, 0),
}


def natural_scale(dimensions):
    """Exact powers in (G, c, hbar) order and numeric SI magnitude."""
    exponents = CONSTANTS.inv()*Matrix(dimensions)
    exponents = tuple(exponents)
    magnitude = np.prod([constant**float(power)
                         for constant,power in zip((G,c,hbar),exponents,strict=True)])
    return exponents, magnitude


ETA = np.diag([-1., 1., 1., 1.])


def null_stress(density):
    """Plane radiation stress with k=(1,1,0,0) in c=1 coordinates."""
    k = np.array([1.,1.,0.,0.])
    return density*np.outer(k,k)


def energy_density(stress, observer):
    lower = ETA@observer
    return lower@stress@lower


def plane_diamond(duration, density):
    """Minkowski diamond with timelike tip separation T; c=1.

    A uniform null beam crosses a diamond anchored in the supplied rest frame.
    Positive throughput counts one entry; signed boundary energy is zero.
    """
    volume4 = np.pi*duration**4/24
    entry = density*np.pi*duration**3/6
    return volume4, entry, 0., entry/volume4


def schwarzschild(mu):
    """Geometric ratios in Planck units, radius cubed convention."""
    return dict(energy=mu, radius=2*mu, crossing=2*mu, peeling=4*mu,
                energy_per_length=.5, energy_per_crossing=.5,
                energy_per_area=1/(4*mu), energy_per_volume=1/(8*mu**2),
                stored_density_proxy=1/(32*mu**3), curvature_squared=.75/mu**4)


def transfer_ratio(mu, energy, radius_factor=1, duration_factor=1, shape_factor=1):
    """Q/Q_P under explicitly chosen V=shape_factor*(radius_factor*r_s)^3."""
    return energy/(32*mu**4*radius_factor**3*duration_factor*shape_factor)


def critical_mass(coefficient, exponent, threshold=1):
    """Crossing of coefficient * mu^exponent = threshold; None if scale-free."""
    if coefficient <= 0 or threshold <= 0:
        raise ValueError("Coefficient and threshold must be positive.")
    return None if exponent == 0 else (threshold/coefficient)**(1/exponent)


def admissible_fraction(mu, threshold=1, **geometry):
    """Largest fraction of total rest energy passing a per-event ceiling."""
    return min(1., threshold/transfer_ratio(mu, mu, **geometry))


def dynamics(q, time, policy, threshold=1):
    """A two-state resonance with alternate coupling rules, hbar=1.

    Both states carry the same bare total energy: a source loses energy that
    its radiation state gains. The q-dependent multiplier is a hypothesis.
    """
    if policy == "smooth":
        coupling = 1/(1+q)
    elif policy == "hard":
        coupling = float(q <= threshold)
    elif policy == "standard":
        coupling = 1.
    else:
        raise ValueError(policy)
    return np.sin(coupling*time)**2


def three_state_transition(time, coupling=.35, protect=False):
    """Relay at fixed total bare energy. Basis i, intermediate, final.

    Direct i-to-final generator entry is zero in either case. Protecting the
    entire initial sector removes its only generator edge exactly.
    """
    h = np.array([[0.,coupling,0.],[coupling,0.,coupling],[0.,coupling,0.]])
    if protect:
        p = np.diag([1.,0.,0.])
        h = p@h@p + (np.eye(3)-p)@h@(np.eye(3)-p)
    u = expm(-1j*time*h)
    return abs(u[:,0])**2, h


def collective_transfer(mu, energy, count, **geometry):
    """Compare equal soft shares, overlapping share sum, and disjoint windows."""
    if count < 1:
        raise ValueError("The particle count must be positive.")
    total = transfer_ratio(mu, energy, **geometry)
    return total/count, total, total/count
