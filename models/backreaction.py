"""Classical null-expansion diagnostics and a quasi-static mass-loss proxy."""
import numpy as np


def expansions(compactness, direction):
    """Dimensionless r theta / 2 in ingoing/outgoing EF orientation."""
    f = (1 - np.asarray(compactness)) / 2
    if direction == "ingoing":
        return f, -np.ones_like(f)
    if direction == "outgoing":
        return np.ones_like(f), -f
    raise ValueError(f"Unknown direction: {direction}")


def shell_compactness(radius_over_initial_rs, remaining_mass_fraction=1):
    """Compactness of the exterior side of an outgoing spherical shell."""
    return remaining_mass_fraction / np.asarray(radius_over_initial_rs)


def adiabaticity(mu, a):
    """|d kappa/dt|/kappa^2 for d mu/d(t/t_P)=-a/mu^2."""
    return 4*a/np.asarray(mu)**2


def mass_proxy(time, initial_mass, a):
    """Closed-form solution before formal endpoint, in Planck units."""
    cubed = initial_mass**3 - 3*a*np.asarray(time)
    if np.any(cubed <= 0):
        raise ValueError("Outside the positive-mass branch of this proxy.")
    return np.cbrt(cubed)
