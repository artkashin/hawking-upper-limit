"""Competing energy-conserving event channels with current-rest-frame clocks."""

import numpy as np
from scipy.integrate import cumulative_trapezoid

from models.photon_budget import density_kernel, moments


def sample_fraction(mu, greybody, mode, rng):
    ceiling = .5 if mode == "recoil" else 1.
    upper = min(ceiling, 7/(2*mu**2))
    f = upper*np.linspace(0, 1, 1201)
    # Both canonical greybody kernels have a removable zero in the IR.
    density = np.r_[0., density_kernel(mu, f[1:], greybody, mode)]
    cdf = cumulative_trapezoid(density, f, initial=0)
    return np.interp(rng.random()*cdf[-1], cdf, f)


def channel_rates(mu, greybody, pair_weight, max_rate, max_power):
    single = moments(mu, greybody, "recoil")
    # The zero-net-momentum pair has the model's total shell-energy law.
    pair = moments(mu, greybody, "truncated_greybody")
    rates = np.array([(1-pair_weight)*single.number, pair_weight*pair.number])
    event_rate = np.sum(rates)
    photon_rate = rates @ [1, 2]
    power = (1-pair_weight)*single.power + pair_weight*pair.power
    factor = min(1., max_rate/event_rate, max_power/power)
    drift = (1-pair_weight)*single.mass_drift + pair_weight*pair.mass_drift
    return factor*rates, factor*photon_rate, factor*power, factor*drift


def trajectory(initial, floor, greybody, rng, *, pair_weight=0.,
               max_rate=np.inf, max_power=np.inf, dead_time=0., max_events=500):
    """Stop at a reported numerical floor or event budget, never at an assumed remnant."""
    if not 0 < floor < initial or not 0 <= pair_weight <= 1:
        raise ValueError("Invalid masses or channel weight.")
    if max_rate <= 0 or max_power <= 0 or dead_time < 0:
        raise ValueError("Expected positive caps and nonnegative dead time.")
    time, mass = 0., initial
    rows = [(0, time, mass, 0, 0., 0.)]
    for event in range(1, max_events+1):
        rates, _, _, _ = channel_rates(
            mass, greybody, pair_weight, min(max_rate, 1/dead_time if dead_time else np.inf), max_power)
        time += dead_time + rng.exponential(max(0., 1/np.sum(rates)-dead_time))
        pair = rng.random()*np.sum(rates) >= rates[0]
        f = sample_fraction(mass, greybody, "truncated_greybody" if pair else "recoil", rng)
        radiation = f*mass
        momentum = 0. if pair else radiation
        daughter = mass*(1-f) if pair else mass*np.sqrt(1-2*f)
        rows.append((event, time, daughter, 2 if pair else 1, radiation, momentum))
        mass = daughter
        if mass <= floor:
            return rows, "numerical_floor"
    return rows, "event_budget"


