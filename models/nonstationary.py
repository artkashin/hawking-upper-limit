"""One right-moving conformal scalar, in-vacuum, c=hbar=1 for numerics."""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import cumulative_simpson, simpson
from scipy.special import expit, loggamma


@dataclass(frozen=True)
class RayMap:
    u: np.ndarray
    p: np.ndarray
    slope: np.ndarray
    kappa: np.ndarray
    rate: np.ndarray

    @property
    def flux(self):
        return (self.kappa**2 + 2*self.rate)/(48*np.pi)

    @property
    def epsilon(self):
        return np.divide(
            np.abs(self.rate), self.kappa**2,
            out=np.full_like(self.kappa, np.nan), where=self.kappa != 0,
        )


def smooth_step(u, start, end):
    """Quintic switch and its first derivative."""
    x = np.clip((u-start)/(end-start), 0, 1)
    return x**3*(10 + x*(-15 + 6*x)), 30*x**2*(1-x)**2/(end-start)


# Each tuple gives (start, end, change in peeling). The sum of changes is zero.
SCENARIOS = {
    "increasing": [(0., 4., .55), (4., 5., -.55)],
    "saturating": [(0., 1., .42), (4., 5., -.42)],
    "rapid_decrease": [(0., 1., .6), (2., 2.3, -.6)],
    "finite_evaporation": [(0., 1., .3), (2., 3., .35), (3., 4., -.65)],
    "stationary_remnant_proxy": [(0., 1., .42), (3., 5., -.42)],
    "horizonless_return": [(0., 1., .42), (2., 3., -.84), (4., 5., .42)],
}


def prescribed_map(name, steps_per_unit):
    """Compact acceleration with affine tails; no hard frequency switch."""
    u = np.linspace(-1, 6, 7*steps_per_unit+1)
    kappa, rate = np.zeros_like(u), np.zeros_like(u)
    if name == "mobius_segment":
        rise, rise_rate = smooth_step(u, 0, 1)
        fall, fall_rate = smooth_step(u, 3, 4)
        window = rise-fall
        kappa = 2*window/(u+2)
        rate = 2*(rise_rate-fall_rate)/(u+2) - 2*window/(u+2)**2
    else:
        for start, end, change in SCENARIOS[name]:
            value, derivative = smooth_step(u, start, end)
            kappa += change*value
            rate += change*derivative
        # The exact compact tails are zero; remove roundoff from sums.
        end = SCENARIOS[name][-1][1]
        kappa[u >= end] = 0
    slope = np.exp(-cumulative_simpson(kappa, x=u, initial=0))
    p = cumulative_simpson(slope, x=u, initial=0)
    return RayMap(u, p, slope, kappa, rate)


def logistic_map(u, early_slope, late_slope, sharpness):
    """Analytic asymptotically affine benchmark."""
    p = early_slope*u + (late_slope-early_slope)*np.logaddexp(0, sharpness*u)/sharpness
    switch = expit(sharpness*u)
    slope = early_slope + (late_slope-early_slope)*switch
    second = (late_slope-early_slope)*sharpness*switch*(1-switch)
    third = sharpness*(1-2*switch)*second
    kappa = -second/slope
    return RayMap(u, p, slope, kappa, kappa*kappa-third/slope)


def beta(ray, omega, incoming):
    """Acceleration-integral Bogoliubov coefficient for affine tails.

    Integrate over u with the inertial tails already removed analytically.
    A truncated noncompact ray must have negligible omitted acceleration.
    """
    incoming = np.asarray(incoming)[:, None]
    phase = omega*ray.u + incoming*ray.p
    derivative = omega + incoming*ray.slope
    return (-1j*np.sqrt(omega*incoming[:, 0])/(2*np.pi)
            * simpson(-ray.kappa*ray.slope*np.exp(-1j*phase)/derivative**2,
                      x=ray.u, axis=1))


def logistic_beta_squared(omega, incoming, early_slope, late_slope, sharpness):
    """Beta-function evaluation of the logistic map, for distinct slopes."""
    a = (omega+early_slope*incoming)/sharpness
    b = (omega+late_slope*incoming)/sharpness
    integral = (loggamma(-1j*a) + loggamma(1j*b) - loggamma(1j*(b-a))
                - np.log(sharpness))
    return omega/(4*np.pi**2*incoming)*np.exp(2*integral.real)


def soft_coefficient(early_slope, late_slope):
    """Limit of omega*dN/domega for affine tails with compact acceleration."""
    log_ratio = np.log(early_slope/late_slope)
    if abs(log_ratio) < 1e-4:
        return (log_ratio**2/6 - log_ratio**4/360)/(4*np.pi**2)
    return (log_ratio/np.tanh(log_ratio/2)-2)/(4*np.pi**2)
