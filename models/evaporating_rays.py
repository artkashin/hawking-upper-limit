"""Two separate controls. Planck-normalized 4D budgets and large-N RST (lambda=1)."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.special import expit

from models.photon_budget import POWER_COEFF, moments
from models.photon_greybody import Greybody


def greybody_table():
    path = Path(__file__).resolve().parents[1]/"results/phase4/greybody.csv"
    return Greybody(np.loadtxt(path, delimiter=",", skiprows=1))


def crossing(x, grey):
    """Luminosity, invariant drift and an optional formal quasi-static integration."""
    if x <= 0:
        raise ValueError("mass must be positive")
    modes = ("blackbody", "schwarzschild", "truncated_blackbody",
             "truncated_greybody", "microcanonical", "recoil")
    values = {mode: moments(x, grey, mode) for mode in modes}
    fraction = 2*POWER_COEFF/x**2
    # Algebraic solution to dM/dt=-C/M² only while a positive root exists.
    integrated = -np.expm1(np.log1p(-3*fraction)/3) if 3*fraction < 1 else None
    return dict(canonical=fraction, integrated=integrated,
                radiation={m: 2*v.power for m, v in values.items()},
                drift={m: 2*v.mass_drift for m, v in values.items()})


def weak_area(excess, a):
    """Weak-coupling branch A>a of A-a-a log(A/a) = excess."""
    if a <= 0 or np.any(np.asarray(excess) <= 0):
        raise ValueError("exclude the critical line and its continuation")
    g = np.asarray(excess)/a
    t = g+np.sqrt(2*g)
    for _ in range(8):
        t -= ((t-g)-np.log1p(t))*(1+t)/t
    return a*(1+t)


@dataclass(frozen=True)
class Collapse:
    """Kruskal shocks (X_i, M_i) with no further infall. a=kappa/4."""
    shocks: tuple = ((1., 12.),)
    a: float = 1.

    def __post_init__(self):
        if self.a <= 0 or not self.shocks or any(min(x, m) <= 0 for x, m in self.shocks):
            raise ValueError("positive shocks and anomaly coefficient required")
        if tuple(sorted(self.shocks)) != self.shocks:
            raise ValueError("pulses must be ordered")
        mass = momentum = 0.
        for x, m in self.shocks:
            if momentum and np.log1p(momentum*x/self.a) >= mass/self.a:
                raise ValueError("incoming shock after the earlier endpoint")
            mass += m
            momentum += m/x

    @property
    def mass(self):
        return sum(m for _, m in self.shocks)

    @property
    def momentum(self):
        return sum(m/x for x, m in self.shocks)

    @property
    def end(self):
        z = self.mass/self.a
        return z + np.log(-np.expm1(-z))-np.log(self.momentum)

    def geometry(self, X, y):
        """Unshifted coordinates. Require regular branch and avoid the critical boundary."""
        X, y = np.broadcast_arrays(np.asarray(X, float), np.asarray(y, float))
        if np.any((X <= 0) | (y >= 0)):
            raise ValueError("invalid Kruskal coordinates")
        shift = sum((m/x)*np.maximum(0., X-x) for x, m in self.shocks)
        H = -X*y-self.a*np.log(-X*y)-shift
        return weak_area(H-self.a*(1-np.log(self.a)), self.a)

    def radiation(self, u):
        """Post-pulse asymptotic affine time. No terminal matching added."""
        if np.any(np.asarray(u) >= self.end):
            raise ValueError("state after critical line is unspecified")
        logz = np.asarray(u)+np.log(self.momentum)
        p = expit(logz)
        loss = self.a*(np.logaddexp(0., logz)+p)
        return self.a*p*(2-p), self.mass-loss

    def tube(self, u, B):
        """Post-pulse fields on v-u=log B. v=log X and y=-P-exp(-u)."""
        u, B = np.broadcast_arrays(np.asarray(u, float), np.asarray(B, float))
        if np.any(B <= 0) or np.any(B*np.exp(u) < self.shocks[-1][0]):
            raise ValueError("sample only the post-pulse region")
        a = self.a
        flux, bondi = self.radiation(u)
        logz = u+np.log(self.momentum)
        q = expit(-logz)
        gap = B-a-a*np.log(B/a)+self.mass-a*np.logaddexp(0., logz)
        A = weak_area(gap, a)
        # theta_i = d_i log A. sigma = (v-u-log A)/2 is the metric exponent.
        plus, minus = (B-a)/(A-a), (-B+a*q)/(A-a)
        sv, su = (1-plus)/2, (-1-minus)/2
        svv = -(B-A*plus**2)/(2*(A-a))
        suu = -(B-a*q*(1-q)-A*minus**2)/(2*(A-a))
        tvv = 4*a*(svv-sv**2)
        tuu = 4*a*(suu-su**2)+flux
        # Finite frame on these timelike lines. Positive sign is outward.
        return dict(area=A, plus=plus, minus=minus, Tuu=tuu, Tvv=tvv,
                    local=(tuu-tvv)*A/B, flux=flux, bondi=bondi, gap=gap)

    def evolve(self, u, B0, B1, steps):
        """Integrate the null constraint in v along escaping characteristics by midpoint."""
        if B0 <= self.a or B1 <= B0 or steps < 1:
            raise ValueError("need increasing exterior surfaces and positive steps")
        start = self.tube(u, B0)
        gap = start["gap"].copy()
        h = np.log(B1/B0)/steps
        # H_v = B-a. Reconstruct the physical dilaton without subtracting large X*y.
        for i in range(steps):
            gap += h*(B0*np.exp((i+.5)*h)-self.a)
        return weak_area(gap, self.a)

    def advance_tube(self, times, B):
        """RK4 for (A, ray slope q, Bondi energy), with exact data only at first cut."""
        if B < self.a or np.any(np.diff(times) <= 0) or times[-1] >= self.end:
            raise ValueError("use ordered exterior cuts before the endpoint")
        start = self.tube(times[0], B)
        data = np.empty((len(times), 3))
        data[0] = start["area"], expit(-times[0]-np.log(self.momentum)), start["bondi"]

        def rhs(state):
            A, q, _ = state
            if A <= self.a:
                raise ArithmeticError("critical branch reached")
            return np.array([-self.a*(1-q)*A/(A-self.a), -q*(1-q), -self.a*(1-q*q)])

        for i, dt in enumerate(np.diff(times)):
            y = data[i]
            k1 = rhs(y)
            k2 = rhs(y+dt*k1/2)
            k3 = rhs(y+dt*k2/2)
            k4 = rhs(y+dt*k3)
            data[i+1] = y+dt*(k1+2*k2+2*k3+k4)/6
        return data


def radiating_exterior(r, t, mass, coefficient=POWER_COEFF, duration=100.):
    """4D outgoing Vaidya control outside R=3 M0. The luminosity law is input."""
    r = np.asarray(r, float)
    if mass <= 0 or np.any(r < 3*mass) or min(coefficient, duration) <= 0:
        raise ValueError("use positive data in the exterior only")
    if 3*coefficient*duration >= mass**3:
        raise ValueError("the assumed evolution must remain mass positive")
    retarded = t-r
    elapsed = np.clip(retarded, 0., duration)
    log_ratio = np.log1p(-3*coefficient*elapsed/mass**3)/3
    emitted = -mass*np.expm1(log_ratio)
    enclosed = mass-emitted
    luminosity = np.where((retarded > 0) & (retarded < duration),
                          coefficient/enclosed**2, 0.)
    return dict(enclosed=enclosed, emitted=emitted, flux=luminosity,
                plus=2/r, minus=-(1-2*enclosed/r)/r)
