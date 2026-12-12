"""Phase 22. Distinct controls for Unruh stress, Maxwell scattering and trapping."""
from dataclasses import dataclass
from math import comb

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.special import wrightomega
from sympy import Poly, Rational, symbols

from models.photon_greybody import Greybody
from models.photon_budget import moments

BETA = 1/(368640*np.pi**2)
# xi, k3,...,k7 in Abdolrahimi, Page & Tzounis below Eq. 85 and Visser Eq. 71.
FITS = {
    "Maxwell-2018": (-1248, 81.80, -770.42, 65.38, -942.18, 0),
    "Maxwell-2017": (-1248, 114.62, -1186.24, 1393.96, -2537.42, 652.20),
    "scalar-2018": (96, .2524, 25.5439, -57.6663, 37.6172, 0),
    "scalar-Visser": (96, 0, 26.5652, -59.0214, 38.2068, 0),
}


def stress(z, coefficients):
    """Static-frame components divided by beta*z²/[(1-z)M⁴]. Also accepts rationals."""
    xi, k3, k4, k5, k6, k7 = coefficients
    flux = xi/20+k3/4-k5/24-k6/20-k7/20
    trace = xi*z**4*(1-z)
    transverse = (1-z)*z*(k3+z*(k4+z*(k5+z*(k6+z*k7))))
    # Recompute the luminosity from the supplied pressure coefficients.
    radial_null = (k3*z*(z-2)+k5*z**3*(4-3*z)/6
                   +(xi-k6)*z**4*(4*z-5)/5+k7*z**5*(6-5*z)/5)
    energy = (radial_null+2*flux+2*transverse-trace)/2
    pressure = radial_null+2*flux-energy
    return energy, pressure, transverse, flux, radial_null


def projection(z, cosine, coefficients):
    rho, radial, tangential, flux, _ = stress(z, coefficients)
    return rho+radial*cosine**2+tangential*(1-cosine**2)-2*flux*cosine


def bernstein(expr, variable, degree):
    """Exact power to Bernstein conversion on [0,1]."""
    poly = Poly(expr.cancel(), variable)
    if poly.degree() > degree:
        raise ValueError("degree too small")
    return [sum(poly.nth(j)*comb(i, j)/comb(degree, j) for j in range(i+1))
            for i in range(degree+1)]


def certificate(name):
    z, t = symbols("z t")
    coeff = [Rational(str(c)) for c in FITS[name]]
    rho, _, p, flux, q = stress(z, coeff)
    return dict(luminosity_factor=str(flux),
                minus_Q_over_z=list(map(str, bernstein(-q/z, z, 5))),
                minus_tangent_inner=list(map(str, bernstein(-(rho+p).subs(z, (2+t)/3), t, 6))))


def thermal_channels(limit, table):
    """Per-mode incident weight is a reference current at the horizon end of the ODE."""
    if not 1 <= limit <= table.shape[1]-2:
        raise ValueError("electromagnetic multipoles start at one")
    incident = limit*(limit+2)/(384*np.pi)
    partial = table.copy()
    partial[:, -1] = partial[:, 1:limit+1]@(2*np.arange(1, limit+1)+1)
    escaped = moments(1., Greybody(partial), "schwarzschild").power
    return incident, escaped


def potential(q, ell):
    y = wrightomega(q-1)
    return ell*(ell+1)*y/(1+y)**3


@dataclass
class Packet:
    center: float = .4
    width: float = 7.
    ell: int = 1

    def forecast(self, table):
        """Energy-weighted frequency control, using Phase 4 stationary scattering."""
        x = np.linspace(-2., 2., 16001)
        weight = x**2*np.exp(-2*self.width**2*(x-self.center)**2)
        match = PchipInterpolator(np.log(table[:, 0]), np.log(table[:, self.ell]))
        f = np.maximum(abs(x), table[0, 0])
        transmitted = np.minimum(1., np.exp(match(np.log(f))))
        transmitted *= (abs(x)/f)**(2*self.ell+2)
        return np.trapezoid(weight*transmitted, x)/np.trapezoid(weight, x)

    def wave(self, step=.1, boundary=330., stop=210.):
        """Leapfrog in Schwarzschild tortoise units. Initially right-moving complex pulse."""
        if step <= 0 or boundary < stop+105 or self.width <= 0 or self.ell < 1:
            raise ValueError("unresolved domain")
        n = round(boundary/step)
        q = np.arange(-n, n+1)*step
        dt = step/2
        times = np.arange(round(stop/dt)+1)*dt
        V = potential(q, self.ell)
        shape = (q+75)
        u = np.exp(-.25*(shape/self.width)**2+1j*self.center*shape)
        velocity = (shape/(2*self.width**2)-1j*self.center)*u

        def accel(field):
            return np.diff(field, 2)/step**2-V[1:-1]*field[1:-1]

        u[[0, -1]] = 0.
        prev = u.copy()
        prev[1:-1] += -dt*velocity[1:-1]+.5*dt**2*accel(u)
        left, right = n-round(20/step), n+round(40/step)
        detectors = np.array([left, right])
        signed = np.empty((len(times), 2))
        returning = np.empty(len(times))
        energies = []
        for j in range(len(times)):
            nxt = np.zeros_like(u)
            nxt[1:-1] = 2*u[1:-1]-prev[1:-1]+dt**2*accel(u)
            du = (nxt[detectors]-prev[detectors])/(2*dt)
            slope = (u[detectors+1]-u[detectors-1])/(2*step)
            signed[j] = -(du.conj()*slope).real
            returning[j] = abs(du[0]+slope[0])**2/4
            if j % 200 == 0 or j == len(times)-1:
                energies.append(.5*step*(np.sum(abs((nxt-u)/dt)**2)
                               + np.vdot(np.diff(u), np.diff(nxt)).real/step**2
                               + np.vdot(u*V, nxt).real))
            prev, u = u, nxt
        return dict(time=times, signed=signed/energies[0], returning=returning/energies[0],
                    energy_error=max(abs(np.array(energies)/energies[0]-1)))


def shell_crossing(m, outgoing, incoming, radius):
    """Four Schwarzschild wedges, before mass m includes outgoing shell energy."""
    gap = radius-2*m
    if not 0 < outgoing <= m or incoming < 0 or gap <= 0:
        raise ValueError("need a regular initially expanding ray and a physical budget")
    change = 2*outgoing*incoming/gap
    return dict(exchange=change, after=m-outgoing+incoming+change,
                exterior=m+incoming, outgoing_jump=outgoing-change,
                trapped=gap < 2*incoming)


def capture_threshold(time, flux, fraction, delay=0., stride=1):
    """Positive return control. Integrate the last escaping ray backwards.

    tau=v/(2m), y=R/(2m)-1. Accretion ends in a stationary exterior.
    Input flux is a finite profile on the chosen time interval.
    """
    if (fraction <= 0 or np.any(flux < 0) or delay < 0 or stride < 1
            or not np.all(np.diff(time) > 0)):
        raise ValueError("positive infall, ordered time and nonnegative delay required")
    t = time[::stride]-time[0]+delay
    f = flux[::stride]
    if not np.isclose(t[-1], time[-1]-time[0]+delay) or not max(f) > 0:
        raise ValueError("include the last sample and nonzero pulse")
    profile = PchipInterpolator(t, f)
    primitive = profile.antiderivative()
    total = primitive(t[-1])
    def weight(x):
        return primitive(np.clip(x, t[0], t[-1]))/total

    # Integrate y/fraction for accuracy even with very weak pulses.
    def rhs(x, z):
        return (z-weight(x))/(2*(1+fraction*z))

    result = solve_ivp(rhs, (t[-1], 0.), [1.], method="DOP853", rtol=2e-10,
                       atol=2e-12, max_step=.2, dense_output=True)
    if not result.success:
        raise ArithmeticError(result.message)
    # Integrate both analytic bounds over the SAME interpolated profile.
    nodes, weights = np.polynomial.legendre.leggauss(6)
    half = np.diff(t)[:, None]/2
    points = t[:-1, None]+half*(1+nodes)
    measure = half*weights*profile(points)/total

    def bound(scale):
        return fraction*np.sum(measure*np.exp(-points/(2*scale)))

    return dict(threshold=fraction*result.y[0, -1], linear=bound(1.), upper=bound(1+fraction),
                v=t, ray=fraction*result.sol(t)[0], marginal=fraction*weight(t))


def optical_budget(name, z0, mass):
    """First-order radial calculation on the reference geometry, affine dR/dlambda=1."""
    from scipy.integrate import quad
    if mass <= 0 or not 0 < z0 < 1:
        raise ValueError("outside starting sphere and positive mass required")
    def integrand(z):
        return stress(z, FITS[name])[-1]/(z*(1-z)**2)
    return 16*np.pi*BETA*quad(integrand, 0, z0, epsabs=1e-11, epsrel=1e-11)[0]/mass**2


def outgoing_history(time, flux, fraction, initial):
    """Forward test rays for the independently specified ingoing Vaidya control."""
    if initial <= 0 or fraction <= 0 or np.any(flux < 0) or not np.any(flux > 0):
        raise ValueError("use a positive return profile and initially expanding ray")
    primitive = PchipInterpolator(time, flux).antiderivative()
    total = primitive(time[-1])
    def rhs(x, z):
        return (z-primitive(x)/total)/(2*(1+fraction*z))
    def hit(x, z):
        return z[0]-primitive(x)/total
    hit.terminal = True
    hit.direction = -1
    result = solve_ivp(rhs, (time[0], time[-1]), [initial/fraction], events=hit,
                       method="DOP853", rtol=2e-10, atol=2e-12, max_step=.2)
    if not result.success:
        raise ArithmeticError(result.message)
    return dict(hit=float(result.t_events[0][0]) if result.status == 1 else None,
                end_gap=fraction*result.y[0, -1])
