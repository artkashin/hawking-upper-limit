"""Radial Schrödinger–Poisson soliton and outgoing highest harmonics."""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.sparse import bmat, diags, eye
from scipy.sparse.linalg import spsolve


def potential(r, density):
    """Free-space radial Poisson integral with rectangular interior grid weights."""
    h = r[0]
    exterior = np.cumsum((density/r)[::-1])[::-1]-density/r
    return -h*(np.cumsum(density)/r+exterior)


@dataclass
class Core:
    r: np.ndarray
    u: np.ndarray
    energy: float
    field: np.ndarray
    residual: float

    @property
    def h(self):
        return self.r[0]

    def spectrum(self, count=2):
        """Nonzero modes via the positive part of L-, including potential response."""
        diag = 1/self.h**2 + self.field-self.energy
        off = np.full(len(diag)-1, -.5/self.h**2)
        evals, vecs = eigh_tridiagonal(diag, off)
        # Discard the phase mode. Solve sqrt(L-) L+ sqrt(L-) w = omega² w.
        lam, basis = evals[1:], vecs[:, 1:]
        root = basis*np.sqrt(lam)
        k = -self.h*np.outer(self.u, self.u)/np.maximum.outer(self.r, self.r)
        mat = np.diag(lam**2)+2*root.T@k@root
        vals, ws = eigh(mat, subset_by_index=[0, count-1])
        if min(vals) <= 0 or np.sqrt(max(vals)) >= -self.energy:
            raise ValueError("requested modes must be positive and below the edge")
        modes = []
        for omega, w in zip(np.sqrt(vals), ws.T):
            x = root@w
            # Reconstruct the phase component as well as the norm-orthogonal part.
            y = (basis@(lam*(basis.T@x))+2*k@x)/omega
            scale = np.copysign(np.sqrt(self.h*(x@x)), x[0])
            modes.append((omega, (x+y)/(2*scale), (x-y)/(2*scale)))
        return modes


def core(radius=72., step=.15, width=4.):
    """Free-space field, Dirichlet truncation of the exponentially small bound tail."""
    r = np.arange(1, round(radius/step))*step
    if len(r) < 20 or step <= 0 or width <= 0:
        raise ValueError("invalid grid or width")
    u = r*np.exp(-.5*(r/width)**2)
    u /= np.sqrt(step*(u@u))
    off = np.full(len(r)-1, -.5/step**2)
    field = potential(r, u*u)
    for _ in range(250):
        values, columns = eigh_tridiagonal(1/step**2+field, off, select="i", select_range=(0, 0))
        u = np.abs(columns[:, 0])/np.sqrt(step)
        updated = potential(r, u*u)
        error = np.max(abs(updated-field))
        if error < 2e-13:
            return Core(r, u, values[0], updated, error)
        field = updated
    raise ArithmeticError("ground state did not converge")


def outgoing_ratio(r, energy, distance=12):
    """Discrete Coulomb tail via backward ratios from a distant local outgoing wave."""
    h = r[0]
    n = len(r)
    end = int(distance*n)
    def coefficient(i):
        return 2-2*h*h*(energy+1/(i*h))

    c = coefficient(end)
    if -2 < c < 2 and energy > 0:
        ratio = np.exp(1j*np.arccos(c/2))
    elif c > 2 and energy < 0:
        ratio = 2/(c+np.sqrt(c*c-4))
    else:
        raise ValueError("tail insufficiently resolved or at threshold")
    for j in range(end, n, -1):
        ratio = 1/(coefficient(j)-ratio)
    return ratio


def harmonics(star, mode, distance=12):
    """First open harmonic, lower forced components and independent flux balance."""
    omega, first, second = mode
    r, u, e, h = star.r, star.u, star.energy, star.h
    n = len(r)
    one = eye(n, format="csc")
    d2 = diags([1., -2., 1.], [-1, 0, 1], shape=(n, n), format="csc")/h**2
    lap = d2.copy()
    lap[-1, -1] += 1/h**2  # zero derivative of r*Phi outside the source
    link = diags(u/r)
    a, b = {1: first}, {1: second}
    v = {1: potential(r, u*(first+second))}
    result = []
    for order in range(2, 9):
        indices = range(1, order)
        rho = sum(a[i]*b[order-i] for i in indices)
        va = sum(v[i]*a[order-i] for i in indices)
        vb = sum(v[i]*b[order-i] for i in indices)
        pos, neg = e+order*omega, e-order*omega
        def block(energy):
            op = (-.5*d2+diags(star.field)-energy*one).astype(complex).tocsc()
            ratio = outgoing_ratio(r, energy, distance)
            op[-1, -1] -= ratio/(2*h*h)
            return op, ratio

        plus, ratio = block(pos)
        minus, _ = block(neg)
        operator = bmat([[plus, None, link], [None, minus, link],
                         [-link, -link, lap]], format="csc")
        rhs = np.r_[-va, -vb, rho/r]
        sol = spsolve(operator, rhs)
        x, y, z = np.split(sol, 3)
        a[order], b[order], v[order] = x, y, z/r
        drive = u*potential(r, rho)
        work = 2*h*np.imag(np.vdot(x, va+drive)+np.vdot(y, vb+drive))
        current = np.imag(x.conj()*np.r_[x[1:], ratio*x[-1]])/h
        result.append(dict(order=order, energy=pos, flux=current[-1], work=work,
                           residual=max(abs(operator@sol-rhs)), current=current,
                           outward=x, inward_sideband=y))
        if pos > 0:
            return result
    raise ValueError("no open harmonic in truncation")


def time_check(star, mode, eps=.005, radius=240., dt=.1, periods=3):
    """Finite-time nonlinear initial-value check, independent of the outgoing solver."""
    from scipy.fft import dst
    omega, a, b = mode
    h = star.h
    r = np.arange(1, round(radius/h))*h
    if len(r) < len(a):
        raise ValueError("use at least the mode grid")
    state = np.pad(star.u+eps*(a+b), (0, len(r)-len(a))).astype(complex)
    state /= np.sqrt(h*np.vdot(state, state).real)
    dispersion = (1-np.cos(np.pi*np.arange(1, len(r)+1)/(len(r)+1)))/h**2
    phase = np.exp(-1j*dt*dispersion)
    stop = round(2*np.pi*periods/(dt*omega))
    cut = round(4/h)
    times = np.arange(stop+1)*dt
    history = np.empty((stop+1, 3))
    for j in range(stop+1):
        density = abs(state)**2
        field = potential(r, density)
        kinetic = .5*np.sum(abs(np.diff(np.r_[0., state, 0.]))**2)/h
        history[j] = (h*density[:cut].sum(), h*density.sum(), kinetic+.5*h*(density@field))
        if j != stop:
            state *= np.exp(-.5j*dt*field)
            state = dst(phase*dst(state, type=1, norm="ortho"), type=1, norm="ortho")
            state *= np.exp(-.5j*dt*potential(r, abs(state)**2))
    predicted = h*(star.u[:cut]@star.u[:cut]) + (
        2*eps*h*(star.u[:cut]@(a+b)[:cut])*np.cos(omega*times))
    return times, history, predicted
