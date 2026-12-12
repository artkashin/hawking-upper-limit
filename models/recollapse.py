"""Self-consistent QED2, classical collapse, open quantum evolution and cycle budgets."""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from models.collective_gravity import OutgoingLead


def discharge(times, length=160., spacing=.125, sigma=2., mu=1., cut=6.):
    """Vacuum-subtracted driven Schwinger model in 1+1. D is a smooth capacitor."""
    n = round(length/spacing)
    x = (np.arange(n)-n//2)*spacing
    k = 2*np.pi*np.fft.fftfreq(n, spacing)
    omega = np.hypot(mu, k)
    source = np.exp(-.5*(x/sigma)**2)
    static = mu*np.fft.fft(source)/omega**2
    phase = np.outer(times, omega)
    phi = (1-np.cos(phase))*static
    velocity = np.fft.ifft(omega*static*np.sin(phase), axis=1).real
    gradient = np.fft.ifft(1j*k*phi, axis=1).real
    electric = source - mu*np.fft.ifft(phi, axis=1).real
    density = (electric**2 + velocity**2 + gradient**2)/2
    current = -velocity*gradient
    left, right = n//2-round(cut/spacing), n//2+round(cut/spacing)
    return dict(center=electric[:, n//2], total=spacing*density.sum(axis=1),
                field=spacing*(electric**2).sum(axis=1)/2,
                interior=np.trapezoid(density[:, left:right+1], dx=spacing, axis=1),
                flux=current[:, right]-current[:, left])


def open_center(times, sigma=2., mu=1.):
    """Continuum Fourier integral for E(t,0), without periodic images."""
    def integrand(k):
        freq = np.hypot(mu, k)
        transform = sigma*np.sqrt(2/np.pi)*np.exp(-.5*(k*sigma)**2)
        return transform*(k*k+mu*mu*np.cos(freq*times))/freq**2
    return quad_vec(integrand, 0, np.inf, epsabs=1e-11, epsrel=1e-11)[0]


def pair_budget(parent, daughter, pairs, particle_mass, leftover_field, binding):
    """Balanced pairs and a stationary daughter. Energies share the same rest frame."""
    if pairs < 1 or pairs != int(pairs) or min(parent, daughter, particle_mass,
                                               leftover_field, binding) < 0:
        raise ValueError("nonnegative ledger and positive integral pair count required")
    total = parent-daughter-leftover_field+binding
    excess = total-2*pairs*particle_mass
    if excess < 0:
        return None
    return np.sqrt(excess*(total+2*pairs*particle_mass))/(2*pairs)


def dust_shell(mass, proper_mass, radius):
    """Ordinary exterior branch of a spherical dust shell with flat interior."""
    if min(mass, proper_mass, radius) <= 0 or radius <= 2*mass:
        raise ValueError("start outside the gravitational radius")
    if mass/proper_mass <= proper_mass/(2*radius):
        raise ValueError("wrong junction branch")
    speed_sq = (mass/proper_mass + proper_mass/(2*radius))**2 - 1
    if speed_sq < 0:
        raise ValueError("forbidden initial radius")
    turn = proper_mass**2/(2*(proper_mass-mass)) if mass < proper_mass else None
    return np.sqrt(speed_sq), turn


def roberts(p, u, v):
    """Regular incoming portion of the self-similar scalar solution, G=c=1."""
    if p <= 0 or v <= 0 or u >= min(0., (1-p)*v):
        raise ValueError("outside the selected regular patch")
    radius = .5*np.sqrt(((1-p)*v-u)*((1+p)*v-u))
    mass = -p*p*u*v/(8*radius)
    return radius, mass, ((1-p*p)*v-u)/(2*radius**2), (u-v)/(2*radius**2)


def leakage_logs(fractions):
    rates = np.asarray(fractions)
    if np.any(~np.isfinite(rates)) or np.any((rates < 0) | (rates > 1)):
        raise ValueError("each escape fraction must lie in [0,1]")
    with np.errstate(divide="ignore"):
        return np.cumsum(np.log1p(-rates))


@dataclass(frozen=True)
class Conversion:
    """Two interchangeable local configurations coupled to a physical half-line."""
    center: float = 3.
    hopping: float = .35
    couplings: tuple = (0., .55)

    @property
    def local(self):
        return np.array([[self.center, self.hopping], [self.hopping, self.center]])

    def finite(self, times, length, cut=18, initial=None):
        """Finite sections for pre-reflection tests. Times are uniform and start at zero."""
        if not (1 <= cut < length) or times[0] != 0 or not np.allclose(
                np.diff(times), times[1]-times[0]):
            raise ValueError("interior lead cut and uniform times from zero required")
        size = length+2
        h = diags([-np.ones(size-1), np.full(size, 3.), -np.ones(size-1)],
                  [-1, 0, 1], format="lil")
        h[:2, :2] = self.local
        for index, value in enumerate(self.couplings):
            h[index, 2] = h[2, index] = -value
        h = h.tocsr()
        psi = np.zeros(size, dtype=complex)
        psi[:2] = [1., 0.] if initial is None else initial
        states = expm_multiply(-1j*h, psi, start=0, stop=times[-1], num=len(times))
        acted = (h @ states.T).T
        local_energy = (states.conj()*acted).real
        right = cut+2
        left = right-1
        flux = (states[:, left].conj()*acted[:, right]
                + acted[:, left].conj()*states[:, right]).imag
        return dict(local=states[:, :2], norm=np.sum(abs(states)**2, axis=1),
                    energy=local_energy.sum(axis=1), outside=local_energy[:, right:].sum(axis=1),
                    current=flux, probability_out=np.sum(abs(states[:, right:])**2, axis=1))

    def spectral(self, times):
        """Infinite source spectral measure for initial G, resolving both local amplitudes.

        Equal links use the exact bright/dark split. The other cases use nonzero
        mixing and the second site coupled to the lead, with no embedded atom.
        """
        g, h = self.couplings
        if g == h:
            bright = OutgoingLead(self.center+self.hopping, coupling=np.sqrt(2)*g)
            a = bright.source_amplitude(times)
            b = np.exp(-1j*(self.center-self.hopping)*times)
            return np.column_stack(((a+b)/2, (a-b)/2)), [(self.center-self.hopping, .5)] + [
                (e, w/2) for e, w in bright.poles()]
        if g != 0 or h == 0 or self.hopping == 0:
            raise ValueError("spectral control needs equal links or a serial chain")
        lead = OutgoingLead(self.center)
        def density(energy):
            z = energy-self.center
            w = lead.surface_resolvent(energy)
            determinant = z*(z-h*h*w)-self.hopping**2
            column = np.array([z-h*h*w, self.hopping])/determinant
            return -column.imag/np.pi

        def integrand(energy):
            return np.exp(-1j*energy*times[:, None])*density(energy)

        amplitudes = quad_vec(integrand, *lead.band, epsabs=2e-11, epsrel=2e-11)[0]
        atoms = []
        # Eigenvalues of the matrix defect increase strictly on each exterior interval.
        def defect(energy):
            sigma = h*h*lead.surface_resolvent(energy).real
            return energy*np.eye(2)-self.local-np.diag([0., sigma])

        bound = 6+abs(self.center)+abs(self.hopping)+abs(h)
        for left, right in ((-bound, 1.), (5., bound)):
            for idx in range(2):
                def branch(energy):
                    return np.linalg.eigvalsh(defect(energy))[idx]

                if branch(left) < 0 < branch(right):
                    energy = brentq(branch, left, right, xtol=1e-14)
                    vector = eigh(defect(energy))[1][:, idx]
                    w = lead.surface_resolvent(energy)
                    weight = 1/(1+(vector[1]*h*w)**2/(1-w*w))
                    residue = weight*vector*vector[0]
                    atoms.append((energy, residue[0]))
                    amplitudes += np.exp(-1j*energy*times[:, None])*residue
        return amplitudes, sorted(atoms)

    def resonance(self):
        """Serial configuration, continue the upper lip near the band center."""
        from scipy.optimize import root
        g, h = self.couplings
        if g != 0 or h == 0 or self.hopping == 0:
            raise ValueError("use a serial chain")
        def equation(x):
            z = complex(*x)
            w = ((z-3)-1j*np.sqrt(4-(z-3)**2))/2
            y = z-self.center
            value = y*(y-h*h*w)-self.hopping**2
            return [value.real, value.imag]

        pole = root(equation, [self.center+self.hopping, -.1], tol=1e-12)
        if (not pole.success or np.linalg.norm(pole.fun) > 1e-11
                or pole.x[1] >= 0 or not 1 < pole.x[0] < 5):
            raise ArithmeticError("no verified lower-half-plane pole in the strip")
        return pole.x



def homogeneous_flow(times, field=1., charge=np.sqrt(np.pi)):
    """Massless homogeneous QED2. Count occupied crossings relative to kinetic vacuum."""
    mu = charge/np.sqrt(np.pi)
    electric = field*np.cos(mu*times)
    shift = charge*field*np.sin(mu*times)/mu
    return dict(electric=electric, pairs=abs(shift)/(2*np.pi),
                current=charge*shift/np.pi, matter=shift**2/(2*np.pi))
