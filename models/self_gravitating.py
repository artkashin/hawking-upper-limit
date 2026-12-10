"""Phase 15 Einstein–Klein–Gordon equilibria and reduced spectral controls."""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad, solve_bvp, solve_ivp
from scipy.optimize import brentq
from scipy.special import erf


# The regular-centre conditions on f' and m/r agree with the singular matrix.
CENTRE_MATRIX = np.diag([0.0, -2.0, -1.0, 0.0])


def star_rhs(radius, state):
    """Regular part of the spherical EKG equations in the report's variables."""
    field, gradient, mass_over_radius, lapse_ratio = state
    radial_metric = 1 - 2*mass_over_radius
    local_frequency_sq = np.exp(2*lapse_ratio)
    ratio_over_radius = np.divide(mass_over_radius, radius, out=np.zeros_like(radius), where=radius > 0)
    density = (1 + local_frequency_sq)*field**2 + radial_metric*gradient**2
    radial_pressure = (local_frequency_sq - 1)*field**2 + radial_metric*gradient**2
    connection = (2*ratio_over_radius - 2*radius*field**2) / radial_metric
    return np.array([
        gradient,
        (1 - local_frequency_sq)*field/radial_metric - connection*gradient,
        radius*density,
        -(ratio_over_radius + radius*radial_pressure)/radial_metric,
    ])


@dataclass(frozen=True)
class BosonStar:
    central_field: float
    mass: float
    frequency: float
    charge: float
    radius_99: float
    max_compactness: float
    outer_radius: float
    rms_residual: float
    tail_fraction: float
    profile: object


def _seed(radius, central_field, previous):
    if previous is None:
        length = 1.35/np.sqrt(central_field)
        z = radius/length
        field = central_field*np.exp(-z**2)
        enclosed = erf(np.sqrt(2)*z) - 2*np.sqrt(2/np.pi)*z*np.exp(-2*z**2)
        metric = np.divide(1.7*np.sqrt(central_field)*enclosed, radius,
                           out=np.zeros_like(radius), where=radius > 0)
        return np.array([field, -2*radius*field/length**2, metric,
                         central_field*(2/np.sqrt(1 + z**2) - 0.8)])

    old_field = previous.central_field
    length_scale = np.sqrt(central_field/old_field) if max(central_field, old_field) < 0.035 else 1.0
    scaled_radius = radius*length_scale
    seed = previous.profile.sol(np.minimum(scaled_radius, previous.outer_radius))
    exterior = scaled_radius > previous.outer_radius
    old_metric, old_ratio = previous.profile.y[2:, -1]
    seed[:2, exterior] = 0
    seed[2, exterior] = previous.mass/scaled_radius[exterior]
    seed[3, exterior] = old_ratio + 0.5*np.log((1 - 2*old_metric)/(1 - 2*seed[2, exterior]))
    seed[0] *= central_field/old_field
    seed[1] *= central_field/old_field*length_scale
    seed[2:] *= length_scale**2
    return seed


def solve_boson_star(central_field, *, previous=None, outer_radius=None, tolerance=8e-9, tail="robin"):
    """Follow the nodeless mini-boson star branch in units G = mu = 1.

    For continuation, pass a nearby accepted nodeless equilibrium as previous.
    Dirichlet is an alternate distant boundary check, not a physical wall.
    """
    if central_field <= 0 or tolerance <= 0 or tail not in {"robin", "dirichlet"}:
        raise ValueError("positive field and tolerance, and a supported outer condition are required")
    outer = max(28.0, 12/np.sqrt(central_field)) if outer_radius is None else float(outer_radius)
    if outer <= 0:
        raise ValueError("outer radius must be positive")
    inner = min(0.35*outer, 14.0)
    radius = np.r_[np.linspace(0, inner, 160, endpoint=False), np.linspace(inner, outer, 110)]

    def boundary(left, right):
        omega_sq = np.exp(2*right[3])*(1 - 2*right[2])
        # A regular extension outside the admissible range is only for Newton trial iterates.
        decay = np.sqrt(max(1 - omega_sq, 1e-14))
        residual = right[0] if tail == "dirichlet" else right[1] + (decay + 1/outer)*right[0]
        return np.array([left[0] - central_field, left[1], left[2], residual])

    solution = solve_bvp(star_rhs, boundary, radius, _seed(radius, central_field, previous),
                         S=CENTRE_MATRIX, tol=tolerance, max_nodes=14000)
    if not solution.success:
        raise RuntimeError(f"EKG solve failed at central field {central_field}: {solution.message}")
    dense_radius = np.linspace(0, outer, 2001)
    field, _, compact_mass, _ = solution.sol(dense_radius)
    compactness = float(2*np.max(compact_mass))
    mass = float(outer*solution.y[2, -1])
    frequency = float(np.exp(solution.y[3, -1])*np.sqrt(1 - 2*solution.y[2, -1]))
    if not (0 < compactness < 1 and 0 < frequency < 1 and np.min(field) > -central_field*1e-8):
        raise RuntimeError(f"EKG solution is outside the nodeless bound branch at {central_field}")

    def charge_density(r):
        f, _, ratio, u = solution.sol(r)
        return 2*r**2*np.exp(u)*f**2/np.sqrt(1 - 2*ratio)

    charge = quad(charge_density, 0, outer, epsabs=8e-11, epsrel=8e-10, limit=200)[0]
    radius_99 = brentq(lambda r: r*solution.sol(r)[2] - 0.99*mass, 0, outer)
    return BosonStar(central_field, mass, frequency, charge, radius_99, compactness,
                     outer, float(np.max(solution.rms_residuals)), float(abs(solution.y[0, -1])/central_field),
                     solution)


def boundary_oscillator_mode(detuning, coupling, gap):
    """Unique below-continuum eigenvalue Omega^2 of an oscillator plus KG half-line."""
    if gap <= 0 or coupling == 0:
        raise ValueError("a positive field mass and a nonzero boundary interaction are required")

    def defect(decay):
        return decay**3 + (detuning - gap**2)*decay - coupling**2

    maximum_decay = max(1.0, np.sqrt(abs(detuning) + gap**2) + abs(coupling) + 1)
    decay = brentq(defect, 0, maximum_decay, xtol=2e-14)
    eigenvalue = gap**2 - decay**2
    oscillator_weight = 1/(1 + coupling**2/(2*decay**3))
    return eigenvalue, decay, oscillator_weight


def outgoing_field_flux(frequency, gap, boundary_amplitude=1.0):
    """Cycle-averaged flux of the outgoing or evanescent KG tail at fixed drive."""
    frequency = np.asarray(frequency)
    return 0.5*frequency*np.sqrt(np.maximum(frequency**2 - gap**2, 0))*abs(boundary_amplitude)**2


def width_energy(radius, inverse_square=1.0, inverse_radius=1.0, attraction=0.28):
    """Gaussian width energy with Newtonian binding and attractive local quartic term."""
    return inverse_square/radius**2 - inverse_radius/radius - attraction/radius**3


def width_equilibria(inverse_square=1.0, inverse_radius=1.0, attraction=0.28):
    discriminant = inverse_square**2 - 3*inverse_radius*attraction
    if discriminant <= 0:
        raise ValueError("two nondegenerate widths require a positive discriminant")
    root = np.sqrt(discriminant)
    return (inverse_square - root)/inverse_radius, (inverse_square + root)/inverse_radius


def evolve_width(radius, velocity, duration=60.0, minimum_radius=0.15):
    """Reduced conservative width dynamics with a stop before singular focusing."""
    def flow(_t, state):
        width, velocity = state
        force = 2/width**3 - 1/width**2 - 3*0.28/width**4
        return velocity, force

    def focusing(_t, state):
        return state[0] - minimum_radius

    focusing.terminal = True
    focusing.direction = -1
    return solve_ivp(flow, (0, duration), [radius, velocity], events=focusing, dense_output=True,
                     method="DOP853", max_step=0.2, rtol=2e-10, atol=1e-12)
