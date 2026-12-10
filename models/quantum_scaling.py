"""Phase 16 controls for scale breaking, EFT validity and spectral changes."""

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import k0, k1


EULER_GAMMA = float(np.euler_gamma)


def action_dilation(scale):
    """Weights of the 4D bulk actions Lambda, R, R² and R³ at fixed couplings."""
    if scale <= 0:
        raise ValueError("a dilation must be positive")
    return scale**4, scale**2, 1.0, scale**-2


def physical_log(q, mu, coefficient_at_reference, beta, reference=1.0):
    """A matched local term plus a nonlocal logarithm in Euclidean kinematics."""
    if min(q, mu, reference) <= 0:
        raise ValueError("the scales must be positive")
    local = coefficient_at_reference + 2*beta*np.log(mu/reference)
    nonlocal_part = beta*np.log((q/mu)**2)
    return local, nonlocal_part, local + nonlocal_part


def local_cubic_epsilon(mass, c6=1.0):
    """Calmet–Kuipers local cubic contribution in unreduced Planck mass units."""
    if mass <= 0:
        raise ValueError("the ADM mass must be positive")
    return 5*np.pi*c6/mass**4


def cubic_metric(x, epsilon):
    """The two first-order metric coefficient polynomials, as functions of r/(2GM)."""
    x = np.asarray(x, dtype=float)
    if np.any(x <= 0):
        raise ValueError("use a positive areal radius")
    baseline = 1 - 1/x
    leading = epsilon/x**7
    return baseline + leading, baseline + (54*x - 49)*leading/5


def cubic_horizon_observables(mass, c6=1.0):
    """Local contributions at first order in epsilon, with no horizon search."""
    epsilon = local_cubic_epsilon(mass, c6)
    return 1 - epsilon, 1 + 2*epsilon/5


def cubic_validity(mass, c6=1.0, lower=0.75, upper=1.25):
    """Conservative interval bounds only for the displayed local cubic terms."""
    if not 0 < lower < 1 < upper:
        raise ValueError("the comparison interval must bracket the simple GR root")
    epsilon = abs(local_cubic_epsilon(mass, c6))
    coefficient = max(abs(54*lower-49), abs(54*upper-49))
    derivative_coefficient = max(abs(343-324*lower), abs(343-324*upper))
    value_bound = epsilon*max(1.0, coefficient/5)/lower**7
    derivative_bound = epsilon*max(7.0, derivative_coefficient/5)/lower**8
    sign_margin = min(1/lower-1, 1-1/upper)
    slope_margin = 1/upper**2
    curvature_in_planck_units = np.sqrt(12)/(2*mass*lower)**2
    return value_bound, derivative_bound, sign_margin, slope_margin, curvature_in_planck_units


def naive_cubic_f_roots(epsilon):
    """Zeros of the first truncated coefficient treated as exact, a negative control."""
    return positive_real_roots([1, -1, 0, 0, 0, 0, 0, epsilon])


def positive_real_roots(coefficients):
    return sorted(float(z.real) for z in np.roots(coefficients)
                  if z.real > 1e-10 and abs(z.imag) < 1e-7*max(1, abs(z.real)))


def euclidean_propagator(z):
    """One-scale toy spin-two factor with z=p_E²/Λ², up to normalization."""
    return 1/(z*(1+z)), 1/z - 1 + z


def improved_metric(x, p, prescription, gamma=4.5):
    """RG improvement with k matched across prescriptions at the reference horizon.

    x=r/L, p=2G0*M/L, and L=xi*sqrt(omega*G0), with all radii positive.
    The four k choices give the same leading ADM asymptotics.
    """
    x = np.asarray(x, dtype=float)
    if p <= 0 or np.any(x <= 0) or gamma < 0:
        raise ValueError("positive mass and radius, and nonnegative distance parameter are required")
    if prescription == "areal":
        running_term = x**-2
    elif prescription == "curvature":
        running_term = p/x**3
    elif prescription == "distance":
        a = gamma/2
        running_term = (x + a*p)/((1+a)*x**3)
    elif prescription == "saturating":
        denominator = x**2+p**2
        running_term = 1/denominator + 2*p**2/denominator**2
    else:
        raise ValueError(f"unknown scale prescription {prescription}")
    return 1 - p/(x*(1+running_term))


def improved_horizons(p, prescription, gamma=4.5):
    """Positive roots of the algebraic horizon equations of the ansatz only."""
    if p <= 0 or gamma < 0:
        raise ValueError("positive mass and nonnegative distance parameter are required")
    if prescription == "areal":
        coefficients = [1, -p, 1]
    elif prescription == "curvature":
        coefficients = [1, -p, 0, p]
    elif prescription == "distance":
        a = gamma/2
        coefficients = [1, -p, 1/(1+a), a*p/(1+a)]
    elif prescription == "saturating":
        coefficients = [1, -p, 2*p**2+1, -2*p**3, p**4+3*p**2, -p**5]
    else:
        raise ValueError(f"unknown scale prescription {prescription}")
    return positive_real_roots(coefficients)


def distance_critical_mass(gamma):
    """Dimensionless p and horizon x for the normalized distance prescription."""
    if gamma < 0:
        raise ValueError("the distance parameter must be nonnegative")
    a = gamma/2
    ratio = (1-3*a + np.sqrt((3*a-1)**2+16*a))/4
    p = np.sqrt((ratio+a)/((1+a)*ratio**2*(1-ratio)))
    return p, p*ratio


def matched_response(z):
    """Positive-pole Euclidean responses agreeing through first order near z=0."""
    return 2/(z+2), 0.25/(z+1) + 2.25/(z+3)


def matched_metric_profiles(x, p):
    """Two kinematic metric profiles with the same leading large-radius powers."""
    x = np.asarray(x, dtype=float)
    if np.any(x <= 0) or p <= 0:
        raise ValueError("use a positive radius and mass")
    regular_core = x**2/(1+x**2)**1.5
    short_distance_term = 1/(x*(1+x**2)**3)
    return 1-p*regular_core, 1-p*(regular_core+short_distance_term)


def two_center_edge(kappa_reference):
    if kappa_reference <= 0:
        raise ValueError("a positive matched binding wavenumber is required")
    return 2*np.exp(-EULER_GAMMA)/kappa_reference


def two_center_eigenvalues(separation, kappa_reference):
    """Negative eigenvalues of two identical renormalized 2D contact centers.

    Eigenvalues are in units hbar²/(2m)=1. A threshold resonance is omitted
    from the actual eigenvalues, because its tail is not square-integrable.
    """
    if separation <= 0:
        raise ValueError("the two centers must be distinct")
    edge = two_center_edge(kappa_reference)

    def defect(kappa, symmetry):
        return np.log(kappa/kappa_reference) - symmetry*k0(kappa*separation)

    base = kappa_reference
    upper = 2*base
    while defect(upper, 1) < 0:
        upper *= 2
    even = brentq(defect, base, upper, args=(1,), xtol=2e-15, rtol=2e-14)
    if separation <= edge:
        return -even**2, None
    # For very small arguments, the separate logarithms cancel. On the lower
    # bracket avoid that cancellation by using the exact endpoint limit.
    small_limit = np.log(edge/separation)

    def odd_defect(kappa):
        return small_limit if kappa == 0 else defect(kappa, -1)

    odd = brentq(odd_defect, 0, base, xtol=2e-15, rtol=2e-14)
    return -even**2, -odd**2


def odd_defect_slope(kappa, separation):
    return 1/kappa - separation*k1(kappa*separation)


def cutoff_matched_coupling(cutoff, kappa):
    if min(cutoff, kappa) <= 0:
        raise ValueError("positive cutoff and matched binding wavenumber are required")
    return 4*np.pi/np.log1p((cutoff/kappa)**2)


def cutoff_binding_integral(cutoff, kappa):
    return quad(lambda p: p/(2*np.pi*(p*p+kappa*kappa)), 0, cutoff,
                epsabs=1e-12, epsrel=1e-12)[0]


def mass_and_geometry_measure(lower, upper, geometry_weights, a, b):
    """Product spectral measure of multiplication mass and a discrete commuting operator."""
    if not 0 < lower < upper or b < a:
        raise ValueError("require ordered intervals and a positive mass band")
    weights = np.asarray(geometry_weights, dtype=float)
    if np.any(weights < 0) or not np.isclose(weights.sum(), 1):
        raise ValueError("geometry probabilities must be nonnegative and normalized")
    interval_weight = max(0, min(b, upper)-max(a, lower))/(upper-lower)
    return weights*interval_weight


def cubic_test_field_observables(x, epsilon, ell=1):
    """Kretschmann scalar and minimal massless scalar barrier in Schwarzschild units.

    Return the background and first-order values of K*r_s^4 and V*r_s^2.
    Areal radii are held fixed and the frequency convention is normalized at infinity.
    """
    if x <= 1 or ell < 0:
        raise ValueError("a fixed exterior point and nonnegative angular index are required")
    f0 = 1 - 1/x
    d0 = 1/x**2
    f1 = x**-7
    sum1 = (54*x - 44)/(5*x**7)
    grad_sum1 = (-324*x + 308)/(5*x**8)
    angular = ell*(ell+1)/x**2
    k0 = 12/x**6
    k1 = -72*(24*x-25)/(5*x**12)
    v0 = f0*(angular + d0/x)
    v1 = angular*f1 + (d0*sum1 + f0*grad_sum1)/(2*x)
    return k0, k0 + epsilon*k1, v0, v0 + epsilon*v1


def cubic_light_ring(epsilon):
    """First-order x=r/r_s and critical impact length in units of r_s."""
    return 1.5 - (32/81)*epsilon, (3*np.sqrt(3)/2)*(1 - (64/729)*epsilon)
