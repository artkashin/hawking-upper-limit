"""Phase 23. Separate conformal, stochastic, flat-space and far-field controls."""
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.special import gammaincc, ndtr, roots_legendre, spherical_jn


def _nodes(order, end):
    if order < 2 or end <= 0:
        raise ValueError("use positive interval and quadrature order >= 2")
    x, w = roots_legendre(order)
    return end*(1+x)/2, end*w/2


def relative_noise(fields, width):
    """Standard deviation of pi*T_sigma divided by a=N/48 in the matter convention."""
    if fields <= 0 or width <= 0:
        raise ValueError("positive central charge and width required")
    return np.sqrt(96/fields)/width**2


def slope_laws(fields, width):
    """One chiral Gaussian average in the affine vacuum. No joint law assumed."""
    r = relative_noise(fields, width)
    alpha = fields/24
    return dict(relative_sd=r, exact=gammaincc(alpha, alpha*(1+width**2/2)),
                gaussian=ndtr(-1/r), cantelli=r**2/(1+r**2),
                forbidden_gaussian_mass=ndtr(-np.sqrt(alpha)))


def frequency_nodes(width, order=96):
    """Quadrature of the real symmetrized unit-variance chiral covariance."""
    if width <= 0:
        raise ValueError("positive width required")
    x, w = _nodes(order, 12.)
    return x/width, w*x**3*np.exp(-x*x/2)/2


def chiral_corr(lag, width, order=96):
    k, w = frequency_nodes(width, order)
    return np.cos(np.asarray(lag)[..., None]*k)@w


def response(time, width, order=96):
    """Mode coefficients of integral_0^t exp(-s) Z_sigma(s) ds and its derivative."""
    k, w = frequency_nodes(width, order)
    exponent = -1+1j*k
    z = np.asarray(time)[..., None]*exponent
    return (np.expm1(z)/exponent*np.sqrt(w), np.exp(z)*np.sqrt(w))


def crossing_bounds(fields, width, margin, end=4., order=96, time_order=256):
    """Pointwise lower bound and Rice downcrossing upper bound, by quadrature."""
    if margin <= 0 or end <= 0:
        raise ValueError("start outside and use a positive interval")
    r = relative_noise(fields, width)
    t, w = _nodes(time_order, end)
    a, b = response(t, width, order)
    var = np.sum(abs(a)**2, axis=1)
    cov = np.sum((a.conj()*b).real, axis=1)
    slope = cov/var
    residual = np.sqrt(np.sum(abs(b-slope[:, None]*a)**2, axis=1))
    mean = margin-np.expm1(-t)
    sd = r*np.sqrt(var)
    pdf = lambda x: np.exp(-x*x/2)/np.sqrt(2*np.pi)
    # Condition on S=0. Use a projection to avoid cancelling nearby variances.
    cond_mean = np.exp(-t)-slope*mean
    cond_sd = r*residual
    y = cond_mean/cond_sd
    speed = np.maximum(0., cond_sd*pdf(y)-cond_mean*ndtr(-y))
    rice = np.dot(w, pdf(mean/sd)/sd*speed)
    point = ndtr(-mean/sd)
    arg = np.argmax(point)
    at_end = np.linalg.norm(response(end, width, order)[0])
    terminal = ndtr(-(margin-np.expm1(-end))/(r*at_end))
    return dict(lower=max(point[arg], terminal), upper=min(1., rice),
                expected_down=rice, fixed_end=terminal)


def first_passage(fields, width, margins, samples=32768, seed=2301,
                  steps=256, end=4., order=96):
    """Gaussian surrogate only. Same normal draws for all margins and nested grids."""
    margins = np.asarray(margins, dtype=float)
    if (margins.ndim != 1 or len(margins) == 0 or min(margins) <= 0 or steps % 4
            or samples <= 0 or steps < 4 or end <= 0):
        raise ValueError("positive margins and sample size, nested time grids required")
    rng = np.random.default_rng(seed)
    t = np.linspace(0., end, steps+1)
    modes, _ = response(t, width, order)
    design = relative_noise(fields, width)*np.column_stack((modes.real, modes.imag)).T
    counts = np.zeros((len(margins), 3), dtype=int)
    paths = {}
    for start in range(0, samples, 1024):
        # S(t) = margin - drop(t). Only the first crossing is physical in this control.
        drop = rng.standard_normal((min(1024, samples-start), 2*order))@design+np.expm1(-t)
        for j, stride in enumerate((4, 2, 1)):
            maxima = np.max(drop[:, ::stride], axis=1)
            counts[:, j] += (maxima[:, None] > margins).sum(axis=0)
        if start == 0:
            for label, i in [("largest_drop", np.argmax(maxima)), ("first", 0)]:
                paths[label] = drop[i].copy()
    return counts, t, paths


# Hu and Roura, Appendix B. Units hbar=c=1, one conformal massless scalar.
SPECTRAL = 1/(1440*np.pi*(2*np.pi)**4)


def screen_variance(a, b, w):
    """Minkowski T_vv, u=t-x, v=t+x. Gaussian standard deviations a,b,w,w."""
    if min(a, b, w) <= 0:
        raise ValueError("all widths must be positive")
    gamma = w*w/(a*b)

    def integrand(angle):
        return (1-.5*np.sin(2*angle)**2)*(-np.expm1(-3*np.log1p(2*gamma*np.sin(2*angle))))

    # Fold about pi/4, resolve the boundary layer near zero for wide screens.
    splits = np.geomspace(.25/gamma, np.pi/4, 12)[:-1] if gamma > 1 else None
    value = quad(integrand, 0, np.pi/4, epsabs=1e-14, epsrel=2e-11, points=splits)[0]
    return 4*np.pi*SPECTRAL*value/(a*b**5*w**2)


def angular_mode(q, x):
    """Spin-two axisymmetric coefficient at |p|R=x and |p|/omega=q."""
    return ((4*q*q/3)*spherical_jn(0, x)-2j*q*spherical_jn(1, x)
            -(1-q*q/3)*spherical_jn(2, x))


def sphere_variance(radius, duration, order=256):
    """Fixed-radius angular mean of T_kk for k=(1,n), smeared over Minkowski time."""
    if radius < 0 or duration <= 0:
        raise ValueError("nonnegative radius and positive duration required")
    x, wx = _nodes(order, 10.)
    q, wq = _nodes(order, 1.)
    amp = angular_mode(q, (radius/duration)*x[:, None]*q)
    value = np.dot(wx*x**7*np.exp(-x**2), abs(amp)**2@(wq*q**2))
    return 8*np.pi*SPECTRAL*value/duration**8


def far_photons(table, multipoles=9, panels=8):
    """Long-time photon energy cumulants per time in M=1 units at infinity."""
    if not 1 <= multipoles <= table.shape[1]-2 or panels < 2:
        raise ValueError("invalid mode range or quadrature order")
    grid = table[:, 0]
    x, w = _nodes(panels, 1.)
    edges = np.r_[0., grid]
    samples = (edges[:-1, None]+np.diff(edges)[:, None]*x).ravel()
    weight = (np.diff(edges)[:, None]*w).ravel()
    x = np.maximum(samples, grid[0])
    moment = np.zeros(6)
    for ell in range(1, multipoles+1):
        fit = PchipInterpolator(np.log(grid), np.log(table[:, ell]))
        transmission = np.minimum(1., np.exp(fit(np.log(x))))*(samples/x)**(2*ell+2)
        incident = 1/np.expm1(4*np.pi*samples)
        n = transmission*incident
        # Each frequency bin and helicity is an independent geometric mode here.
        freq = samples/2
        moment += (2*ell+1)/(2*np.pi)*np.array(
            [weight@term for term in (n, freq*n, freq**2*n, freq**2*n*(1+n),
                                       np.log1p(n), freq**2*n*(1-transmission)*incident)])
    return dict(zip(("rate", "power", "shot", "variance_rate", "zero_exponent",
                     "return_cross_rate"), moment))


def oscillator_control(fields, width, margin, active=1., time=.3):
    """Same covariance as Gaussian response. One random frequency per history.

    Inactive histories are identically zero. Active histories have uniform phase.
    The fixed time probability gives a lower bound for ever crossing by this time.
    """
    if not 0 < active <= 1 or time <= 0 or margin <= 0:
        raise ValueError("use positive time, margin and an active probability in (0,1]")
    r = relative_noise(fields, width)
    amp = np.sqrt(2/active)
    drift = -np.expm1(-time)
    threshold = margin+drift

    def integrand(x):
        c = -1+1j*x/width
        response_size = r*amp*abs(np.expm1(c*time)/c)
        if response_size <= threshold:
            return 0.
        return .5*x**3*np.exp(-x*x/2)*np.arccos(threshold/response_size)/np.pi

    # Integrate only over x < 12. The omitted probability is below 4e-30.
    p = active*quad(integrand, 0, 12, epsabs=1e-12, epsrel=1e-10,
                    points=np.arange(.25, 12, .25), limit=250)[0]
    return dict(active=active, peak=amp, time=time, fixed_time_tail=p,
                guaranteed_margin=margin+min(0., 1-r*amp),
                respects_lower_support=bool(amp <= np.sqrt(fields/24)))


def conditional_escape(x, transmission, returned):
    """Thermal up mode, vacuum in mode. Condition only on the returned port."""
    if (x <= 0 or not 0 < transmission < 1 or returned < 0
            or not isinstance(returned, (int, np.integer))):
        raise ValueError("use a positive frequency, open ports and a count")
    z = transmission*np.exp(-4*np.pi*x)
    return -np.expm1((returned+1)*np.log1p(-z))
