# Phase 7: spatial statistics of microscopic gravitating bodies

Assume a weak-field population with identical gravitational and inertial rest mass M, negligible intrinsic size and no operationally relevant nongravitational coupling. Electromagnetic transparency is an explicit assumption. No internal structure, origin, motion, formation environment or evaporation result enters the spatial calculation. The illustrative mass density is 0.4 GeV of rest energy per cubic centimetre, equivalent to about 7.13e-22 kg/m³; it is an illustrative local Galactic value, not a measured density within Earth. The masses 1–30 micrograms correspond formally to Schwarzschild radii 1.49e-36 to 4.46e-35 m. All calculation distances are vastly larger. The symbols M and rho are independent parameters.

## Counts, occupancy and distances

For homogeneous Poisson locations intensity n=rho/M. Counts in a region of volume V are Poisson with mean and variance nV, and disjoint volumes have independent counts. The mass fluctuation has variance M*rho*V. The characteristic spacing is d=n^(-1/3). An independently selected fixed point has nearest distance R with survival exp[-(4 pi/3)n r³]. Thus its p quantile is d[-3 log(1-p)/(4 pi)]^(1/3), and its mean is d Gamma(4/3)/(4 pi/3)^(1/3). The median is 0.5490 d. The same formula holds for other objects relative to a typical object under the reduced Palm distribution of this Poisson model. A different point process can change its void probability and nearest-neighbour statistics.

For the 10-microgram benchmark n=7.13e-14 m^-3, d=24.12 km, mean nearest distance 13.36 km and median 13.24 km. The probability of a body within 1 m of a predetermined location is about 2.99e-13; within 1 km it is 0.0002986. A region with one expected object has volume 1.40e13 m³. For 95% probability of at least one, use V=-ln(0.05)/n=4.20e13 m³, a sphere of radius about 21.57 km. All are instantaneous ensemble predictions. Waiting creates no new spatial samples unless a motion model or controlled spatial scan is supplied.

## Holtsmark acceleration: definition and derivation

Define the fluctuation field by concentric spherical limits about the measurement location, or equivalently the mean-subtracted field where applicable. For individual contribution GM r/r³ pointing to the mass, Campbell's Poisson characteristic functional and angular integration yield

    phi(k) = exp[-4 pi n integral_0^infty r² (1-sinc(|k| GM/r²)) dr]
           = exp[-A n (GM |k|)^(3/2)],
    A = 2 pi integral_0^infty (1-sin x/x) x^(-5/2) dx
      = (4/15)(2 pi)^(3/2).

Use sin x/x=integral_0^1 cos(tx) dt and integral_0^infty (1-cos x)x^(-5/2) dx=(2/3)sqrt(2 pi). The sign convention uses exp(+i k·g). The specified scale g_H=A^(2/3) GM n^(2/3)=2.6031 G rho^(2/3) M^(1/3) makes the dimensionless vector CF exp(-|k|^1.5). Inverse Fourier transformation gives the magnitude density and CDF for h=|g|/g_H:

    p(h) = (2h/pi) integral_0^infty dk k sin(kh) exp(-k^1.5)
    F(h) = (2/pi) integral_0^infty dk [sin(kh)/k-h cos(kh)] exp(-k^1.5).

The code independently evaluates the coefficient integral and samples the same isotropic stable law using a positive stable scale S with Laplace transform exp(-s^.75) and vector sqrt(2 S) Z for a standard 3D Gaussian Z. Exact quadrature, the stable sampler and direct Poisson spheres are compared. This is the classical Holtsmark/Chandrasekhar result [Z1,Z2], not a new distribution.

For x>>GM n^(2/3), one nearby body's probability dominates the total high-field tail:

    Prob(|g|>x) ~ (4 pi/3) n (GM/x)^(3/2).

The strongest individual contribution alone has exact survival 1-exp[-(4 pi/3)n (GM/x)^1.5]. The total-field PDF falls as 2 pi n (GM)^1.5 x^(-5/2). Fractional moments of nonnegative order p<3/2 exist; p>=3/2, in particular ordinary variance and RMS, diverge. This divergence is from ideal point sources arbitrarily close to an ideal point probe. It does not imply a large typical signal or a realized infinite measurement. Use percentiles and physical averaging. The formal tail must be truncated or replaced once real detector response, survival, nonpoint geometry, or weak-field validity fails. It is not necessary to sample those regimes for the quoted percentiles. Angular mean cancellation makes the far-shell component variance outside R equal (4 pi/3)n(GM)^2/R. This controls the large-volume convergence error, independent of the near-point variance divergence.

## Boundary conventions and smooth background

An infinite uniform positive density has no unique Newtonian absolute acceleration. As a basic example a finite uniform ball centered at x0 gives interior g=-4 pi G rho (x-x0)/3. Moving its center changes the uniform background while preserving local density, and ellipsoidal boundaries can change the smooth tidal term too. Adding remote homogeneous shells symmetrically at a fixed point yields a well-defined stochastic limit because the outer fluctuations have finite variance tending to zero. A simulation of a finite Poisson ball, a compensated density delta-rho, and a periodic cube with removed k=0 mode are distinct boundary prescriptions. Periodic correlations use discrete modes including periodic images; they approach an infinite-space correlation as box size and appropriate Fourier cutoff grow. No periodicity is asserted for local dark matter.

At separated interior points, subtract the mean field difference of the *same* finite sphere, -4 pi G rho L/3, before comparing to a smooth model that has that same density and boundary. Distant point-source contributions to raw differences decay as L/r³, with far-shell variance of order R^-3; the deterministic far-field boundary convention can still matter. The tidal tensor from a point source at distance r is

    T_ij = GM (3 rhat_i rhat_j - delta_ij)/r³,

with eigenvalues (2,-1,-1) GM/r³. The trace is zero at empty points in an ideal sample. The distributional divergence of the point field contains -4 pi GM delta³(r); mean subtraction adds +4 pi G rho/3 to the diagonal in the spherical convention. Ensemble means, derivatives and the limit of singular probes must not be interchanged. Relative acceleration and tetrahedral or tensor measurements do not measure a spatially uniform acceleration using only one freely falling reference.

## Point tidal law and mass inference

For the unsoftened T_zz summed over spheres with vanishing trace off sources let q=3 cos²(theta)-1. Radial substitution s=r^-3 in the Poisson characteristic functional yields a Cauchy distribution. The real part uses integral_0^infty (cos z-1)/z² dz=-pi/2. Integration of the imaginary part with a common spherical outer cutoff leaves the finite compensator from angular average of q log|q|, after the term linear in q cancels. With t0=G rho, define

    scale/t0 = (pi/6) integral dOmega |q| = 8 pi²/(9 sqrt(3)),
    location/t0 = -(1/3) integral dOmega q log|q|.

This formula uses the ordinary pointwise traceless convention; the compensated diagonal location is larger by 4 pi/3 in units of t0. The width is the semi-interquartile range. The Cauchy law has signed heavy tails and no mean or variance in the idealized case. Its width depends on rho alone, because GM n=G rho. For the strongest single body's principal tide the survival beyond T is 1-exp[-8 pi G rho/(3 T)], with the same density-only scale. The full tensor has orientation correlations, with a distribution constrained by zero trace before compensation. One component is evaluated exactly and compared with direct Monte Carlo.

For L<<d in typical realizations with no source near either endpoint, the difference scales as G rho L times a dimensionless projection. The point tails for any fixed nonzero L are different: at very large difference a source sufficiently close to either endpoint dominates, with leading magnitude survival 2*(4 pi/3)n(GM/x)^1.5 once (GM/x)^.5<<L. This is a union of disjoint small volumes in the asymptotic regime. It cannot be obtained by exchanging the L->0 and x->infinity limits. For L comparable to or larger than d, the distribution varies with L/d and g_H; separated point accelerations eventually become approximately independent after the removal of common smooth fields. An ideal small-baseline tide amplitude alone is density-only, and a single Holtsmark scale is degenerate in rho² M. Jointly measuring the tide width (rho) and g_H would infer M in this model; alternatively measuring the baseline crossover d and t0 gives M=rho d³. A single Poisson smoothed-covariance amplitude with fixed detector geometry instead measures rho*M.

## Physical detector averaging, correlations and other spatial distributions

A uniform spherical proof mass of radius a, or a spatially uniform average of point probes in that ball, has exact Newtonian linear-response kernel GM*r/max(r,a)^3 by the shell theorem. It is evaluated as a detector response, not an arbitrary regularization of the sources. The averaged acceleration component variance is (8 pi/5)n(GM)^2/a, finite, and the averaged T_zz variance for this ball is (12 pi/5)n(GM)^2/a³. The latter follows using the interior derivative -GM/a³ and the exterior angular mean of q²=4/5. Small a gives variance dominated by rare close events; a Gaussian RMS is not a robust estimate of the median there. For a>>d, many bodies within a smoothing volume reduce non-Gaussianity while the amplitude is suppressed; the average density standard deviation is sqrt(rho M/V). Real detector spatial sensitivity may require a different window and transfer function.

For the density contrast of homogeneous Poisson masses, spectral density P_delta-rho(k)=rho M with Fourier convention covariance=integral d³k/(2 pi)^3 P exp(i k·L). For the averaged acceleration:

    C_ij(L) = (4 pi G)^2 rho M integral [d³k/(2 pi)^3]
                (k_i k_j/k^4) |W(ka)|² exp(i k·L),
    W(x) = 3 j_1(x)/x.

For point probes at nonzero separation the formal cross-correlation is 2 pi G² rho M (delta_ij/L-L_i L_j/L³); no finite zero-lag value exists. The finite cross-correlation is not a Pearson coefficient without finite variances. With finite a, covariance of differences is 2[C_ii(0)-C_ii(L)]. Common-mode rejection depends on component and baseline. Note that the characteristic crossover of *typical point statistics* is d, while finite-window covariance for fixed Poisson amplitude has its geometric scale set by the detector window, not directly by d.

Smooth matter has the same mean field by construction and zero Poisson component. At fixed rho, lighter independent bodies have smaller g_H, and their fixed-size averaged variance tends to zero as M->0, even though the singular point-tide scale is density-only. The operations of zero-mass and zero-resolution limits do not commute. Heavier bodies are sparser with larger field fluctuations and a larger separation scale. For a mass distribution, Poisson power is integral n(M) M² dM and the Holtsmark exponent samples integral n(M) M^1.5 dM; a unique individual mass cannot be recovered without a model. Non-Poisson clustering or exclusion changes the shot-noise prediction, using the structure factor in Fourier space, and can mimic other masses. For example, nearly co-located groups of two objects at Poisson centers look like twice the mass at resolutions coarser than the group. Single-source kernels and mean counts at fixed intensity remain valid; nearest, Holtsmark, and exact tidal quantiles are conditional on location statistics. A smooth density perturbation or a distribution of ordinary masses can reproduce gravitational observables without any black hole interpretation.
