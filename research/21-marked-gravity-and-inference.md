# Phase 8: continuous mass marks, gravitational moments and inference

## Marked Poisson gravitational field

Take uniform locations with intensity measure f(M)dM d^3r and spatially independent mass marks. Fix the observed-time density rho=I_1. This is a new spatial assumption, not a consequence of coagulation; actual clustered or correlated remnants need a structure factor and can invalidate these formulas. For a finite local number density n=I_0 use the usual marked Poisson process [AA4]. A continuous or mixed mass measure can include lines; replace f(M)dM by a measure in equations below. Use the same spherical compensation and characteristic-function convention as Phase 7.

At fixed mark M the angular integrand is 1-sinc(GM |k|/r²). Substituting x=GM |k|/r² gives the same positive integral as for one mass. The Campbell exponent adds independently for each set of marks:

    log phi(k) = - A G^(3/2) |k|^(3/2) I_(3/2),
    A = (4/15)(2 pi)^(3/2).
    g_H = A^(2/3) G I_(3/2)^(2/3).

A direct compound-Poisson simulation with explicit marks tests the integral. The analytic magnitude law and quantiles of Phase 7 are unchanged apart from scale. The high-acceleration survival coefficient is (4 pi/3)(G/g)^(3/2) I_(3/2), reflecting the compound nearest-field event over mark-specific spheres r<sqrt(GM/g), not necessarily the nearest body by distance. Its absence of finite point variance persists for finite nonzero I_(3/2). Uniform number counts and nearest-body distance depend on I_0, not this force amplitude.

For point T_zz, use q=3 cos²(theta)-1 and radial substitution GM/r³. The real part of its Cauchy exponent is -pi G |k| I_1 ∫|q|dOmega /6. The odd term is linear in k after the angular mean of q cancels. In particular the mark dependent log(GM) multiplies that vanishing angular mean, so no additional mark moment changes the shift. The raw point convention of Phase 7 gives

    T_zz location = -G I_1 ∫ q log|q| dOmega / 3,
    T_zz scale = [8 pi²/(9 sqrt(3))] G I_1.

The same comment applies to linear projections of the tidal tensor, replacing q by their angular function with zero average; pure trace terms require distributional/contact treatment. Mean compensation changes the diagonal location but does not change marks' dependence. The exact point result has no finite variance. A one-mark completion benchmark and joint component observables have the same invariances where their kernels are homogeneous in r^-3.

For finite windows the Poisson density spectrum is I_2, hence the finite-smoothed covariance depends on I_2 with the same geometry kernel as Phase 7. A uniform ball of radius a yields variance per averaged acceleration component (8 pi/5) G² I_2/a. Explicit marked sampling agrees within finite-radius effects and sampling noise. The canonical point field, tide and finite-window covariance moments require respectively I_(3/2), I_1, and I_2 to be finite. For finite M_c and finite I_1 all I_p with p>=1 are finite. The void/count formulas additionally require finite I_0. With finite density but infinite concentration of arbitrarily small marks the Poisson random measure can still define finite total mass almost surely in bounded sets, and the compensated field characteristic functional follows by truncation since the controlling moments converge. It cannot be treated as a locally finite count process. The code only directly samples finite number-density models and reports separate analytic regulator tests for divergent I_0.

## What can be inferred

Let dW=M f(M)dM/I_1 be the normalized mass-weighted law. Then M_eff,H=(E_W sqrt(M))² and M_eff,P=E_W M, both dimensionally masses. The Holtsmark scale equals the monodisperse scale evaluated at M_eff,H and the same rho. Covariance matches the monodisperse scale at M_eff,P. Number-weighted mean is I_1/I_0 when I_0 is finite. Jensen/Cauchy–Schwarz and log-convex moments give

    I_1/I_0 <= M_eff,H <= M_eff,P <= sup(support) <= M_c.

For the first inequality, E_N M^(3/2) >= (E_N M)^(3/2). The others follow from concavity of sqrt and bounded support. Equality in the middle holds for a single positive mass in the mass-weighted law. Also (I_2/I_(3/2))² <= sup(support) by taking the mean of sqrt(M) under M^(3/2) weighting; it gives at least as large a lower bound as M_eff,P when the moments are reliable. The measurable moments thus provide lower bounds on the allowed activation mass under the postulate, with instrumental uncertainty. They cannot bound the activation mass above, since a higher gate with the same occupied spectrum predicts identical spatial gravity. Exact equality with the observed upper cutoff would require independent information that the support reaches the gate. If all exact ordinary moments of a bounded measure were available, the classical compact-support moment problem would identify the measure and its occupied upper edge [AA5]. A finite set of moments generally does not. Reconstructed object masses from multiple spatially resolved measurements could constrain the occupied upper tail with a calibrated selection function; a cutoff in that tail alone cannot establish Hawking activation.

## Identical gravity statistics, different maxima

Use M_c units. A discrete construction uses the null space of the exact rational matrix whose columns are (1,t²,t³,t⁴) for t=1/5,2/5,3/5,4/5,1. The positive and negative parts, normalized separately, yield the following number-weighted populations:

| Population | Mass atoms | Number probabilities | Maximum occupied mass |
|---|---|---|---|
| A | 0.04, 0.36, 1 | (77,234,25)/336 | 1 |
| B | 0.16, 0.64 | (214,122)/336 | 0.64 |

Their I_0, I_1, I_(3/2), I_2 agree exactly after density normalization. They have identical one-point Holtsmark laws, point tidal projections, finite-window covariance at every separation, and marked-process number occupancy, while the actual maxima differ. This is not a claim that the full joint field distribution agrees: non-Gaussian multivariate field statistics can sample other transforms of the mark law. Individually resolved bodies can distinguish these examples. An explicit continuous version replaces each atom m by the product mU with a common independent U uniform on [0.9,1]. Each moment p is multiplied by the same E U^p in both distributions; re-normalizing both to the same fixed rho makes their four observable moments identical again. Their support endpoints are still 1 and 0.64. More generally, an unoccupied segment below an allowed M_c is observationally invisible in the snapshot model.

The moment-reconstruction experiment fits positive grid weights by linear programming with exact targets for A, then varies the proposed maximum on the grid (finite-grid precision). Feasible another spectrum at upper bound 0.64 does not imply the true mass support ends there. Beyond the explicit examples, benchmarking uniform, near-ceiling, broad power-law, empirical inverse-gap descendants, and a mixture shows that assuming all objects have one mass can bias both estimators.

## Detector consequences at fixed density

For a target single-source acceleration g_th at a point, the expected instantaneous number of bodies individually above it is

    Lambda_g = (4 pi/3)(G/g_th)^(3/2) I_(3/2).

The ideal Poisson probability is 1-exp(-Lambda_g). This does not account for detector size/background and does not apply to a coherent sum when close bodies are not individually dominant. At the same total rho it is less than or equal to the all-at-M_c benchmark. The accessible marks are weighted by M^(3/2) relative to number, so heavier bodies contribute disproportionately if they are present. No theorem says the extreme upper tail always dominates; it may carry too little mass. Measuring the maximum principal single-source tide above T_th weights each reach volume by M, giving Lambda_T=(8 pi/3)G rho/T_th, independent of the mark shape in that point limit. At equal rho, fixed-size correlations and variance respond differently through I_2. Finite smearing and a reference acceleration change the detection reach.

For hypothetical M_c=10 micrograms and the same illustrative rho as Phase 7, mass-spectrum examples give medians around 4.95e-27 to 6.16e-27 m/s², whereas all mass at the ceiling gives 6.42e-27 m/s². Tidal width stays 2.41e-31 s^-2. Ideal nearby-event occupancy at g_th=1e-18 m/s² lies around 1.10e-13 to 1.53e-13 across the benchmark distributions. A finite sensor with known completeness S(M,x) searches an effective intensity ∫f(M) S(M,x)dM d³x, not a single geometry volume for all masses. Even an unknown size/shape of f can matter as much as modest sensitivity improvements. The Phase 7 static sensitivity and background gap remains. In an ideal separate straight-line flyby model at fixed speed independent of mass, a fixed peak-acceleration threshold gives cross-section proportional to M, so the total crossing rate then weights I_1. A fixed ideal impulse threshold gives impact parameter proportional to M and weights I_2. Bandwidth, velocity–mass correlations, geometry selection and noise change these weights. No velocity distribution or near-Earth rate is assumed.

Testing the mechanism requires more than detecting granularity or estimating a mass spectrum. A discriminating conditional observation would be a same-class compact population with calibrated completeness, spontaneous emission forbidden below a replicated mass threshold and reactivated upon independently measured energy absorption beyond it, with other channels and controls included. A lack of such events only bounds rates over the observation window. A gravitational cutoff can equally reflect production, age, or selection unrelated to Hawking activation.
