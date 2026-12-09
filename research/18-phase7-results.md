# Phase 7: validation and answers

This is an independent hypothetical population calculation. Phase 6's published result remains that a stipulated parent threshold does not produce a universal remnant mass. That result is neither a premise nor an input to any Phase 7 experiment.

## Reproduce

From the repository root:

    python -m pip install -r requirements.txt
    python -m experiments.granularity
    python -m unittest discover -s tests -v

The scripts use dimensionless n=GM=1 for statistical calculations and rescale to SI. Main random seed is 411711, the independent count seed is 411712. The Poisson experiment uses 9,000 independent outer spheres of radius 8d, nested samples at four radii, and 450,000 independently sampled stable vectors for tail validation. No point samples are softened. A spherical window is used explicitly for the finite-sensor comparisons. Numerical Fourier integrals retain a finite quadrature interval and the periodic mode calculation uses |j_i|<=28 with the zero mode removed.

- [Count checks](../results/phase7/counts.csv) and [nearest quantiles](../results/phase7/nearest.csv) match the mean/variance and void formulas. The nearest median is 0.5503d in the finite Monte Carlo and 0.5490d analytically.
- [Holtsmark quantiles and finite spheres](../results/phase7/convergence.csv). In units of g_H, exact 5th/50th/95th percentiles are 0.7431, 2.1478 and 7.9476. The sphere medians at R/d=1,2,4,8 approach the infinite result from 1.619, 1.894, 2.012, and 2.064. At R=8d the finite median differs by about 3.9%, including finite-length and sampling error. The far-shell variance formula explains why convergence of typical point statistics is slow. For extremes use the analytic law or large stable samples; [tail data](../results/phase7/tails.csv) do not infer an exact zero from absent Monte Carlo draws.
- [Tidal quantiles](../results/phase7/tidal.csv), [differential acceleration](../results/phase7/differential.csv), [finite-size correlations](../results/phase7/correlation.csv), and [boundary comparison](../results/phase7/boundary_and_smoothing.csv). The raw diagonal tide has Cauchy location -0.66924 G rho and width 5.06508 G rho. For a test-body radius a=0.5d, theoretical component variance is 10.0531 g0² with g0=GM n^(2/3). The finite R=8d calculation gives 9.38 g0², with a far-sphere missing variance scale 0.52 g0²; residuals include finite sampling. Periodic boxes of 4d, 8d and 12d give component variances 7.12, 8.57 and 9.05 g0². Both box and mode count affect numerical covariance; these are convergence diagnoses, not alternative terrestrial predictions.
- [Sensitivity to mass and density](../results/phase7/parameter_grid.csv), [occupancy and close fields](../results/phase7/occupancy.csv), [background benchmarks](../results/phase7/detector_and_background.csv), and [optional flybys](../results/phase7/conditional_dynamics.csv). Example lab backgrounds are illustrative modeled magnitudes, without noise forecasts for a specific site.
- [Diagnostic plots](../results/phase7/granularity.png) and [executed test log](../results/phase7/tests.txt). All 47 tests pass, including six new checks for characteristic functions, tail and quantile normalization, the Planck-independent SI rescaling, exact tidal parameters, finite-window covariance and straight-line impulse.

## Acceptance answers

| Question | Finding |
|---|---|
| 1. Expected fluctuations? | At 10 micrograms and 0.4 GeV/cm³, median fluctuating acceleration magnitude 6.42e-27 m/s², Cauchy diagonal tidal width 2.41e-31 s^-2, median nearest distance 13.24 km. Rare closer objects give non-Gaussian tails. |
| 2. Velocity-independent quantities? | All equal-time counts, spatial separations, force and tide distributions, spatial covariances and static detector response functions for a fixed point-process model. Motion enters temporal data, bandwidth and access rates. |
| 3. Mass-dependent observables? | d proportional to (M/rho)^(1/3), g_H proportional to rho^(2/3) M^(1/3), fixed-sensor Poisson spectral amplitude proportional to rho M. The field of one resolved object is proportional to M at fixed geometry. |
| 4. Density-only observables? | The smooth spherical mean-field gradient and the ideal Poisson point-tide scale are proportional to G rho. Full finite-probe statistics generally depend on both M and rho. |
| 5. Distinguish from smooth matter? | Yes statistically in the ideal model with known background and response. Smooth matter at the same density has no Poisson excess. Static data with unknown ordinary sources can be degenerate with a granular signal. |
| 6. Infer mass without independent density? | One amplitude generally cannot. Combine the two different scalings or locate an individual source at multiple spatial positions with known geometry. The population inference depends on the Poisson and identical-mass assumptions. |
| 7. Can a static array detect it? | In principle with profiles, reference stability, spatial coverage and sensitivity adequate for the target. No demonstrated static instrument approaches the typical benchmark. |
| 8. Required scales? | Differential resolution around 10^-31 m/s² at 1 m or several 10^-27 m/s² over a baseline of order d for typical-field studies. Near-body strategies trade short reach and rare occupancy against larger gravitational signals. Detector size and search volume are separate. |
| 9. Existing instruments? | Measured gradiometer sensitivity and demonstrated force metrology remain far above the typical levels. Windchime-scale quantum arrays are projections for correlated moving signals and not demonstrated coverage. |
| 10. Fundamental limitations? | Common acceleration without an external reference is unobservable locally, finite spatial/temporal response changes tails, and finite gravitational data cannot in general identify the source when backgrounds are unknown. The numerical sensitivity gap is not a universal impossibility theorem. |
| 11. Non-Poisson distribution? | The single-body field and nV expectation remain. Exact void, force, tidal and covariance predictions can change. Independent information on clustering, mass spectrum and density is required for inverse inference. |
| 12. Simplest falsifiable consequence? | With experimentally supported completeness and calibrated background, the Poisson probability of no individually resolved sources is exp(-n V_eff). Thus a static null survey with effective volume at least 4.20e13 m³ excludes the complete specified benchmark at the nominal 95% count level, conditional on the point process, terrestrial applicability, source classification and coverage. Waiting is not a static survey. Alternatively test the linked one-point Holtsmark tail and finite-window spatial covariance against matched smooth controls; a fluctuating gravity detection alone is not proof of black holes. |
