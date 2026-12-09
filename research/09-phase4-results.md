# Phase 4 numerical results and reproduction

From the repository root:

    python -m pip install -r requirements.txt
    python -m experiments.photon_budget
    python -m unittest discover -s tests -v

Use python -m experiments.photon_budget --rebuild-greybody to redo the spin-one scattering grid. The checked-in grid avoids repeating the most expensive step in routine runs. NumPy/SciPy/Matplotlib versions follow the root requirements. The stochastic seed is 4113. Integrals use 144-point Gauss–Legendre quadrature, and the published convergence table expands the wave-matching radius and tightens the ODE solver tolerance. The moment grid spans 10^-4 to 10^4 m_P. Sub-Planckian results are formal and shaded where applicable. Even near or somewhat above m_P, semiclassical control is not guaranteed.

## Formal ordering of benchmarks

All crossings below follow from the **unrestricted ideal blackbody** extrapolation. Smaller masses are reached later in that model. They are comparisons, not thresholds at which a physical rule changes.

| Criterion | M/m_P |
|---|---:|
| Schwarzschild light crossing equals t_P | 0.5000 |
| Ideal mean photon energy equals the remaining rest energy | 0.327836 |
| Hawking peeling time equals t_P | 0.2500 |
| Ideal remaining lifetime equals t_P | 0.0396150 |
| Ideal count matches the illustrative E_exc=Mc² orthogonal-state clock | 0.0174033 |
| Ideal radiation power equals P_P | 0.00455229 |
| Ideal rate reaches 1/t_P (same as mean wait reaching t_P) | 0.000192817 |

With actual canonical Schwarzschild photon greybody factors, the mean-energy crossing is 0.476800, lifetime crossing 0.0465576, proxy clock crossing 0.0152457, power crossing 0.00579996 and rate crossing 0.000147971 m_P. The full ordering and SI masses are in [thresholds.csv](../results/phase4/thresholds.csv). Using the stricter single-photon recoil cap Mc²/2, the corresponding crossings are 0.46363 m_P (ideal) and 0.67430 m_P (greybody). The characteristic energy budget becomes problematic well before the hypothesized Planck-rate or Planck-power ceilings are reached. The interval/orthogonalization comparison depends on the specified excitation-clock assumption. No conclusion that those later crossings occur in nature follows.

## Turnovers and stochastic checks

| Constrained kernel | Approximate mass at peak photon rate [m_P] | Peak photons per t_P |
|---|---:|---:|
| Truncated ideal | 0.42274 | 3.896e-4 |
| Truncated greybody | 0.57776 | 2.393e-4 |
| Microcanonical | 0.57536 | 2.520e-3 |
| Tunneling | 0.57450 | 2.491e-3 |
| Recoil | 0.81708 | 1.692e-4 |

The tabulated peaks are numerical optima for the specified kernels, all in the uncontrolled crossover region. None of the constrained kernels reaches one photon per Planck time or Planck power. A much lower hypothetical power limit can lower the power around the modeled peak without selecting a stable mass. The formal mass- and energy-dependent rate limits are compared in [limits.csv](../results/phase4/limits.csv). A one-per-t_P limit is inactive for these kernels.

All 144 stochastic trials (48 per case) crossed the numerical floor of 0.035 m_P from initial 0.75 m_P. The final events can overshoot the floor. The median event-history photon count was 4, 5 and 5 for one-photon, pair mixture and the capped pair mixture, respectively. Their median recorded clock times were about 6.02e10, 4.53e8 and 1.02e9 t_P. These are seed-specific finite-window summaries. Waiting-time distributions can be very broad, so neither the medians nor the plotted drift ODE should be interpreted as mean lifetime. Simultaneous two-photon events permit a wider range of total emitted energies than single photons with recoil in this toy comparison.

## Outputs and verification

- [Mass scalings](../results/phase4/scaling.png), [spectral comparison](../results/phase4/spectra.png), and [caps and stochastic trajectories](../results/phase4/limits_and_jumps.png).
- [Moments with SI and Planck units](../results/phase4/moments.csv). The finite-window time and count use a 10^-4 m_P floor; analytic remaining-time and count columns distinguish finite from infinite values. Recoil integral columns use emitted power for the comparison specified in the task. The [continuous invariant-drift comparison](../results/phase4/continuous_drift.csv) is the corresponding reference for stochastic rest masses.
- [Semiclassical greybody grid](../results/phase4/greybody.csv), [refinement](../results/phase4/greybody_convergence.csv), [rate and power optima](../results/phase4/turnovers.csv), and [stochastic ledger](../results/phase4/trajectories.csv).
- The executed [test log](../results/phase4/tests.txt) records 26 passing tests including previous phases. New checks cover independent blackbody coefficients, Page's benchmark, scattering unitarity, small-mass coefficients, caps, invariant recoil and stochastic conservation. The wave matching comparison checks sampled modes, not a global error bound on every bin.
