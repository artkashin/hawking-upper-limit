# Reproduction and numerical results

From the repository root:

    python -m pip install -r requirements.txt
    python -m experiments.nonstationary
    python -m unittest discover -s tests -v

Phase 1 results are preserved. Phase 2 outputs are under [results/phase2](../results/phase2/), including the [diagnostic plot](../results/phase2/diagnostics.png), [spectrum/energy summary](../results/phase2/spectral_summary.csv), [refinement table](../results/phase2/convergence.csv), normalized [outgoing packets](../results/phase2/mobius_packets.csv), individual ray and spectrum tables for each map, and [test log](../results/phase2/tests.txt). Time and frequencies are expressed in inverse reference units, with c=hbar=1. The source fixes the dimensionless profiles; there are no random inputs.

## Results

| Scenario | Integrated flux energy | Energy from particles / integrated flux | omega dN/domega at omega=0.001 |
|---|---:|---:|---:|
| Increasing | 0.00392953 | 0.99803 | 0.00774071 |
| Saturating | 0.00442595 | 0.99743 | 0.01138943 |
| Rapid decrease | 0.00360320 | 0.99887 | 0.00407161 |
| Finite evaporation | 0.00353972 | 0.99818 | 0.00643057 |
| Stationary remnant proxy | 0.00371446 | 0.99763 | 0.00880980 |
| Horizonless return | 0.00391955 | 1.00000 | 0.000000270113 |
| Möbius segment | 0.00528298 | 0.99808 | 0.01014312 |

The horizonless-return slopes agree analytically. The computed slope difference is roundoff, and the analytic soft coefficient in the summary table is correspondingly about 1.7e-32. The finite-frequency spectrum remains positive. The Möbius history has exactly zero local flux on [1,3]. For the top-hat outgoing band [0.1,0.6], a packet centered at u=2 has occupation about 0.01039. That packet is extended in time; the result tests the difference between global particle measurements and a local energy flux, not particle creation confined to the interval.

## Verification and errors

- Simpson quadrature uses 240 time steps per unit on [-1,6], with acceleration compactly supported. The output ray tables are decimated for display. The band-integrated spectra cover outgoing frequencies [0.001,38] with 109 geometric points and incoming frequencies [1e-6,210] with 221 geometric points. These are integration bounds, not physical frequency cutoffs.
- At six selected outgoing frequencies in [0.002,9] for every map, refine to 480 steps per unit and an expanded incoming band [1e-7,420] with 469 points. Changing time grid alone changed the checked results by at most 1.81e-7 relative. Changing the incoming grid and limits changed them by at most 0.172%. These are empirical checks at sampled frequencies and the tables retain the individual results.
- Integrated spectral energy agrees with independent signed Schwarzian energy within 0.258% for the displayed cases. The finite band, grid, and truncation all contribute to this residual. This is a global energy check and not an error guarantee for arbitrarily small spectral bins. Extrapolation to zero frequency uses the analytic soft limit; floating point values do not establish zeros.
- The exact logistic Bogoliubov benchmark, affine vacuum, symbolic Schwarzian identity, flux integrals, Möbius interval, soft limit and energy-balance closure checks are automated. Twenty tests pass including the thirteen Phase 1 tests.
- The maximum computed residual of E(u)+integral F du-E(0) is below 1.2e-11 across the closure runs. The inverse branch stops near the pole while the outgoing flux is positive (0.25 at the numerical stop); the pole does not provide continuation. Other computed cases are asymptotic decay and exact cancellation for the flat-energy assumption. An energy residual verifies the bookkeeping inside each chosen closure, not the physical validity of that closure.
