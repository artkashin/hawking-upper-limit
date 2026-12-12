# Phase 22 · Primary sources and reproducibility

References for [the counterstream calculation](62-hawking-counterstreams.md). The pulse, the angular polynomial bounds, the independent positive-infall tests and numerical values in the report are project calculations.

## Scattering and quantum stress

- **C1.** L. C. B. Crispino, E. S. Oliveira, A. Higuchi and G. E. A. Matsas, [Absorption cross section of electromagnetic waves for Schwarzschild black holes](https://doi.org/10.1103/PhysRevD.75.104012) (2007). Electromagnetic scattering on Schwarzschild. Reciprocity here follows from the real radial potential. The absorption cross section does not fix a separate positive local returning quantum source.
- **C2.** D. N. Page, [Particle emission rates from a black hole: Massless particles from an uncharged, nonrotating hole](https://doi.org/10.1103/PhysRevD.13.198) (1976). Mode transmission and massless power in the fixed-geometry approximation. Our independent frequency comparison uses the [stored transmission table](../results/phase4/greybody.csv) computed by [the project solver](../models/photon_greybody.py).
- **C3.** B. P. Jensen, J. G. McLaughlin and A. C. Ottewill, [Renormalized electromagnetic stress tensor for an evaporating black hole](https://doi.org/10.1103/PhysRevD.43.4142) (1991). Numerical electromagnetic Unruh stress on Schwarzschild. This is the underlying field calculation for the later fits. We did not reproduce point splitting or obtain independent raw mode data.
- **C4.** J. M. Bardeen, [The semi-classical stress-energy tensor in a Schwarzschild background, the information paradox, and the fate of an evaporating black hole](https://arxiv.org/abs/1706.09204) and [Interpreting the semi-classical stress-energy tensor in a Schwarzschild background, implications for the information paradox](https://arxiv.org/abs/1808.08638). Two preprint analyses of the scalar and electromagnetic stress. We use the two electromagnetic fits and the revised scalar fit as transcribed by C5. No late-time scenario in either work is assumed.
- **C5.** S. Abdolrahimi, D. N. Page and C. Tzounis, [Ingoing Eddington-Finkelstein Metric of an Evaporating Black Hole](https://arxiv.org/pdf/1607.05280v4), especially Eqs. 70–85 and the paragraph following Eq. 85. Direct source of our spin factors, pressure coefficients and constraint (79). Their slowly evolving metric motivates the domain of the reference calculation. We use their Schwarzschild stress parametrization without evolving their metric.
- **C6.** M. Visser, [Gravitational vacuum polarization IV: Energy conditions in the Unruh vacuum](https://arxiv.org/pdf/gr-qc/9703001), Eqs. 71–78. Fit and energy conditions for a conformal scalar. A separate spin control with a different asymptotic power. The scalar result cannot fix the electromagnetic stress.

### Inputs transcribed into the experiment

| Label | $\xi$ | $k_3$ | $k_4$ | $k_5$ | $k_6$ | $k_7$ |
|---|---:|---:|---:|---:|---:|---:|
| Maxwell-2018 (C5) | −1248 | 81.80 | −770.42 | 65.38 | −942.18 | 0 |
| Maxwell-2017 (C5) | −1248 | 114.62 | −1186.24 | 1393.96 | −2537.42 | 652.20 |
| scalar-2018 (C5) | 96 | 0.2524 | 25.5439 | −57.6663 | 37.6172 | 0 |
| scalar-Visser (C6) | 96 | 0 | 26.5652 | −59.0214 | 38.2068 | 0 |

All printed decimals are treated as rationals in the symbolic tests. No error model for the unknown exact tensor is inferred from differences between fits.

## Gravitational controls and alternative channels

- **C7.** P. Hájíček and I. Kouletsis, [Pair of null gravitating shells I. Space of solutions and its symmetries](https://arxiv.org/pdf/gr-qc/0112060), Sec. 2.2 and Eq. 7 for the flat-inner-region specialization of the crossing relation. T. Dray and C. Rovelli, [Reflections on the Energy of Black Holes](https://arxiv.org/pdf/1903.07123), crossing shells and orientation of the mass difference. The report uses the four Schwarzschild wedges with a possibly nonzero inner mass. Classical null shells require independently supplied initial data.
- **C8.** I. Booth and J. Martin, [On the proximity of black hole horizons: lessons from Vaidya](https://arxiv.org/abs/1007.1642). Spherical accretion, outgoing null equation and distinction between event and marginal horizons. We prescribe a compact positive accretion profile and future stationary continuation. The time weighting of its capture interval is derived in report 62.
- **C9.** J. H. MacGibbon, B. J. Carr and D. N. Page, [Do Evaporating Black Holes Form Photospheres?](https://arxiv.org/abs/0709.2380) (2008). Causal contact and formation lengths constrain QED and QCD rescattering in their emission regime. This limits one alternative source of returning matter. It supplies no all-channel theorem at Planck curvature.
- **C10.** R. Balbinot and A. Fabbri, [4D quantum black hole physics from 2D models?](https://arxiv.org/abs/gr-qc/9904034). Limitations of reconstruction from dimensional reduction, including stress components. The sign analysis uses four-dimensional field fits independently of the [Phase 21 dilaton calculation](60-self-gravitating-hawking-rays.md).
