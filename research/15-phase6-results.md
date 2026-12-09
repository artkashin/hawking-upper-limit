# Phase 6: results, verification and acceptance criteria

## Reproduce

From the repository root:

    python -m pip install -r requirements.txt
    python -m experiments.geometric_threshold
    python -m unittest discover -s tests -v

Python experiments use Planck units, ordinary photon wavelength and seed 41167. The plot shades masses below m_P as formal extrapolations; precision is geometric/numerical and does not imply semiclassical control even just above that scale. The project computes formal thresholds and kinematic support, not emission probabilities of Planck-scale black holes. The canonical spectrum is used without a spectral modification in the baseline comparison. In the separate conditional stochastic test, uniform sampling only probes the outcomes of a stipulated gap with no restriction on daughter states.

- [Energy and endpoint plot](../results/phase6/thresholds.png), [band and mean-energy comparisons](../results/phase6/domain.csv), and [threshold sensitivity including micrograms](../results/phase6/thresholds.csv).
- [Precursor scaling](../results/phase6/precursors.csv) and [balanced collective examples](../results/phase6/collective.csv). For eta=10 and mu=0.7, a balanced system carrying 0.8 mu has sufficient total energy for one collective threshold but neither photon in an equal pair meets an individual threshold. This illustrates the difference between complete-state and per-particle support.
- [Unclipped histories](../results/phase6/histories.csv), [terminal masses](../results/phase6/endpoints.csv), and [absorption/merger comparisons](../results/phase6/cycles.csv). For eta=10 and no energy cap, mu_c=0.792665 m_P in the single-photon/pair model. In 1,280 trials from four initial masses, the terminal mass divided by mu_c ranged from about 0.0000028 to 0.9941, with median 0.3792. The smallest ratios occurred in the conditional model only. For parents starting at 1.01 mu_c, the largest numerical ratio was 0.14144, below the analytic upper limit 0.14178. Of 80 trials each, 5 soft-absorption, 47 larger-absorption and 25 classical merger-proxy cases crossed the conditional revival threshold. The samples are model fixtures, not probability estimates for actual remnants. The proxy uses a fixed fractional position between the equal-frame energy and area mass bounds; it does not calculate the merger.
- [Executed tests](../results/phase6/tests.txt): 41 passing, seven new. Checks include independent SymPy derivations, exact relativistic recoil, cap intersections, undeformed precursor limits, overshoot, total four-momentum per event, and absorption/area accounting.

## Answers

| Question | Finding |
|---|---|
| 1. Does spacetime impose a maximum quantum energy? | No established universal one-photon ceiling under ordinary Lorentz invariance. A relational bound using a specified rest frame or invariant center-of-momentum energy is meaningful as a hypothesis. Localization/collapse arguments and modified boost laws involve different assumptions. |
| 2. Does Schwarzschild geometry impose a minimum creation energy? | No such bound follows from the controlled Hawking derivation. A finite, universal wavelength-to-radius support cutoff contradicts the semiclassical soft tail in the regime where that tail is controlled. Near the Planck crossover the true endpoint is open. |
| 3. Could the requirement be independent of outgoing photon energy? | In principle. A constrained physical operator, invariant sector or verified intermediate resource gap could do that. Standard backward ray tracing does not give a state-independent real energy cost. |
| 4. Can conservation make all emission impossible? | Only in conjunction with an actual gap or absence of reachable lower-energy states for **all** channels. Ordinary four-momentum conservation closes some channels, but still admits soft and collective states unless further selection rules intervene. |
| 5. Are microgram thresholds natural? | A dimensionless inverse-mass coefficient of suitable magnitude produces formal Planck-mass, hence microgram, scales. With eta=10 the table gives 17.25 micrograms for individual photons or 12.20 for a gap on total balanced radiation. Different assignments shift the thresholds. |
| 6. Is the scale independently derived? | The kinematic crossing is derived given eta and a resource definition. Neither is derived from the production mechanism; no physical critical mass is established. |
| 7. Is the endpoint universal? | No in the conditional parent-only model. Finite jumps overshoot and land in a range of terminal masses. A separate invariant daughter spectrum or attractor and its transition law are required. |
| 8. Can absorption and mergers restart evaporation? | Allowed by kinematics in some cases, conditional on capture, channel availability, energy budget, and charges. The toy model can revive emission. Returning to the original mass does not follow. |
| 9. Can the endpoint keep a black-hole geometry and gravitate? | A stable positive-mass object can gravitate and move. Horizon retention and zero radiation require a consistent quantum state, dynamics, and global geometry. The classical exterior alone does not provide them. |
| 10. What is established vs postulated? | Frequency transformations, kinematic conservation and classical area results under stated assumptions are established. The inverse-mass gap, Planck ceiling, universal spectrum, precise capture/merger rates, and cold horizon-bearing endpoint require new assumptions. |

## Positive result required to support the hypothesis

An independently specified, invariant transition law would need to show a strict lack of accessible final states or an exact zero for every below-threshold mass-reducing channel. It would also have to explain why an allowed transition from above cannot land below a unique stable state and why that state exists with positive gravitational mass. A model that supplies only a resource threshold for the parent will fail the second requirement. A model that supplies only a minimum daughter mass will still have to derive the allowed transition rates, soft limits, and accessibility of that daughter, and reconcile protected charges with merger and absorption. Observing an allowed low-energy channel under an alleged universal wavelength cutoff or producing a daughter below a claimed floor would falsify the corresponding assertion.
