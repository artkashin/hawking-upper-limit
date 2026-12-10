# Assumptions and proof scope

| ID | Classification | Content and consequences |
|---|---|---|
| P1 | Established kinematics | Isolated channels conserve total four-momentum. In the rest frame every outgoing particle has energy at least its rest energy. Thresholds involve the whole final state and matching conserved charges. |
| P2 | Established quantum structure under stated hypotheses | A self-adjoint Hamiltonian generates unitary evolution. Commuting sector or spectral projections give invariant subspaces. A positive nonzero channel width contributes positively to the inclusive width. |
| P3 | Regime-limited physical result | Semiclassical Hawking radiation and Page greybody rates for controlled large black holes. Schwarzschild expressions at $M\sim m_{Pl}$ are scale diagnostics here. |
| H1 | Unsupported as a quantum-gravity derivation | The full theory supplies a positive-mass elementary or sufficiently particle-like gravitational excitation $R$ and identifies its observables. |
| H2 | Independent physical hypothesis | An evaporating preparation has a nonzero capture amplitude into $R+X$ under P1. In the comparison model this support is prescribed by a fixed channel edge and coupling. |
| H3 | Alternatives for survival | All lighter channels are inaccessible in a physical conserved sector; or all available on-shell couplings vanish; or inclusive widths are sufficiently small. A missing same-type daughter demonstrates only one restriction. |
| H4 | Model-specific charge protection | An exact additive charge or parity is conserved by the full theory, and $R$ is a lightest carrier with no competing same-charge state below it. A just-created single charged $R$ must respect production-side charge accounting. |
| H5 | Hypothetical exact postulate | A necessary required resource strictly above a fixed bound gives an elementary amplitude of exactly zero. Conservation-based zeros and model interference do not establish this as a power law. |
| H6 | Additional resource premises | A physical event definition, clock, ledger and (for D) spacetime region give a representation-independent necessary resource. An all-channel floor for every elementary exit is a further premise; one below-cap history defeats a particular derivation of that floor. |
| H7 | Power-law model | The positive energy and duration use fixed scaling laws over a specified common mass family. The sign of $a-b$ sets orientation under the strict cap only when a threshold crossing lies in that domain. Competing clocks used for a bounded band are sensitivity examples. |
| H8 | Spectral comparison model | A self-adjoint semi-infinite lead with stipulated band, a doorway and independently specified couplings. It gives a positive bound pole or resonance depending on support. The finite-band choice is not a gravitational spectral calculation. |
| H9 | Cosmological premises | Predictable parent PBH population, branching fraction, multiplicity, dilution, recoil, stability and visible energy injection. Reference values illustrate survival and yield requirements. |
| H10 | Open geometry and information premises | A Regime B or C size, horizon, microscopic order parameter, degeneracy and information budget require physical observables and independent modeling. Classification of three regimes does not assume any sharp crossover. |

## Formal model ledger

Lean works over exact natural-number mass, energy, duration and channel-width units, integer additive charges, and generic state and mass-label types. Neither topology nor differentiability of a physical mass continuum is assumed. The real and complex spectral calculations and continuous scaling formula are analytic derivations and numerical results. Mathlib is unnecessary for the exact combinatorial and ordered-arithmetic statements checked here.

| Formal statement group | What is proved | Required inputs |
|---|---|---|
| Production threshold and neutrality | Parent energy bounds the sum of daughter rest energies. Positive accompanying energy gives strict mass ordering. For additive integer charge, neutral parent plus neutral companions requires neutral remnant. | The explicitly provided rest-frame ledger, nonnegative energy and on-shell lower bounds. No creation amplitude is assumed by these lemmas. |
| Width sum | If the additive nonnegative width sum vanishes, each modeled channel has zero width. | Finite width list representing the channels under test. Completeness and continuous spectrally summed widths require their own physical analysis. |
| Conserved sector and lightest mass | A conserved label propagates along every modeled step. A lightest state in the conserved sector cannot reach a lower-mass state by any sequence. | Conservation at every edge and a lower mass bound for every state at that label. |
| Necessary and sufficient graph stability | Step closure and path closure are equivalent. Unreachability of a decay state is equivalent to existence of a closed sector containing the initial state and excluding that decay state. | The physical applicability needs a complete elementary transition relation. The equivalence is a result about an arbitrary such relation. |
| Formation and conditional gate stability | A given production edge can coexist with an invariant remnant sector, when every elementary exit from that sector exceeds the cap and the exact gate holds. Independent alternatives admit a route from one preparation and no route from another. | Nonzero formation edge, exact gate, and an independently stipulated all-exit resource floor. |
| Mass labels and direct/cascade | The identical abstract mass-label type supports both locked and connected relations. Missing the direct edge does not bar a physically available cascade. | No inference about physical existence of a continuum or intermediate states is built into the abstract counterexamples. |
| Duration and power | Equal released energy and volume admit opposite C decisions when two positive durations are assigned. Equal mass exponents cancel at positive mass, while strict monotonicity fixes orientation at a matched cap. | Elementary event model, independent clocks, scaling and monotonicity assumptions. |
| Changed support | One fixed threshold/coupling rule can admit a channel in one energy range and exclude it in another. | Threshold inequality and a stipulated nonzero coupling. This does not identify a conserved gravitational observable that must cross it. |

An individual theorem about stability has the transition and resource functions as premises rather than declarations of physical law. Phase 1 counterexamples and limitations remain in force. [Phase 1 assumption inventory](../ASSUMPTIONS.md)
