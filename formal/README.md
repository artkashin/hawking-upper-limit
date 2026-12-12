# Formal verification

This Lean project checks the mathematics of the earlier research phases. The
model parameters and physical postulates appear in theorem statements or
explicit example definitions. The project declares no global physical axioms.

## Reproduce

Install [Elan](https://lean-lang.org/install/) and Python 3.11 or newer. From
the root of the repository run:

```bash
cd formal
lake --version
lake exe cache get Mathlib.Analysis.SpecialFunctions.Pow.Real Mathlib.Data.Real.Pi.Bounds Mathlib.Tactic Mathlib.Analysis.SpecialFunctions.Integrals Mathlib.Probability.Distributions.Poisson Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral Mathlib.Analysis.Analytic.IsolatedZeros
lake build
python3 scripts/verify.py
cd ..
python3 -m pip install -r requirements.txt
python3 -m unittest discover -s tests -v
```

Lean is pinned by [lean-toolchain](lean-toolchain). Mathlib is pinned to commit
`c44e0c8ee63ca166450922a373c7409c5d26b00b` in
[lakefile.toml](lakefile.toml) and [lake-manifest.json](lake-manifest.json).
Downloading Mathlib and the cache requires network access. The cache step
saves build time. The verifier then builds the project, inspects the Lean
environment, executes `#print axioms` for every audited theorem declaration,
and compares the generated records with the checked-in copies. To regenerate
the records after intentional changes, run `python3 scripts/verify.py --update`.

## Read the proofs

| Layer | Contents |
|---|---|
| Foundations | Real quantities, positivity, integration and moments, probability measures and finite weighted populations |
| Model inputs | Relativistic on-shell constraint, inverse-mass gap, history resource floor, explicit all-channel gate, conditional crossing kernel, finite merger update, and independent couplings |
| Consequences | Recoil, threshold support, overshoot, reachability, probability and mass moments, merger accounting, counterexamples and exact model consistency |

- [Formal verification report](../research/23-formal-verification.md)
- [Theorem inventory](theorem-inventory.json) and [dependency graph](dependency-graph.md)
- [Assumption inventory](assumption-inventory.json) and [axiom audit](proof-axioms.txt)
- [Proof status and open obligations](proof-status.md)

The theorem inventory includes the actual kernel-checked Lean statements.
The group metadata contextualizes the results, and the binders control their
mathematical scope. The axiom audit includes generated declarations within the
project namespace. Standard logic dependencies include only `propext`,
`Classical.choice`, and `Quot.sound`.

## Phase 10 extensions

[CreationResource.lean](SubcriticalDM/CreationResource.lean) proves conditional
power-law crossings, the inverse-mass SI threshold, the action identity, and
the consequences of a universally necessary floor. The budget is applied
only after the candidate set is specified.
[CreationCountermodels.lean](SubcriticalDM/CreationCountermodels.lean) checks
cost ambiguity on one soft recoil space, small-action rotation, boosts and
conditional activation and reactivation. The [research assessment](../research/25-creation-resource-assessment.md)
describes the scope of each result.

## Phase 11 extensions

[ConfigurationSpace.lean](SubcriticalDM/ConfigurationSpace.lean) encodes
constraint and boundary admissibility separately from reachability and
conserved sectors. [GeometrySpectra.lean](SubcriticalDM/GeometrySpectra.lean)
checks the explicit cavity, Robin, waveguide, Schwarzschild scaling and
variational algebra. The [research assessment](../research/28-configuration-assessment.md)
distinguishes these results from the nonlinear PDE, geometric no-go theorem
and full quantum operator analyses.

## Phase 12 extensions

[FriedrichsThreshold.lean](SubcriticalDM/FriedrichsThreshold.lean) checks
scalar positive-gap integrability, dominated continuity, strict
defect monotonicity, root existence and uniqueness, the exponential
edge values and threshold normalization. It uses Mathlib's Gamma,
Gaussian integral and measure-theoretic convergence theorems.
[SpectralProtection.lean](SubcriticalDM/SpectralProtection.lean) checks
finite channel kernels, a tuned embedded profile with its norm and
discrete equation, an analytic identity argument, and reactivation
with fixed spontaneous dynamics. The full operator results and
numerical controls are discussed in the [assessment](../research/31-gravitational-dressing-assessment.md).

## Phase 13 extensions

[GeometricSectors.lean](SubcriticalDM/GeometricSectors.lean) checks gauge
projection and reachability, a gauge-invariant radiative counterexample,
continuous sectors and rank fibers, same-label daughter kinematics, a
conditional zero available-channel infimum, rotational scalar tensors,
countability of distinct normalizable eigenvalues, and conditional
field-inclusive reactivation. The [research assessment](../research/34-geometric-protection-assessment.md)
records the analytical GR and numerical claims separately from the Lean proofs.

## Phase 14 extensions

[ContinuousMass.lean](SubcriticalDM/ContinuousMass.lean) checks atomless
mass spectra, conservation of mass-window weights, a measured-channel
analytic no-go theorem, flux identities, spectral edge and soft-factor
algebra, and a surface branch's recurrence criterion. Its [assessment](../research/38-continuous-sector-assessment.md)
keeps QFT and gravitational assumptions separate from the kernel results.

## Phase 15 extensions

[SelfGravitating.lean](SubcriticalDM/SelfGravitating.lean) checks dilation
algebra, constrained turning points, charge-energy exclusion, explicit
linear growth, and a coupled negative-mode model's separation from the
radiation edge. It also checks reduced width curvature and spreading
counterexamples. The [research assessment](../research/42-self-gravitating-assessment.md)
records the classical EKG numerics and literature results separately.

## Phase 16 extensions

[QuantumScaling.lean](SubcriticalDM/QuantumScaling.lean) checks bulk
scaling powers, matching logarithms, local metric root bounds, exact
cubic truncation tests, scale-setting countermodels, and spectral
implications using Phase 14's atomless proof. The [research assessment](../research/47-quantum-scaling-assessment.md)
keeps gravitational EFT results, UV hypotheses and formal controls separate.

## Phase 17 extensions

[CollectiveGravity.lean](SubcriticalDM/CollectiveGravity.lean) checks
null-momentum kinematics, the portrait's conditional scaling and
criticality coefficients, simple variational and finite spectral
controls, fragmentation budgets and an exact large-count
underdetermination counterexample. It reuses Phase 14's atomless proof
for the independent mass representation. See [proof status](proof-status.md)
and the [research assessment](../research/52-collective-gravity-assessment.md).

## Phases 18 and 19

[PairSupport](SubcriticalDM/PairSupport.lean) adds ten theorems about
overlap, scales and remaining channels. [Recollapse](SubcriticalDM/Recollapse.lean)
adds twelve on energy, trapping, escape rows and cumulative leakage.
The [scope table](proof-status.md) separates these results from field and
gravity calculations. The current inventory contains 286 authored theorems
and 379 audited theorem declarations.

## Phases 20 and 21

[PeriodicLeakage](SubcriticalDM/PeriodicLeakage.lean) adds seven theorems.
[EvaporatingRays](SubcriticalDM/EvaporatingRays.lean) adds nine.
The Phase 21 inventory contained 302 authored theorems and 396 audited
declarations. See [proof status](proof-status.md) for the analytical and
numerical inputs outside the kernel.

## Phase 22

[Counterstream](SubcriticalDM/Counterstream.lean) adds fourteen theorems. The cumulative inventory contains 316 authored theorems and 418 audited declarations. See the [scope](proof-status.md) and [physical derivation](../research/62-hawking-counterstreams.md).

## Phase 23

[StressNoise](SubcriticalDM/StressNoise.lean) adds eighteen theorems, including a finite weighted Cantelli bound. The cumulative inventory contains 334 authored theorems and 436 audited declarations. See [proof status](proof-status.md) and [report 64](../research/64-stochastic-trapping.md).
