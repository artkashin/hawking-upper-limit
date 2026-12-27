# Does Hawking particle creation have an upper physical limit?

Independent research project. Scope: a neutral, nonrotating, isolated black hole in asymptotically flat spacetime. The project uses classical gravity and quantum fields on curved backgrounds where controlled. Hawking radiation from astrophysical black holes is a semiclassical prediction without direct experimental confirmation.

**Result:** No established upper limit on the production mechanism was found. In its domain, the usual calculation has an open soft photon tail. At small mass loss of semiclassical control leaves the endpoint undetermined. A hypothetical all-channel mechanism that vanishes exactly would require independently specified dynamics, and no stable remnant is inferred here.

## Read and reproduce

- [Formal assessment](CONCLUSIONS.md), [hypothesis](HYPOTHESIS.md), [facts](FACTS.md), [assumptions](ASSUMPTIONS.md), [limitations](LIMITATIONS.md), [counterexamples](COUNTEREXAMPLES.md), and [open questions](OPEN_QUESTIONS.md).
- [Derivation and soft photons](research/01-mechanism.md), [upper limits and backreaction](research/02-limits-and-backreaction.md), [experiment methods and results](research/03-experiments.md), and [annotated bibliography](REFERENCES.md).
- Source code is in [models](models/) and [experiments](experiments/). Generated CSVs, plot, and test records are in [results](results/).

From the repository root, using Python 3.11 or newer:

    python -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    python -m experiments.run
    python -m unittest discover -s tests -v

On Windows PowerShell, activate with .venv\Scripts\Activate.ps1. Experiments run without external services or datasets once dependencies are installed. Validated versions are in results/environment.txt. Re-running overwrites the generated analysis files, with no random sampling. The delivered tests.txt records the verification run.

The plots use fixed scales and illustrative parameters; a graph floor or floating-point underflow is never used to detect exact zeros. All Planck units are dimensional reference units, without assuming a Planck cutoff.

## Phase 2: Nonadiabatic Hawking radiation

[Exact conformal flux and particle transformation](research/04-nonstationary-derivation.md) · [Dynamical shutdown and balance closures](research/05-dynamical-shutdown.md) · [Numerical results and convergence](research/06-phase2-results.md)

    python -m experiments.nonstationary
    python -m unittest discover -s tests -v

Phase 2 writes to results/phase2. It derives the Schwarzian flux, evaluates full finite-history Bogoliubov spectra and selected outgoing packets, and evolves three reduced backreaction closures. Exact local flux cessation is possible under identifiable conditions. Rapid evolution alone produces no general all-channel shutdown.

## Phase 4: Photon-production rate and finite energy budgets

[Baseline and spectra](research/07-photon-budget.md) · [Rate limits and jumps](research/08-rate-limits-and-stochastic.md) · [Results and reproduction](research/09-phase4-results.md)

    python -m experiments.photon_budget
    python -m unittest discover -s tests -v

Use --rebuild-greybody to repeat the independent spin-one scattering calculation. Output files are in results/phase4. Earlier phases remain unchanged apart from links and cumulative conclusions.

## Phase 5: Energy–spacetime exclusion

[Dimensions, invariant candidates and counterexamples](research/10-energy-spacetime-invariants.md) · [Quantum exclusion and Hawking application](research/11-exclusion-and-Hawking.md) · [Literature, compatibility and tests](research/12-principles-and-tests.md)

    python -m experiments.exclusion
    python -m unittest discover -s tests -v

Results are in results/phase5. The scope is fundamental physics and transition admissibility, with no cosmological population modeling.

## Phase 6: Geometric creation threshold

[Wavelength and exact kinematics](research/13-geometric-creation-threshold.md) · [Reachability and mergers](research/14-endpoints-and-reactivation.md) · [Results and reproduction](research/15-phase6-results.md)

    python -m experiments.geometric_threshold
    python -m unittest discover -s tests -v

Outputs are in results/phase6. The postulated wavelength gap is studied as a separate model alongside the unchanged semiclassical baseline. No final mass is imposed.

## Phase 7: Gravitational granularity

[Spatial statistics](research/16-gravitational-granularity.md) · [Detectors and conditional motion](research/17-detectors-and-conditional-dynamics.md) · [Results and reproduction](research/18-phase7-results.md)

    python -m experiments.granularity
    python -m unittest discover -s tests -v

Outputs are in results/phase7. This branch assumes hypothetical gravitational point masses and is independent of the origin and evaporation questions.

## Phase 8: Subcritical Black Hole Dark Matter Hypothesis

[Revised activation and first crossing](research/19-subcritical-activation-and-crossing.md) · [Coagulation and reactivation](research/20-coagulation-and-reactivation.md) · [Marked gravity and inference](research/21-marked-gravity-and-inference.md) · [Reproduction and results](research/22-phase8-results.md)

    python -m experiments.subcritical
    python -m unittest discover -s tests -v

This branch preserves the previous phases and tests an upper stable mass boundary as an input, separately from attempts to establish the physical mechanism. Outputs are in results/phase8.

## Phase 9 formal verification

[Research assessment](research/23-formal-verification.md) · [Lean setup and reproduction](formal/README.md) · [Theorem inventory](formal/theorem-inventory.json) · [Proof status](formal/proof-status.md)

The Lean project checks recoil, conditional activation support, subcritical
overshoot, exact stability in abstract models, and mass-moment inference.
The proof audit separates standard logical axioms from independently stated
model inputs.

## Phase 10 fundamental quantum creation resources

[Resource definitions and derivations](research/24-creation-resource.md) · [Candidate assessment and falsification](research/25-creation-resource-assessment.md) · [Formal proofs and reproduction](formal/README.md)

    python -m experiments.creation_resource
    python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

The formal results separate support, the resource cost of a candidate history,
and a nonzero amplitude. The calculations cover arbitrary real power-law
exponents and the conditional inverse-mass energy and action thresholds.
Phase 10 outputs are in [results/phase10](results/phase10/).

## Phase 11 spacetime geometry and admissible configurations

[Configuration classes and gravitational self-support](research/26-spacetime-configurations.md) · [Spectral geometry and six controls](research/27-spectral-geometry-and-models.md) · [Assessment, falsification and reproduction](research/28-configuration-assessment.md)

    python -m experiments.geometry_configurations
    python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

[Phase 11 results](results/phase11/) compare a genuine guide cutoff,
Schwarzschild Maxwell scattering, Newtonian self-gravity, a smooth
stability bifurcation and a dressed state meeting a continuum.

## Phase 12 gravitationally dressed states and spectral thresholds

[Friedrichs reconstruction and gapless control](research/29-friedrichs-threshold-and-gapless-spectrum.md) · [Dressed states, BICs and reactivation](research/30-embedded-states-and-reactivation.md) · [Gravitational assessment and reproduction](research/31-gravitational-dressing-assessment.md)

    OPENBLAS_NUM_THREADS=1 python -W error -m experiments.dressed_spectra
    python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

[Phase 12 results](results/phase12/) reproduce the scalar threshold and compare
edge exponents, inclusive channel rank, nonlinear feedback, finite-volume
survival and externally excited dynamics.

## Phase 13 geometric origin of protected gravitational sectors

[Gravitational constraints and physical channels](research/32-gravitational-constraints-and-channels.md) · [Continuous masses, branches and response](research/33-geometric-branches-and-response.md) · [Assessment and reproduction](research/34-geometric-protection-assessment.md) · [Primary sources](research/35-geometric-sector-references.md)

    python -m experiments.geometric_sectors
    python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

Gravity's known constraints do not derive an all-channel protected neutral
sector. If arbitrarily light daughters and their radiation can share the
full sector, its available channel energies have infimum zero. The
[Phase 13 results](results/phase13/) test gravitational energy balance,
angular flux, spectral response, and reactivation in one fixed Hamiltonian.

## Phase 14 continuous stable mass sectors and quantum field theory

[Mass spectra and localization](research/36-continuous-mass-and-localization.md) · [Inclusive analyticity and thresholds](research/37-transition-analyticity-and-thresholds.md) · [Assessment and all 20 answers](research/38-continuous-sector-assessment.md) · [Primary sources](research/39-continuous-mass-references.md)

    python -m experiments.continuous_mass
    python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

Identical continuous two-point spectra can have different excitation
interpretations. Under common analytic amplitudes and positive measured
channel weights, an exact inactive interval cannot precede activation of
those same channels. [Phase 14 controls](results/phase14/) distinguish
changes in physical support from analytic amplitude zeros.

## Phase 15 self-gravitating configurations and spectral bifurcations

[Vacuum and matter comparisons](research/40-vacuum-and-self-gravitating-families.md) · [Equilibria, diagrams and spectra](research/41-boson-star-branches-and-spectra.md) · [Assessment and all 24 answers](research/42-self-gravitating-assessment.md) · [Primary sources](research/43-self-gravitation-references.md)

    OPENBLAS_NUM_THREADS=1 python -m experiments.self_gravitating
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

The spherical Einstein–Klein–Gordon solve reproduces the first maximum of
the nodeless mini-boson star branch and locates matched masses on opposite
sides of the radial stability change. [Numerical data and diagrams](results/phase15/)
separate that classical instability from a radiation threshold.

## Phase 16 quantum breaking of gravitational scale invariance

[Effective action and corrected geometry](research/44-quantum-gravitational-scaling-and-effective-geometry.md) · [Running and spectra](research/45-running-scales-and-quantum-spectral-controls.md) · [Physical consistency](research/46-quantum-gravity-approaches-and-consistency.md) · [Assessment and all 24 answers](research/47-quantum-scaling-assessment.md) · [Primary sources](research/48-quantum-scaling-references.md)

    OPENBLAS_NUM_THREADS=1 python -m experiments.quantum_scaling
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

Quantum scale dependence does not establish a finite invariant mass
threshold. The [Phase 16 data and diagram](results/phase16/) compare a
controlled local curvature contribution, changes under RG scale setting,
and a quantum spectral boundary in a specified contact interaction.

## Phase 17 quantum gravitational binding and collective dynamics

[Gravitons and relativistic binding](research/49-gravitons-and-relativistic-binding.md) · [Corpuscular scaling and finite-size spectra](research/50-corpuscular-portrait-and-many-body-spectra.md) · [Escape, fragmentation and gapless channels](research/51-escape-fragmentation-and-channel-space.md) · [Assessment and all 24 answers](research/52-collective-gravity-assessment.md) · [Primary sources](research/53-collective-gravity-references.md)

    OPENBLAS_NUM_THREADS=1 python -m experiments.collective_gravity
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

[Phase 17 results and verification](results/phase17/README.md) compare
massless invariant-mass kinematics, relativistic variational controls,
large-count corpuscular relations, a finite interacting dimer, and an
explicit infinite escape channel. Agreement with selected large-mass
Hawking powers does not determine the microscopic endpoint. No controlled
pure-gravity construction of a stable mass interval was found.

## Phases 18 and 19 · Pair production, recollapse and open systems

| Issue | Research | Reproduce and inspect |
|---|---|---|
| [#1](https://github.com/artkashin/hawking-upper-limit/issues/1) | [Stationary Schwinger threshold](research/54-critical-schwinger.md) and [gravitational channel ledger](research/55-gravitational-channels.md) | [Rates and flux estimate](results/phase18/thresholds.png) · [Verification](results/phase18/verification.txt) |
| [#2](https://github.com/artkashin/hawking-upper-limit/issues/2) | [Self-consistent discharge and recollapse](research/56-pair-recollapse.md) and [recurrence in open space](research/57-open-recurrence.md) | [Survival and currents](results/phase19/recurrence.png) · [Verification](results/phase19/verification.txt) |

The static voltage threshold is exact in its scattering problem. An open
system can sustain internal oscillations with localized spectral support.
Neither result derives a finite stable mass interval for neutral gravity.
See the [source review](research/58-pair-production-references.md) and
[formal scope](formal/proof-status.md).

From the repository root with the pinned Python dependencies and the
[Lean environment](formal/README.md) installed, run

    OPENBLAS_NUM_THREADS=1 python -m experiments.critical_schwinger
    OPENBLAS_NUM_THREADS=1 python -m experiments.recollapse
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

## Phases 20 and 21 · Persistent motion and repeated trapping

| Investigation | Main test | Results |
|---|---|---|
| [Phase 20](research/59-gravitational-oscillations.md) · [#3](https://github.com/artkashin/hawking-upper-limit/issues/3) | Compute the self-consistent radial modes and solve for their first outgoing harmonics | [Harmonics](results/phase20/harmonics.png) · [Checks](results/phase20/checks.json) · [Verification](results/phase20/verification.txt) |
| [Phase 21](research/60-self-gravitating-hawking-rays.md) · [#4](https://github.com/artkashin/hawking-upper-limit/issues/4) | Test repeated trapping in coupled semiclassical dilaton gravity and audit the separate 4D energy argument | [Rays](results/phase21/rays.png) · [4D control](results/phase21/exterior.png) · [Verification](results/phase21/verification.txt) |

The two perturbed soliton modes have outgoing nonlinear harmonics.
In the soluble evaporation model an outward-expanding ray cannot become
future trapped again after the last infall. The microscopic 4D question
remains open. [Primary literature](research/61-oscillation-and-evaporation-references.md)
and [Lean scope](formal/proof-status.md) separate the different levels of evidence.

Reproduce from the root with the pinned environment and checked-in Phase 4 table.

    OPENBLAS_NUM_THREADS=1 python -m experiments.radiating_modes
    OPENBLAS_NUM_THREADS=1 python -m experiments.evaporating_rays
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

## Phase 22 · Can Hawking radiation supply its own counterstream?

[Analysis](research/62-hawking-counterstreams.md) · [Sources](research/63-counterstream-references.md) · [Figure](results/phase22/counterstream.png) · [Data](results/phase22/checks.json) · [Verification](results/phase22/verification.txt)

A Schwarzschild barrier returns part of a Maxwell pulse. Near the regular future horizon the stationary positive-luminosity state gives a negative source for radial focusing. Two photon stress fits extend that sign through the exterior. Prescribed positive infall can capture a late ray, with a strong dependence on arrival time. No microscopic endpoint follows.

From the project root with the Phase 4 table present

    OPENBLAS_NUM_THREADS=1 python -W error -m experiments.counterstream
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

## Phase 23 · Stress fluctuations and stochastic trapping

[Trapping and counterexamples](research/64-stochastic-trapping.md) · [4D resolution and escape](research/65-noise-and-escape.md) · [Sources](research/66-stress-noise-references.md)

An outgoing dilaton derivative can reverse in a specified two-dimensional stochastic model. Two sources with identical full covariance disagree about whether reversal is possible. The four-dimensional flat-space measurement depends on resolution. For the stationary photon barrier any finite reflected count leaves a positive chance of escape in an open thermal mode. No physical probability for black-hole reformation follows.

[Fluctuations](results/phase23/fluctuations.png) · [Resolution](results/phase23/resolution.png) · [Data](results/phase23/checks.json) · [Verification](results/phase23/verification.txt)

From the repository root with the pinned packages and the Phase 4 table

    OPENBLAS_NUM_THREADS=1 python -W error -m experiments.stress_noise
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
    cd formal
    python3 scripts/verify.py

## Phase 24 · Finite-mass mirrors and external escape

[Vacuum reaction and stability](research/67-mirror-shutdown.md) · [Daughters and gravitational waves](research/68-external-escape.md) · [Figure](results/phase24/shutdown.png) · [Checks](results/phase24/checks.json) · [Verification](results/phase24/verification.txt)

The one-sided mirror approaches a quiet accelerated runaway. A passive transparent mirror returns to inertial motion. Neither selects a protected low-mass interval. A separate 4D calculation tests transmission of long gravitational waves. Internal conversion alone does not establish escape.

    OPENBLAS_NUM_THREADS=1 python -W error -m experiments.mirror_shutdown
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v

## Phase 25 · Graviton thresholds and internal return

[Recoil and selection rules](research/69-graviton-threshold.md) · [Two-graviton dynamics](research/70-bound-pair.md) · [Figure](results/phase25/pairs.png) · [Checks](results/phase25/checks.json) · [Verification](results/phase25/verification.txt)

Two spin-zero states cannot exchange energy through a single outgoing graviton in an isolated two-body decay. A bound-pair model admits a two-graviton transition through virtual quadrupoles. Coherent internal return does not suffice to close it. No critical mass for a neutral black hole is established.

    OPENBLAS_NUM_THREADS=1 python -W error -m experiments.graviton_threshold
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v

## Phase 26 · Interference during fragmentation and return

[Exact cycle and stability](research/71-cyclic-interference.md) · [Two-graviton response](research/72-graviton-interference.md) · [Figure](results/phase26/interference.png) · [Checks](results/phase26/checks.json) · [Verification](results/phase26/verification.txt)

Two embedded levels in a symmetric continuum model support exact conversion and return. A symmetry-preserving pair transition between the levels can still radiate. The two-path and virtual-level tests distinguish cancellation at one frequency from protection across an open spectrum.

    OPENBLAS_NUM_THREADS=1 python -W error -m experiments.cyclic_interference
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v

## Phase 27 · Quantum Birkhoff tests and four-graviton emission

[Exterior observables and clocks](research/73-quantum-birkhoff.md) · [Four-graviton calculation](research/74-four-graviton.md) · [Figure](results/phase27/birkhoff.png) · [Checks](results/phase27/checks.json) · [Verification](results/phase27/verification.txt)

Equal spherical mass data and identical two-insertion response can coexist with a strictly positive four-graviton transition in a rotationally invariant model. A separate control protects the specified tidal probes to all orders by factorization. Neither calculation supplies a microscopic black-hole interior.

    OPENBLAS_NUM_THREADS=1 python -W error -m experiments.quantum_birkhoff
    OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
