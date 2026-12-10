# Phase 11 · Configuration space and gravitational self-support

**Result.** Geometry can change the set of physical field configurations and
the routes connecting them. Localized and propagating states can coexist at
the same total energy, and a particular localized state can lack access to a
specified propagating channel. Neither fact establishes an intrinsic neutral
black-hole mass threshold. The controls in this phase separate existence,
causal accessibility, dynamical transition and absolute stability.

The term geometry refers to the metric, causal structure, asymptotic data and
their dynamics. A material substrate, preferred frame, discrete length or
specific quantum-gravity model is unnecessary for these distinctions.

## Which state space?

Use $X=(\mathcal M,g,\Phi,\Psi,\mathcal B)$, with a spacetime or initial-data
manifold $\mathcal M$, metric $g$, classical fields $\Phi$, a quantum-state
description $\Psi$ where applicable, and boundary and asymptotic information
$\mathcal B$. Supply the field content, equations, gauge identification and
choice of observables as part of the model. Equivalent coordinate
representations describe the same physical configuration. If working with
initial data, induced geometry and extrinsic curvature replace the full
spacetime variables, and a solution supplies the later metric. In a quantum
scattering model one may need a sector or algebra of observables rather than
a list of classical field histories.

1. **Definable configurations** are the tuples allowed by the mathematical representation.
2. **Constraint-satisfying data** are points on the classical Einstein and matter constraint surface, modulo the stipulated gauge transformations.
3. **Solutions** also satisfy the evolution equations and boundary conditions on their domains. The admissibility predicate $\mathcal C_{\rm phys}$ expresses these requirements in the chosen description.
4. **Dynamically reachable configurations** from $X$ are endpoints of legal evolutions with the prescribed initial and external conditions. Different histories cannot be joined merely because their endpoints both solve their own equations.
5. **Stable configurations** are defined against a specified class of perturbations, time evolution or decay channels. Stability is a separate predicate on an admissible configuration.
6. **Radiative targets** $\mathcal S_{\rm rad}(X)$ are admissible outgoing configurations with reduced remaining mass, including all-radiation final states if permitted. Quantum stability requires zero inclusive transition weight into those targets under the full dynamics.

In a parameterized theory write $\mathcal S_\alpha=\{X:\operatorname{Adm}(\alpha,X)\}$
and specify the transition relation independently. Its reachability closure
gives $\mathcal S_{\rm accessible}(X)$. A structural exact closure requires
$\mathcal S_{\rm accessible}(X)\cap\mathcal S_{\rm rad}(X)=\varnothing$.
If reachability is only kinematic, one must also compute or bound the physical
transition map. For a quantum description the analogous sufficient condition
is $P_{\rm red} U P_{\rm loc}=0$ on the relevant subspace for the full
evolution or scattering map $U$, including multiparticle and pure-radiation
states. Individual projectors can be well defined in a model even when a
description by classical trajectories is unavailable.

Vacuum GR provides a well-posed maximal globally hyperbolic development of
suitable constraint-satisfying initial data up to isometry. This is a result
about existence and uniqueness for specified data. It does not construct an
evolution between two proposed endpoint states or classify quantum
accessibility. The Lean project checks the abstract framework, legal paths
and invariant sectors. [G1 and formal scope](../REFERENCES.md#phase-11-spacetime-configurations)

## Geometry and field content constrain each other

In the classical coupled problem the metric obeys
$G_{\mu\nu}+\Lambda g_{\mu\nu}=(8\pi G/c^4)T_{\mu\nu}$ and the fields obey
their own equations and constraints. For example, on a Cauchy slice the
Hamiltonian and momentum constraints involve the intrinsic scalar curvature,
extrinsic curvature and matter energy and momentum densities. In $G=c=1$
units the Hamiltonian constraint is
$R^{(3)}+K^2-K_{ij}K^{ij}=16\pi\rho+2\Lambda$ with the usual sign choice for
the future-normal energy density. The coupled equations allow the fields to
make the causal geometry through which they evolve. Fixed-background wave
equations instead hold $g$ fixed. They determine mode structure, propagation
and boundary-sensitive spectra, with no formation or evolution of the source
included. In semiclassical gravity a specified renormalized stress expectation
and quantum state are needed for a backreaction equation. A background
spectrum by itself cannot fix such a stress or a self-consistent end state.

In general there is no unique local gravitational energy density. In an
asymptotically flat model the ADM mass measures the entire isolated system on
suitable initial data, and the Bondi mass at retarded time decreases with
outgoing flux in its applicable regime. A remaining object's rest mass can
decrease while the total isolated system's energy is conserved. Even the same
positive total energy need not determine the geometry. A member of the Kerr
family with one angular momentum and a Schwarzschild member can have the
same mass. At fixed zero angular momentum and charge the initial
configuration can also differ. Brill constructs time-symmetric vacuum
gravitational-wave data with positive ADM mass, and the vacuum scaling maps
that mass to a selected positive Schwarzschild mass. The initial data have
different free geometric data. Matching ADM charges leaves the dynamical
question open. [G1–G2 and F13](../REFERENCES.md#phase-11-spacetime-configurations)

## Classification of configurations

These classes overlap. For example a boson star is localized, horizonless and
gravitationally self-supported. A statement of linear or energetic stability
below always refers to the stipulated classical model unless a quantum
statement is given.

| Class and examples | Existence, scales and interactions | Stability and possible transitions |
|---|---|---|
| A. Electromagnetic, massless scalar and gravitational waves | Smooth radiative initial data have propagating solutions in their respective classical or linearized equations, subject to constraints. On unbounded asymptotically flat domains the wavelength is set by the data and boundary conditions. Free-wave amplitude and wavelength furnish no intrinsic positive mass scale. Field energy gravitates when coupled, and vacuum gravitational waves carry energy through asymptotic flux. | Wavepackets can spread, scatter, be absorbed or concentrate. Suitable incoming strong data can form horizons. The existence of outgoing states supplies no decay amplitude from a selected source. |
| B. Bound states, solitons and topological configurations | Binding requires an interaction, boundary condition or conserved sector. A linear bound state has a normalizable mode in a specified operator domain. Nonlinear or topological solitons depend on couplings, boundary behavior and often conserved labels. Their permitted masses and radii are model-specific. EM channels depend on the field content. | Stable ground states can occur in their constrained sector. Excited states can emit radiation at fixed charge, and local minima can be metastable. An external drive can change the available energy without changing the conserved label. |
| C. Geons, boson stars, oscillatons, Einstein–Maxwell and Einstein–Yang–Mills solitons | Self-fields support localization in some models. Wheeler's geons use waves and their gravitational field. Mini-boson stars introduce a scalar mass and global phase symmetry. Oscillatons use a real massive scalar. Melvin is cylindrically self-confined along transverse directions. Bartnik–McKinnon uses non-Abelian fields. | Scope differs sharply. Wave leakage, massive scalar radiation, branch instability and collapse are available in examples. Melvin is non-asymptotically-flat with noncompact axial direction. An exact electrovac soliton in the usual isolated strict-stationarity class is obstructed, as below. |
| D. Schwarzschild, Reissner–Nordström, Kerr and Kerr–Newman | Classical solutions have horizons in their allowed mass/charge/spin domain. In geometrized units the subextremal Kerr–Newman bound is $M^2>Q^2+(J/M)^2$; equality gives an extremal horizon of a different normalized geometry. The Schwarzschild family is indexed by all $M>0$. Gravitational couplings and scattering persist; neutral means no net Maxwell charge. | Classical stationary or perturbative stability depends on the family and data. For neutral Schwarzschild the standard state of the quantum field predicts Hawking flux in the controlled semiclassical regime. Extremal zero surface gravity alone is not inclusive stability: rotating superradiant or charged discharge channels require separate checks. Absorption, mergers and backreaction can change the family. |
| E. Fluid stars, ultracompact objects and proposed horizonless replacements | Regular solutions can be obtained with suitable matter and pressure. Buchdahl bounds isotropic static fluids under monotone density and other regularity assumptions. Shell, anisotropic or effective models change those assumptions. Their mass ranges and length scales involve an equation of state, shell parameters or other inputs. Tidal and EM responses differ across models. | Stable fluid branches exist within specified stellar models, and additional branches are unstable. Stable trapping can yield very long-lived wave components; it supplies neither absolute stability nor a general collapse theorem. Proposed condensate stars use extra stress and matching assumptions. Perturbations, collapse and ejection depend on the actual model. |

[Original sources G3–G16 and G20](../REFERENCES.md#phase-11-spacetime-configurations)

### Self-supported solutions and no-go results

- **Isolated regular electrovacuum.** The relevant Lichnerowicz-type result
  uses strict stationarity, a timelike Killing field throughout the region of
  interest, and regular, isolated, globally defined fields with the required
  potentials and asymptotic falloff. In the asymptotically flat
  Einstein–Maxwell setting with the stipulated global hypotheses and no
  singularities, horizons or inner-boundary terms, the no-soliton argument
  yields flat spacetime. The proof uses the field equations to turn a mass
  integral into a boundary or vanishing expression, with rigidity from the
  positive mass theorem. A source, nontrivial flux on a topology invalidating
  global potentials, an ergoregion, an inner boundary or different asymptotics
  changes the premises. Relaxing a premise removes use of that proof. It need
  not produce a solution. In particular it does not prove a universal no-go
  for gravity coupled to nonlinear matter. [G4](../REFERENCES.md#phase-11-spacetime-configurations)
- **Isolated periodic electrovacuum near null infinity.** Bičák, Scholtz and
  Tod's theorem for weakly asymptotically simple, analytic periodic vacuum or
  electrovac solutions gives stationarity in a neighborhood of null infinity.
  In the applicable setting monotone Bondi mass and periodicity force zero
  average outgoing flux over a period, and the positivity of the integrand
  forces zero news there. The stronger stationarity analysis uses regularity
  and field equations. This is not a classification of arbitrary nonsmooth
  or interior solutions, nor of systems with incoming energy or standing
  wave boundary data. Wheeler's original configurations motivate
  self-support in an approximate regime and can leak. The exact Melvin
  solution has different, cylindrical asymptotics. Smooth, horizonless,
  helically symmetric gravitational geons have also been constructed in
  asymptotically AdS with its boundary conditions. Their existence does not
  imply generic nonlinear stability of AdS or an isolated flat-space remnant.
  [G3–G7](../REFERENCES.md#phase-11-spacetime-configurations)
- **Additional matter and conserved structure.** For a complex scalar
  $\Phi=\phi(r)e^{-i\omega t}$, the stress can be stationary although the
  scalar rotates in its internal phase. Massive-field tails with
  $|\omega|<m_b$ in $\hbar=c=1$ units allow localized boson stars.
  The dilute branch and a maximum mass of order
  $m_P^2/m_b$ arise in mini-boson stars, with scales different for
  self-interacting potentials. Branch and perturbation conditions matter
  to radial stability. This is not an all-channel stability theorem for
  generic quantum gravity. A real scalar oscillaton lacks that complex
  phase charge. Nonlinear higher harmonics can lie above the mass threshold;
  outgoing tails give tiny positive scalar mass loss in the analyzed
  isolated configurations. Exactly periodic standing-wave-tail
  constructions require separate boundary and mass conditions. Einstein–Yang–Mills
  has regular particlelike solutions with no ordinary long-range Maxwell
  charge, and linear instabilities of the asymptotically flat
  Bartnik–McKinnon solutions were demonstrated. Thus existence without net
  electromagnetic charge does not imply stability. [G8–G11](../REFERENCES.md#phase-11-spacetime-configurations)

No identified isolated, neutral, near-Planckian configuration in a specified
physical theory has been shown both to retain gravitational interactions and
to have exactly zero accessible spontaneous mass-reducing transition below
a finite critical mass. The examples demonstrate particular mechanisms and
their limitations.

## Causality, topology and stability

A horizon distinguishes possible causal histories. In ingoing
Eddington–Finkelstein coordinates, outgoing radial null rays of fixed
Schwarzschild satisfy $dr/dv=(c/2)(1-r_s/r)$ in the usual orientation.
The sign changes at $r_s$ for every $M>0$. This non-crossing statement for
future signals launched inside the classical future event horizon coexists
with electromagnetic propagation outside. It does not exclude global
quantum transitions from the source or identify Hawking creation with
signals escaping from its interior.

For a map into a topological target, winding can be conserved when the
boundary values are fixed, fields remain regular, and the dynamics preserves
the configuration class. For example the compactified spatial domain
$S^3$ and a Skyrme field valued in $SU(2)$ lead to an integer degree.
Radiation can carry zero winding while a lower-energy core retains the
original winding. Thus a conserved winding can exclude pure radiation in a
different sector without forbidding every mass-reducing state in the same
sector. A stable lowest-energy state at fixed winding can be excited by
absorption without changing its degree. A subsequent decay can preserve
the same charge. In GR, topological censorship restricts certain causal
curves from past to future null infinity under the asymptotic flatness,
global hyperbolicity and energy hypotheses of the theorem. It does not
forbid interior topology or establish a quantum superselection charge.
Classical topology-change results require specified regular cobordisms
and causal hypotheses. Disconnected classical solution families, coordinate
patches or sector drawings do not prove zero quantum transition matrix
elements. [G12–G14](../REFERENCES.md#phase-11-spacetime-configurations)

| Stability notion | What is controlled | Common missing implication |
|---|---|---|
| Linear or spectral | The linearized evolution, spectrum and chosen boundary conditions. | Non-normal transient growth, resonances and nonlinear couplings can matter. No growing normal mode need not give nonlinear or asymptotic stability. |
| Nonlinear dynamical | Evolution near a solution, in a stated norm and permitted perturbation class, sometimes modulo symmetries. | Does not characterize far-from-equilibrium trajectories or quantum amplitudes. |
| Energetic, local or global | A functional on the constrained sector, with a choice of constraints and neighborhood. | A local minimum can coexist with lower reachable states, tunneling, and resonances. A global sector minimum protects against ejection to a lower mass only if all conserved labels and channels are included in the comparison. |
| Quantum stability | In an isolated model a genuine eigenstate can be stationary even when different continuum states exist. | Perturbing the dynamics or coupling to additional fields can turn an embedded eigenstate or quasi-bound state into a resonance. |
| Absolute stability | No spontaneous lower-mass endpoint, including collective and complete-conversion channels, is reachable with nonzero physical amplitude. | Finite experimental accuracy, positive rates that tend to zero, or very long lifetimes do not certify an exact prohibition. |

In regular Schwarzschild exterior evolution there are classical linear
stability theorems under appropriate initial data and gauges. Simultaneously
the in-vacuum calculation predicts Hawking production in its domain of
validity. This supplies a direct caution against identifying classical
stability with decay exclusion. [G15 and R1](../REFERENCES.md#phase-11-spacetime-configurations)

## Electromagnetic and gravitational responses

Stationary neutral stress can gravitate with no classical spontaneous
Maxwell radiation. For example a neutral scalar star in Einstein–scalar
theory supplemented by a source-free Maxwell field has a consistent
$F_{\mu\nu}=0$ background. In Einstein–Maxwell theory an uncharged
Schwarzschild background also has $F_{\mu\nu}=0$. Both still give an
equation for Maxwell perturbations on their geometry, so gravitational
lensing, scattering and possibly absorption remain separate response
questions. A horizon can absorb electromagnetic waves in the classical test
field problem while the stationary classical background emits none.
Neutrality, electromagnetic transparency, lack of emission and lack of
absorption are independent distinctions. Quantum creation through changing
geometry and non-electromagnetic mass loss require additional analysis.
These examples establish compatibility of gravitational interaction with
restricted classical electromagnetic silence. They do not prove a
transparent stable black hole. [G8, G16 and R3](../REFERENCES.md#phase-11-spacetime-configurations)
