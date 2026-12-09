# Phase 9 formal verification

The revised hypothesis is consistent as an abstract transition system. It
asserts a maximum mass for spontaneous stability among a specified set of
channels. The mathematical derivations verify its conditional consequences.
There is presently no independently derived physical obstruction to every
spontaneous mass-reducing transition below a finite mass. No inference about
the physical existence or abundance of dark matter remnants follows.

## Verification method

The [Lean package](../formal/README.md) contains the proofs and reproducible
audit. The [machine-readable inventory](../formal/theorem-inventory.json)
includes each checked statement with its assumptions and direct references.
The [assumption inventory](../formal/assumption-inventory.json) gives each
model input a scope. The [graph](../formal/dependency-graph.md) separates
conditional inputs from theorem dependencies, and the
[Lean axiom audit](../formal/proof-axioms.txt) records the transitive logical
axioms. The Lean build accepted 81 authored theorems. The audit covered 112
theorem declarations, including internally generated ones. Its dependency
set is limited to the standard foundational axioms. The independently
executed Python suite passed all 55 existing tests.

## Verified deductions

### Recoil and support

In the rest frame, the photon has total energy $e$ and momentum magnitude
$e/c$. Energy conservation and an on-shell daughter of mass $d$ give

```math
(Mc^2-e)^2-e^2=d^2c^4,
\qquad e=\frac{M^2-d^2}{2M}c^2.
```

The strictly positive daughter with $d<M$ leaves $0<e<Mc^2/2$. The
$d=0$ recoil case has $e=Mc^2/2$ and still carries a recoiling null
four-momentum on the daughter side. A single photon alone cannot carry the
initial timelike four-momentum. In a balanced radiation state the net
spatial momentum vanishes and the energy budget instead gives
$e=(M-d)c^2$. Two opposite equal-energy photons can kinematically carry
the full energy when there is no massive daughter.

Write $a=\pi\hbar c/(\eta G)$. The postulate $\lambda\leq\eta r_s$
gives $E_{\min}=\pi\hbar c^3/(\eta GM)$. Its value in mass units is
$a/M$. Positive-daughter support in the single-photon model is nonempty
exactly when $M^2>2a$. Applying a gap of the same form to total balanced
radiation gives $M^2>a$. These strict inequalities give
$\sqrt{2\pi/\eta}\,m_P$ and $\sqrt{\pi/\eta}\,m_P$,
respectively. Equality allows only a zero rest-mass daughter in the
respective budget. A full-radiation channel at the boundary needs its own
exclusion for an inclusive stability claim. Kinematic support specifies
possible final four-momenta and leaves microscopic amplitudes undetermined.

The established fixed-background semiclassical model has a soft tail where
it is controlled. A universal restriction on the wavelength of every
outgoing photon would conflict with that tail, as discussed in the
[Hawking treatment](01-mechanism.md) and [Phase 6 derivation](13-geometric-creation-threshold.md).
A restriction on an intermediate resource in every physical history is a
different hypothesis.

### Exact exclusion, overshoot and positive terminal states

A budget prohibits all reducing histories only when every such history
requires more than the maximum available. The formal theorem takes a
uniform necessary floor over the candidate histories. A representative
history or an average can exceed the budget while a feasible history costs
less. An infimum strictly above the budget is sufficient. Equality with
the budget depends on whether the infimum is attained and whether that
history satisfies the other channel conditions. A commuting projection of
the full map gives a separate sufficient construction. An initial state in
the fixed sector stays there under all repeated steps. The physical problem
is to find such a projection and justify commutation for the full dynamics.

An arbitrarily small positive rate leaves a channel open. The timed switch
illustrates exact closure after a prescribed time. Exponential survival
gives a separate example of a positive finite-time survival probability
with asymptotic decay. A suppression estimate alone supplies no exact
statement about stability.

In $M_c$ units the inverse-mass gap gives $y^2\leq x^2-1$.
Every positive daughter of an admissible transition at $1<x<\sqrt 2$
is subcritical. Any $0<y<1$ is admissible for
$x=\sqrt{1+y^2}$, with photon energy $1/(2x)$ in $M_c c^2$
units. The explicit channel model assigns a positive rate to this
particular history and closes all its channels at that daughter mass.
The binary rate assignment is an abstract reachability example. It does
not define a density or a total continuous-time jump rate.
This proves consistency, existence of positive histories and absence of a
universal positive lower bound in the model. Guaranteed positive survival
across a full population would also require control of full disintegration
and a proof of crossing into the stable interval.

### First entry and mergers

For the uniform recoil and balanced kernels, respectively, use $b=2$ and
$b=1$. On $0\leq m\leq M_c$, the verified CDF is
$(m/M_c)^b$, the number density is $b m^{b-1}/M_c^b$, and the
mass-weighted density is $(b+1)m^b/M_c^{b+1}$. The mean is
$bM_c/(b+1)$, the median is $M_c 2^{-1/b}$, the quantile
at probability $q\in[0,1]$ is $M_c q^{1/b}$, and the measure has
zero atom at zero. The first-hit theorem uses the parent-independent
conditional CDF and an explicit probability recurrence. A common upper
bound on active parents provides a positive lower bound on each next
crossing chance. The separate fixed-fraction example starts from
$1.01 M_c$ and $1.30 M_c$ and applies the same factor $0.73$.
Both cross on the first step and produce different terminal masses.
The distributions describe the specified kernels above the gate. The
gap-restricted kernel is distinct and can retain parent dependence.

The merged product obeys the CM invariant relation with specified outgoing
energy and momentum. Using incoming masses $3M_c/4$ and $2M_c/3$
and a balanced outgoing momentum, removing $M_c/2$ in energy units yields
$11M_c/12$ and removing $M_c/4$ yields $7M_c/6$. These are
kinematic budgets. An allowed two-to-at-most-one update strictly reduces the
count in a finite closed list, ruling out a fixed configuration under an
active such step. The proof does not give capture probabilities or a
continuum stationarity theorem.

### Mass moments and gravitational inference

For number measure $dn$ and $I_p=\int M^p\,dn$, the proved weighted
finite and integral comparisons give, with positive finite denominators,

```math
\frac{I_1}{I_0}
\;\leq\;\left(\frac{I_{3/2}}{I_1}\right)^2
\;\leq\;\frac{I_2}{I_1}
\;\leq\; M_c,
\qquad
\left(\frac{I_2}{I_{3/2}}\right)^2\leq M_c.
```

In Lean, the function $r=\sqrt M$ gives the integer powers
$0,2,3,4$. The comparison with $I_0$ requires a finite number
measure, whereas the two upper chain comparisons and the separate ratio
bound use integrable positive-order moments. For bounded mass, finite
$I_1$ guarantees finiteness of the higher moments by pointwise
domination. When $I_0$ is infinite the number-weighted probability
law and its mean are unavailable. For strictly positive marks, equality
through the chain occurs for a population at one mass, and equality in a
bound by $M_c$ requires its positive weighted mass to be concentrated at
$M_c$. The equality reasoning follows strict Jensen or the equality case
of integral Cauchy–Schwarz and is documented here separately from the Lean
inequality proofs.

The two exact rational populations have matching $I_0,I_1,I_{3/2},I_2$
and occupied maxima $1$ and $16/25$. A separate construction admits
gates at $1$ and $2$ for the same nonempty observed support. Mass moments
therefore constrain the activation mass from below under the support
postulate and do not identify it. The field formulas linking observable
statistics to those moments still depend on the adopted gravitational
population model. Lean checks the scale algebra and the zero-count Poisson
formula. The marked Holtsmark and tidal field derivations remain external
to Lean.

## Minimal sufficient model inputs

| Outcome | Independently stated mathematical input | Scope |
|---|---|---|
| Positive interval with no spontaneous mass loss | Positive edge and an independently applicable all-history obstruction on that interval, or full-dynamics sector protection | The assumed channel list must include every physically possible mass-reducing transition |
| Finite upper stability boundary | At least one genuinely open channel at each mass above the edge, in addition to the obstruction below | Support opening alone is insufficient |
| Positive terminal objects | At least one reachable positive daughter in the stable interval | The channel-specific construction proves reachability in the example model. General survival needs additional dynamics |
| Gravitating population | Gravitational coupling for the surviving states and an actual population | An exact gate permits a nongravitating countermodel. Transparency is a separate input |
| Reactivation | Actual absorption or merger capable of raising invariant mass above the edge, and an open channel there | A single absorbed photon with energy $e$ changes the squared mass in $c=1$ units to $M(M+2e)$; the proof assumes such absorption |

Logical nonredundancy is illustrated by the countermodels. Removing
all-channel exclusion permits an electromagnetic-silent state with an open
second channel. Removing positive support above the edge permits a rate
that is zero everywhere. Removing actual positive reachability leaves a
kinematic diagram without populated states. Gravity and absorption require
their own physics. The necessary physical research input is a derived,
invariant obstruction that covers all reducing histories, including soft
and collective emission and disintegration, while allowing genuine decay
above the edge.

## Acceptance answers

| Question | Finding |
|---|---|
| 1. Which previous results are formally verified? | The recoil, support and threshold algebra, overshoot, exact rate and resource arguments, uniform terminal-law consequences, finite merger accounting, mass moment inequalities and counterexamples listed above. |
| 2. Which remain numerical or informal? | The Hawking field derivations, spectral-kernel numerical results, general quantum and stochastic dynamics, coagulation, and full spatial gravity laws. See the [proof status](../formal/proof-status.md). |
| 3. Which physical assumptions are necessary for the major conclusions? | Conservation and on-shell kinematics for recoil. An inverse-mass gap for channel support. A complete exact gate for stability. An actual reachable daughter for occupation. A specified kernel and recurrence for the terminal law. Coupling and mass-support assumptions for gravitational interpretation. |
| 4. Were previous derivations incorrect or incomplete? | The checked quantitative derivations agree. Their scope sharpens at zero daughter mass, at an inclusive all-channel threshold, and where the terminal probability recurrence depends on the specified kernel. Kinematic admissibility alone leaves amplitude open. |
| 5. Does energy conservation establish a stable threshold? | No. Arbitrarily soft kinematic emission is possible at every positive parent mass. |
| 6. Does a geometric resource gap conditionally imply a threshold? | Yes, for the specified support and budget. A physical floor for every reducing history remains missing. |
| 7. Does a threshold imply a universal residual mass? | No. The explicit model realizes distinct terminal masses. |
| 8. Can arbitrarily small positive terminal masses exist? | Yes, in the specified channel model. It has a positive-rate history to every mass in the open subcritical interval. |
| 9. Can mass moments constrain the threshold? | They yield lower bounds if the observed mark measure is supported below the true gate and the moments are identified. |
| 10. Can those moments uniquely identify the threshold? | No. The occupied maximum can differ at fixed moments, and the same occupied distribution permits distinct unoccupied intervals. |
| 11. Which physical principle is missing? | An invariant exact obstruction, or an equivalent protected sector, of the full physical transition dynamics. |
| 12. Is the hypothesis mathematically consistent? | Yes. Lean checks a populated abstract model with an exact gate and positive subcritical terminal states. The microscopic model is still open. |
