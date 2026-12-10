# Phase 10 · What would a quantum creation resource have to be?

**Assessment.** No independently established resource floor has been found for
every spontaneous mass-reducing transition of an isolated neutral black hole.
Energy accounting can close a channel exactly when a universally necessary
cost exceeds its independently defined budget. The cost and its universality
are the missing physics. An emitted quantum's energy, the strength of the
coupling, the invariant energy of an entire transition, and a bound on a
history's temporary resource demand are different quantities.

## A history test that avoids circularity

Fix an initial asymptotic rest mass $M$, a field and gravitational state,
boundary conditions without an incident drive, and a collection of final
sectors with smaller remaining mass. Include the pure-radiation sector. Let
$\mathcal H(M)$ be candidate transitions specified by those data and
independent kinematic, boundary and symmetry constraints **before** applying
the proposed resource exclusion. In a classical or effective model histories
can be trajectories or physical field configurations. In quantum field
theory a history description additionally requires an operational or
operator definition, for example complete scattering sectors and a
gauge-invariant criterion on their accessible intermediate states. Individual
diagrams or paths in a path integral do not independently define accessible
physical states.

For a real-valued candidate cost $R[h]$ and a separately defined budget $B(M)$,
write

    R_inf(M) = inf { R[h] : h in H(M) }.

The Lean definition of the floor uses a lower bound for all candidates and,
when claiming an actual infimum, a witness within every positive slack.
The latter proves nonemptiness. For an empty candidate set, exclusion is
already due to the independent definition of the space. The extended-real
convention $\inf\varnothing=+\infty$ would add no evidence for a resource law.

- If every realizable history must have $R[h]\le B(M)$, then
  $B(M)<R_{\inf}(M)$ implies exact exclusion.
- If $B(M)=R_{\inf}(M)$ under an inclusive budget, accessibility at the equality
  requires that some candidate attain the infimum. Actual nonzero probability
  still requires dynamics.
- With a strict budget $R[h]<B(M)$ and a nonempty family approaching its
  floor, $R_{\inf}(M)<B(M)$ is equivalent to at least one affordable
  candidate. Exact activation above the boundary requires an additional
  existence statement about a physical transition.
- A typical value, average, maximum, or a gap for one channel cannot replace
  a common lower bound across the union of all relevant channels.

Use an asymptotically defined mass or energy for the isolated system. A
bound at infinity can be compared with a local cost only after specifying
the localization, observer and matching prescription. Renormalized local
stress can have either sign. No positive, additive, gauge-independent
gravitational energy density is available for general spacetime. Even in
spherical symmetry a quasi-local mass and its flux require a specified
region and evolution. A candidate peak cost such as
$\inf_{h}\sup_t E_{\rm region}(h,t)$ has physical content only if
$E_{\rm region}$ and the admissible region are operational, if its bound
follows from the conserved energy, and if no other process avoids the
region. An off-shell denominator is no evidence for a temporary withdrawal
from the mass budget. [Background sources R2, R5, R11 and R12](../REFERENCES.md)

### Resource infima and their scope

| Candidate cost | What can be established | Scope of the inference |
|---|---|---|
| Outgoing photon energy at infinity | Infimum zero in the recoil kinematics at every $M>0$. Also zero over the support of the photon spectrum in the controlled semiclassical regime. | Soft kinematic witnesses have positive daughter mass. A probability statement applies to energy intervals, not a single exact energy in a continuum. |
| Total outgoing energy of a balanced group | Infimum zero for arbitrarily soft back-to-back pairs in kinematics. Complete disintegration instead uses the whole budget in its CM frame. | Neither construction supplies an amplitude. A floor per quantum must cover every multiplicity and all other channels to protect stability. |
| Toy cost $F(M)+E_\gamma$ | Infimum $F(M)$ on the very same soft recoil candidate set, so positivity is compatible with soft output as a mathematical statement. | No physical energy storage or gravitational law follows from choosing this functional. The cost assignments do not determine the rate. |
| Invariant rest threshold | For a specified massive pair with no other energy source, the initial invariant energy must reach $2mc^2$. | A property of the final massive sector. A hard scattering can also yield arbitrarily soft individual photons. It gives no universal threshold for massless channels. |
| Rotation action $|g|\Delta t$ | Infimum zero over nonzero transition probabilities of the explicit two-state model. | The counterexample concerns general quantum dynamics. It does not construct an evaporating geometry. |
| Localization, curvature and causal constraints | Classical geometry supplies invariants and conditional bounds for specified configurations. | No general cost on an independently defined near-Planckian Hawking history space is available. The physical $R_{\inf}(M)$ remains undetermined. |
| Physical intermediate energy or correlation cost | Defined in engineered models where the Hilbert-space partition or work reservoir is specified. | No all-channel minimum has been derived for a self-consistent evaporating Schwarzschild source. |

## Hawking production and physical scales

The original derivation relates positive-frequency in-modes on past null
infinity to positive and negative frequencies in a late out basis. For a
linear field in the in-vacuum the expected count of an outgoing normalized
packet is the squared norm of its Bogoliubov $\beta$ row. A zero row entails
zero production in that free-field packet. Exact stability of the source
would additionally require the inclusive amplitude into every
lower-mass final sector to vanish in the full coupled dynamics.

In the stationary late-time approximation, a past affine null coordinate
$U$ is related to the asymptotic retarded clock $u$ by
$U\simeq U_H-C e^{-\kappa u}$. The near-horizon logarithm and the vacuum
condition control mode mixing. In a geometric-optics backward trace an
outgoing phase $\omega u$ has precursor frequency magnitude
$\omega/|dU/du|$. It can become large for arbitrarily small fixed outgoing
$\omega$ at sufficiently late $u$. This is a label of backward-propagated
field modes in a chosen normalization and vacuum prescription. It is not
a measured local energy payment. Static detectors with vanishing lapse
give a different large frequency statement. The descriptions of local
particles and renormalized stress also depend on state and observer. No
literal pair creation and separation event at a definite horizon point is
necessary in the derivation. [Hawking and scaling arguments R1–R5](../REFERENCES.md)

With an asymptotic time normalization, $r_s=2GM/c^2$ is the classical horizon
areal radius and $\kappa=c^3/(4GM)$ is the peeling rate, in inverse seconds.
The corresponding acceleration convention is $c\kappa$. The time
$\tau_H=1/\kappa$ characterizes exponential peeling, and the curvature
invariant at the horizon is $12/r_s^4$. The formulas are exact for the
specified stationary Schwarzschild solution. The areal radius does not
specify a material emitter size, a causal support condition for every
process, a local detector's measurement time, or a clock for horizonless
geometries. In a dynamical geometry the peeling rate depends on the ray
map and need not equal this stationary scale. Phase 2 already separates
instantaneous local flux from the global amplitude. [Nonstationary derivation](04-nonstationary-derivation.md)

Extended packets can have bandwidth $\Delta\omega$ arbitrarily small if the
measurement window grows. Localization of a packet in time requires
bandwidth and causal propagation, and a requirement of compact spacetime
support is much stronger than a positive-frequency restriction. A detector
with switching function $\chi$ samples a two-point function through an
integral of $\chi(\tau)\chi(\tau') e^{-i\Omega(\tau-\tau')}$ times the
pulled-back Wightman function. That detector's gap, interaction time and
switching energy are not production resources for every outgoing mode.
In exterior scattering the Schwarzschild barrier makes low-frequency
photon transmission small and positive. Trans-Planckian sensitivity and
UV-modified mode conversion constrain extrapolations. Robustness examples
and cutoff models require their own state, dispersion or scale separation
assumptions. None demonstrates a compulsory, fixed proper preparation
region or an all-channel threshold at small $M$. [Sources R3, R6–R10, F10 and F12](../REFERENCES.md#phase-10-creation-resources)

## Energy ceilings and gravitational localization

With signature $(-,+,+,+)$ a photon's momentum has $p^2=0$. An observer with
four-velocity $u$ measures $E_u=-p\cdot u$. That contraction is invariant
when both arguments transform together. Changing the observer changes the
measurement. Along the same null direction a boost can multiply $E_u$ by
$e^\chi$ for an appropriate signed rapidity $\chi$. Neither $\hbar\omega$
nor $c/\nu$ supplies an observer-independent absolute limit. A cutoff in a
source rest frame, or using the asymptotic time of a given geometry, is
relational and potentially meaningful. It is then a claim about a
particular source or process. Modified boost laws would add new kinematics.

For two massless momenta, the invariant squared CM energy is
$-c^2(p_1+p_2)^2=2 E_1E_2(1-\cos\theta)$. For opposite photons it is
$4E_1E_2$ and the boost factors cancel. Kinematics provides no upper bound
on it. Classical GR can produce trapped surfaces for sufficiently
concentrated colliding radiation or highly boosted objects at suitable
impact parameter. This changes the possible scattering outcomes and the
appropriate description of a localized interaction. It does not prohibit
high incoming invariant energy or imply that boosting a single free
photon creates a trapped surface. Classical examples do not settle the
quantum regime. [Sources F5, F6 and Y5–Y6](../REFERENCES.md#phase-10-creation-resources)

A heuristic localization argument compares a length of order
$\hbar c/E$ with a Schwarzschild length of order $GE/c^4$. Their crossing
has Planck dimensions and can motivate an operational restriction under
specified measurement and collapse assumptions. It is not a universal
proof that a wavepacket of energy $E$ has radius $\hbar c/E$, that its
geometry has future trapped surfaces, or that its formation amplitude
vanishes. A packet can be long, diluted, or part of outgoing radiation.
A curvature cutoff would be a different postulate. One needs the
curvature scalar or other invariant, domain, and interaction law. Scalar
polynomial curvature invariants can all vanish in nontrivial Lorentzian
geometries. A general maximum local action density faces additional
problems of boundary terms, regions and foliation. In vacuum GR the
Einstein–Hilbert Ricci scalar vanishes even in a curved Schwarzschild
exterior. Multiplying a freely chosen density bound by a chosen volume
does not derive a transition cost. [Sources F7, F8, R12 and X10](../REFERENCES.md#phase-10-creation-resources)

Maximum force or power proposals use geometric or measurement
specifications. Arguments and counterexamples in GR depend on what is
meant by the local force, a horizon tension, or an integrated flux.
A finite positive upper bound on power is compatible with arbitrarily
slow positive energy transfer. Even a demonstrated upper bound on
physically localizable energy would need a separate reason that every
emitting history *requires* a configuration above that bound. The
Planck energy $\sqrt{\hbar c^5/G}$ is used here as a dimensional reference.
[Sources F9 and R19](../REFERENCES.md#phase-10-creation-resources)

## Exact thresholds from posited resource laws

With $A>0$ assume every candidate history requires at least
$E_{\rm req}=A\hbar c^3/(GM)$, measured in the same energy as the
available $Mc^2$. Then equality occurs at

    M_c^2 = A hbar c/G,
    M_c = sqrt(A) m_P.

The ratio $E_{\rm req}/E_{\rm avail}=A(m_P/M)^2$ is monotone. A strict
budget closes the model at and below $M_c$. An inclusive budget needs
the separate equality analysis above. With a uniform inverse-mass floor
on all histories, a single softer photon or a collection of soft photons
cannot bypass it by construction. The floor is stronger than the Phase 6
per-output wavelength bound. For that different per-photon assumption
$A=\pi/\eta$ and single-photon recoil permits at most $Mc^2/2$ with a
positive daughter, giving the extra $\sqrt{2}$ factor. This phase keeps
$A$ symbolic. Fitting $A$ to set the threshold would give no independent
physical evidence.

More generally set $x=M/M_0$ where $M_0>0$ is a stated reference mass,
and put $R_{\rm req}=R_0 A x^{-p}$ and $R_{\rm avail}=R_0 B x^q$ in one
common resource unit $R_0$. With positive $A,B$:

| Exponent | Strict accessibility in the algebraic model |
|---|---|
| $s=p+q>0$ | Above the unique edge $x_c=(A/B)^{1/s}$. |
| $s=0$ | All positive masses if $A<B$, and none otherwise. |
| $s<0$ | Below $x_c$, with reverse direction. |

A nonmonotone functional can have multiple disjoint stable intervals.
Dimensions and Schwarzschild scaling only suggest candidate powers.
Neither selects the functional, coefficient or amplitude.

### Action and deadline

Direct substitution gives $Mc^2\tau_H=4GM^2/c$ and hence
$Mc^2\tau_H/\hbar=4(M/m_P)^2$. If one separately postulates a minimum
$S_*>0$ of a physical energy-times-duration resource, imposes an
invariantly defined deadline $\Delta t\le\tau_H$, and bounds that energy by
$Mc^2$, the action budget has a crossing at
$M_c=(m_P/2)\sqrt{S_*/\hbar}$. Equivalently under the deadline, the minimal
energy in this model is $S_*/\tau_H=(S_*/4)c^3/(GM)$ and the inverse-mass
coefficient is $A=S_*/(4\hbar)$. Remove the deadline and for every small
positive energy $E$ the finite duration $S_*/E$ satisfies the product
requirement. Relating a proper material interaction duration to a
stationary clock at infinity is an additional physical step.

For a closed two-level model $H=g\sigma_x$, the transition probability
at $\theta=|g|t/\hbar$ is $\sin^2\theta$. It is positive at arbitrarily
small positive $\theta$. Orthogonalization occurs first at $\theta=\pi/2$,
consistent with an orthogonal-state quantum speed limit. Conditioning on
the final measurement outcome does not make the premeasurement state
orthogonal to the input. This separates quantum speed limits for finite
distinguishability from a minimum action for a nonzero amplitude.
$\hbar$ sets units for phase and commutators and is not an indivisible
increment of action. The matrix model concerns a well-defined integrated
coupling and does not identify it with the mass energy of a black hole.
[Sources Q6 and F11](../REFERENCES.md#phase-10-creation-resources)

### Physical intermediate configurations

An excluded real intermediate population does not generally exclude a
transition. At fixed total energy $E$ in a split Hilbert space, formally
eliminating a sector $Q$ leads to an effective term
$PHQ(E-QHQ)^{-1}QHP$ in the projected equations when the inverse exists.
One intermediate eigenvalue $\Delta>E$ gives a nonzero coupling factor
$g_1g_2/(E-\Delta)$ when both vertices couple. This is resolvent algebra
at fixed energy. It does not describe borrowing real energy or demonstrate
that any particular gravitational scattering process exists. It shows
why a classical barrier or a closed on-shell subchannel alone cannot
guarantee an exact selection rule. To establish stability this way,
show that the full effective evolution or scattering operator has an
invariant protected subspace, or prove that every physical transition to
the lower-mass sector demands the inaccessible resource. Phase 9 already
verified the consequence of full-map commutation with a projector.
[Prior formal results](23-formal-verification.md)
