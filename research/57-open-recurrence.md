# Phase 19 · Can internal conversion continue forever in open space?

**Answer.** Yes in a controlled quantum model with suitable localized spectral weight. Two distinct localized eigenvalues allow indefinitely oscillating observables without a wall. A single dressed eigenstate can be stationary. In the leaking control, repeated conversion and some reabsorption coexist with complete eventual escape. No gravitational principle selecting the protected spectrum has been established. [Classical and QED controls](56-pair-recollapse.md) · [Sources](58-pair-production-references.md).

## One Hamiltonian per control, no time-dependent gate

Extend the Phase 17 half-line calculation to two interconverting configurations. On $\mathbb C^2\oplus\ell^2(\mathbb N_{\ge1})$ take

$$
H_{\rm loc}=\begin{pmatrix}d&t\\t&d\end{pmatrix},\qquad
(H_{\rm lead}\psi)_n=3\psi_n-\psi_{n-1}-\psi_{n+1},\quad
V=-|1\rangle(g\langle G|+h\langle P|)+{\rm h.c.}
$$

The uncoupled lead starts at site 1 with missing neighbor zero. The other end is infinite. $G$ denotes a localized gravitational proxy, $P$ a normalized local multiparticle configuration. These labels and the finite band $[1,5]$ are supplied. There is no metric or gravity derivation of the lead dispersion. The bounded self-adjoint operator generates unitary evolution. The same links permit conversion, escape and reabsorption. Energy and time are in hopping and inverse hopping units, $\hbar=1$.

The surface resolvent satisfies $w=1/(z-3-w)$ with $w\sim1/z$ at infinity. On the upper lip $w=(E-3-i\sqrt{4-(E-3)^2})/2$. Eliminating the lead gives
$$
R(z)=[zI-H_{\rm loc}-w(z)vv^T]^{-1},\quad v=(g,h)^T.
$$
For real links the continuum density of the local amplitudes for initial $G$ is $-\mathrm{Im}\,R(E+i0)e_G/\pi$. Integrate against $\exp(-iEs)$ at time $s$. Add every atom using its projected residue. For a unit local null vector $b$ of the inverse resolvent outside the band, the tail is $-(v^Tb)w^n$ and the squared normalization factor is $Z=[1+(v^Tb)^2w^2/(1-w^2)]^{-1}$. The added column is $Zb b_G$. Each ordered eigenvalue of the inverse resolvent increases strictly off the band since $w'<0$. Edge signs bracket all external roots. In the serial case $g=0,ht\ne0$, no local eigenvector lies in the link kernel and in-band lead waves are not square summable. The edge recurrence also has no nonzero square-summable tail. Equal links instead admit an embedded eigenstate, explicitly separated before integration.

### Results for initial bare G

| $d,t,g,h$ | Infinite-volume result | Interpretation |
|---|---|---|
| 3, 0.35, 0, 0 | $P_G=\cos^2(0.35s)$ | Closed comparison only |
| 3, 0.35, 0, 0.55 | No atoms. $P_G(36)=1.570\times10^{-6}$ and $P_G+P_P=2.095\times10^{-6}$ | Local amplitude tends to zero by Fourier decay of the integrable continuum density |
| 0.48, 0.18, 0, 0.32 | Two dressed energies 0.2762193 and 0.6339886. Bare continuum weight 0.00088692 | Two localized states below a supplied band. Bare preparation loses some weight |
| 3, 0.35, 0.35, 0.35 | Embedded antisymmetric state at 2.65. Asymptotic local probability 1/2, survival probability 1/4 | Exact destructive interference requires identical links and local symmetry |

The serial determinant $(z-d)(z-d-h^2w)-t^2$ continued from the upper lip through the band has a pole of the resolvent at $3.339224-0.177778i$. This resonance is distinct from a normalizable state. The local probability can recover by about $9\times10^{-5}$ after a minimum even with no wall. An exponential fit alone would miss continuum tails.

**Exact recurring preparation.** Normalize the projection of $G$ onto the two sub-band states. With their $G$ weights $a_1,a_2$, the survival in the original site is
$$
P_G(s)=\frac{a_1^2+a_2^2+2a_1a_2\cos[(E_2-E_1)s]}{a_1+a_2}.
$$
It ranges from 0.01806 to 0.99911 with period 17.5621. The tails decay geometrically. Energy can cross a finite cut in both directions, but over a period its net transport is zero. This demonstrates exact recurrence with nonzero links and no imposed reflection. The band bottom is a model input. The embedded case instead cancels one coupling row. A further independent row $(0,h')$, $h'\ne0$, leaves no common dark vector. No cancellation of all gravitational channels is established.

**Boundary and energy check.** For finite sections propagate the same initial vector by sparse matrix exponentiation. Assign site energy $\mathrm{Re}[\psi_j^*(H\psi)_j]$, splitting bond energy equally. The time derivative of the sum to the right of a unit-hopping cut $l,r=l+1$ is $\mathrm{Im}[\psi_l^*(H\psi)_r+(H\psi)_l^*\psi_r]$ by the Schrödinger equation. This is signed energy current. It differs from probability current $2\,\mathrm{Im}(\psi_l^*\psi_r)$. At step 0.05 through time 36, lengths 96 and 192 match both infinite local amplitudes to $2\times10^{-12}$, norm and energy errors are below $3\times10^{-12}$, and integrated current past site 18 matches exterior energy to $10^{-9}$. The serial length-16 control deviates by 0.948 in amplitude. The near return there is a reflection. Infinite-time claims use the spectral calculation, never a fixed finite box.

![Open and periodic discharge, source survival, energy flow, finite-box error and escape histories](../results/phase19/recurrence.png)

## Cumulative leakage

Define $f_n$ as the fraction of the current energy **irreversibly** lost during cycle $n$, after any return. Use this ledger only if $0\le f_n\le1$, with no incident energy and consistently assigned late escape channels. A nonmonotone occupation or a signed quantum flux at finite radius need not admit such fractions. For coherent evolution first sum amplitudes to each physical final state. Include soft radiation with consistent infrared resolution, massive particles, fragmentation and gravitational waves without double counting. Do not equate loss of probability weight with a fractional energy loss.

$$
E_N/E_0=\prod_{n=1}^N(1-f_n)\le \exp(-\sum_{n=1}^N f_n).
$$

- A unit loss ends the ledger at that cycle. Without it every finite product is positive. Exact periodic return of the original energy requires every loss to vanish.
- If the sum diverges the retained energy tends to zero. A constant 1% loss leaves $2.249\times10^{-44}$ after 10,000 cycles. Harmonic losses $1/(n+1)$ retain $1/(N+1)$.
- If the sum converges and every loss is below one, the tail eventually satisfies $-\log(1-f_n)\le2f_n$. The product stays positive. For $1/(n+1)^2$ it is $(N+2)/[2(N+1)]$, approaching one half despite losses in every cycle. This limit alone supplies no permanently invariant state.
- A cycle clock is independent input. Divergent elapsed time gives asymptotic loss when the product vanishes. A finite accumulation time would need a continuation law. If fractions are conditional escape *probabilities* for an absorbing event instead, their product gives survival by the chain rule. For constant cycle duration and fixed conditional probability $p>0$ the mean duration is one cycle time divided by $p$. This is a different observable.

## Physical consistency and decision ledger

| Question | Finding | Classification |
|---|---|---|
| Can production trigger recollapse? | It could prepare bound or inward-focused matter. Equal-energy outward data can disperse. No general implication from pair count, and no self-consistent production-to-trapping example for the target object | Conditional GR comparison, target unresolved |
| Can recurrence persist in open space? | Yes for a superposition with at least two suitable localized energies. One eigenstate has stationary expectations. Open resonant conversion alone fails | Exact model result, gravitational analogy only |
| Can zero net escape emerge without a mass gate? | Yes via bound spectral support or cancellation in the specified operator. Neither follows from repeated pair creation | Conditional counterexample to inevitable leakage |
| Would a literal black hole reform periodically? | A global event horizon is defined using the entire causal future. Alternating trapped surfaces require a separate metric and stress history. A classical future-trapped dust shell has no demonstrated regular return | No literal cycle derived |
| Is conversion observable? | A basis rotation changes the meaning of $G,P$. Only a specified physical projector, relational correlation, scattering response or asymptotic current can diagnose it. A single energy eigenstate has no oscillating one-time statistics of time-independent observables | Established quantum mechanics, missing gravitational observable |
| Is there an upper stable invariant mass? | At fixed radius stronger trapping favors higher mass. At fixed $R/M$ there is no absolute scale. For a family $R(M)$ the log slope of compactness is $1-d\ln R/d\ln M$. Even a negative slope would need a justified radius law, a crossing and a proof of zero escape | No derived upper mass |
| What if stable masses are continuous? | Lighter daughters plus arbitrarily soft radiation defeat a common positive continuum floor whenever those states coexist in the same sector. An embedded cancellation has to survive all independent channels and corrections | Conditional obstruction from Phases 12–14 and 17 |
| What survives below the Planck scale? | Global conservation and spectral tests remain conditional constraints. At $M\lesssim m_P$, curvature at the formal radius is uncontrolled, and $\hbar/(Mc)$ exceeds $2GM/c^2$ for $M<m_P/\sqrt2$. This comparison does not imply a cutoff, a horizon or a bounce | Unresolved microscopic physics |

**Decisive missing input.** A self-consistent single gravitational theory must identify a localized physical subspace, show how collapse prepares it, and bound the inclusive flux into every asymptotic channel for its complete evolution. A candidate is falsified by one accessible channel with positive irreversible loss from a claimed exactly recurring state. For a proposed endpoint one must separately derive the upper edge and a change of accessibility above it. None follows from the QED oscillation, classical critical surface or finite-band example.

[Diagnostic data](../results/phase19/checks.json) · [Verification](../results/phase19/verification.txt) · [Formal scope](../formal/proof-status.md)
