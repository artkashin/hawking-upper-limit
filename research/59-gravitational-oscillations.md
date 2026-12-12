# Phase 20 · Can self-gravity sustain observable internal oscillations?

[Issue 3](https://github.com/artkashin/hawking-upper-limit/issues/3) · [Primary sources](61-oscillation-and-evaporation-references.md) · [Phase 21 test](60-self-gravitating-hawking-rays.md)

**Result.** Gravity supplies binding and low-frequency modes in a controlled weak-field example. The *linear* modes lie below the matter continuum. Their nonlinear sources excite propagating waves. Our first two radial modes leak at orders three and two in amplitude respectively. This is numerical evidence against exact small-amplitude recurrence in those preparations. Neither pure gravity nor the Planck regime is represented by that calculation.

## What must recur?

Fix the asymptotic rest frame and time translation. In spherical GR use the areal radius $R$, a specified central proper clock and a scalar such as the Misner–Sharp mass inside a fixed $R$. Compare values on slices tied to that clock, or signals received by a specified exterior observer. In the Newtonian limit below we measure the enclosed matter norm in the core frame. A change of global complex phase leaves this observable unchanged.

- **Localization** requires uniformly small tails outside sufficiently large radii for the persisting component. An outgoing dispersive packet can have finite norm at every time without satisfying this condition.
- **Recurrence** means return arbitrarily close in the specified observables. **Periodicity** requires their exact repetition after a fixed positive time. A nonconstant signal distinguishes both from a stationary state. A nonlinear orbit also needs consistent phase and gravitational constraints after return.
- **Stability** asks whether nearby preparations stay close, allowing time and symmetry shifts. Conservation on one exact trajectory does not supply this property.
- **Irreversible escape** counts energy after all returns, including massive escape to timelike infinity. At finite radius use signed transport. Local negative quantum fluxes can invalidate classical monotonicity arguments.

For a fixed Hamiltonian an eigenstate has constant one-time expectations of operators with no explicit time dependence. A superposition can beat if the measured observable has an off-diagonal matrix element. At fixed zero momentum two distinct energies with probabilities $p,1-p$ give variance $p(1-p)(E_1-E_2)^2$. Thus the Phase 19 beat is not a sharp invariant mass in that representation. Momentum spread, conditional measurements with an internal clock and classical time-dependent solutions at fixed conserved energy are different questions. A resonance can imitate oscillation for many periods. A finite box can give recurrences even for a purely escaping infinite-volume state.

### Necessary obstruction from asymptotic gravity

For asymptotically flat classical GR with suitable falloff, $G=c=1$, the Bondi mass balance in a standard news convention is

$$
\frac{dM_B}{du}=-\frac{1}{32\pi}\int N_{AB}N^{AB}\,d\Omega
-\int\lim_{r\to\infty}r^2 T_{uu}\,d\Omega .
$$

With nonnegative matter flux and no replenishment, periodic Bondi mass implies constant mass and zero integrated losses separately. A monotone energy returning arbitrarily close to its initial value at arbitrarily late times also cannot have decreased at an earlier time. Smooth news must vanish. This says nothing by itself about massive ejecta, hidden interior motion or an indefinite-sign renormalized stress tensor. Incoming standing waves change the boundary problem.

The vacuum stationarity results [O1–O2] under their asymptotic regularity assumptions constrain a neighborhood of infinity. In spherical symmetry an exactly vacuum exterior already has Birkhoff stationarity, even around a pulsating material interior. With matter extending to infinity one must verify the vacuum hypotheses. The analytic scalar results concern specified massless or conformal sources. Their transfer to a massive complex field or to quantum gravity would require a new theorem.

**Comparison with Phases 12–19.** The continuum and destructive interference in [Phase 12](30-embedded-states-and-reactivation.md) require a shared kernel for every independent link. [Phase 13](32-gravitational-constraints-and-channels.md) found no gauge projection enforcing it. [Phase 14](37-transition-analyticity-and-thresholds.md) distinguishes a spectral parameter from a common analytic family of transition amplitudes. [Phase 15](41-boson-star-branches-and-spectra.md) gives equal-mass stars with different stability and a matter-controlled turning point. [Phase 16](47-quantum-scaling-assessment.md) does not determine the microscopic continuation. [Phase 17](51-escape-fragmentation-and-channel-space.md) restores open fragmentation channels. [Phase 18](55-gravitational-channels.md) derives no neutral voltage gap. [Phase 19](57-open-recurrence.md) supplies the spectral control and leakage ledger. Here the new calculation derives both the binding potential and driving terms instead of supplying a lead coupling.

## A gravitationally generated spectrum with open asymptotics

**Controlled model.** Take a weak, slowly varying Newtonian field and a massive nonrelativistic complex scalar. Absorb the particle mass, gravitational coupling and angular factor into units, choose total radial norm one via scaling and write the reduced radial field $U\propto r\psi$. The equations are

$$
i\dot U=-\tfrac12 U''+V U,\qquad
(r^2 V')'=|U|^2,\quad U(0)=0,\quad V(\infty)=0 .
$$

Regularity yields $V=K[|U|^2]$, where $(Kf)(r)=-\int_0^\infty f(s)/\max(r,s)\,ds$. Massive matter, conserved norm and spherical symmetry are physical inputs. There is no gravitational wave degree of freedom in this system. In interpreting the dimensionless solution the physical scaling must keep velocities and potentials small.

For the node-free background $U=e^{-iEt}u(r)$ set $L=-\partial_r^2/2+K[u^2]-E$, so $Lu=0$. Iterate the free-space potential and the lowest radial eigenfunction to a potential tolerance $2\times10^{-13}$. Define $T=\int |u'|^2/2$ and $W=\int u^2 V/2$. Then $E=T+2W$ and norm-preserving radial rescaling gives $2T+W=0$. The finite-difference residuals of these two identities distinguish a consistent eigenvalue from a converged continuum limit.

Start the first variation with real $a,b$ multiplying $e^{-i\omega t},e^{i\omega t}$ in the rotating frame. For $x=a+b$, $y=a-b$,

$$
\omega x=Ly,\qquad \omega y=(L+2uK[u\,\cdot])x.
$$

On the positive subspace of $L$, diagonalize $L^{1/2}(L+2uK[u\,\cdot])L^{1/2}$. Reconstruct $y$ with the second equation including its component along $u$. Normalize $\int x^2dr=1$. The density changes measurably by $2\epsilon\cos(\omega t)\int_0^R ux\,dr$ inside $R$. The total first variation vanishes. A small normalized initial radial displacement proportional to $x$ prepares this linear signal. A merger or evaporation producing such data is unproved.

At spacing 0.05, outer radius 90, $E=-0.162790$, frequencies 0.068257, 0.120620 and 0.137668. Dividing by $|E|$ and multiplying by 0.692 gives approximately 0.290, 0.513 and 0.585, matching the full radial spectrum of [O3, Table 1]. Freezing the potential would change the first frequency considerably. The tail has $V\sim-1/r$ and the continuum starts at $E+n\omega>0$ for the positive sideband. The unperturbed modes are localized in the linear problem.

### Deriving the first outgoing source

At each order $n$ keep the highest harmonic $\epsilon^n(a_n e^{-in\omega t}+b_n^* e^{in\omega t})$ with $a_1=a,b_1=b$. Lower harmonics, frequency renormalization and secular drift matter for later evolution but cannot contribute to this highest harmonic at its first order. Products of terms of lower order reach index $n$ only by adding highest indices of the same sign. Put

$$
\rho_n=\sum_{i=1}^{n-1}a_i b_{n-i},\quad
V_n=K[u(a_n+b_n)+\rho_n],\qquad
(L\mp n\omega)c_n+uV_n=-\sum_{i=1}^{n-1}V_i c_{n-i}
$$

where the upper sign takes $c=a$ and the lower takes $c=b$. The code solves both equations and $(rV_n)''=[u(a_n+b_n)+\rho_n]/r$ simultaneously. It imposes regularity at zero and zero radial derivative of $rV_n$ at the distant edge. Closed components use decaying tails. For an open energy $e>0$ the exterior outgoing reduced wave has phase $kr+\log(2kr)/k$ up to a constant with $k=\sqrt{2e}$. We impose the discrete outgoing relation through a backward ratio recursion,

$$
z_{j-1}=\frac1{2-2h^2(e+1/r_j)-z_j},\qquad z_j=c_{j+1}/c_j.
$$

Start far out with the local root of positive imaginary part, or the smaller real root for a closed channel. Vary that distance independently of the source grid. The bound-state grid truncates only the decaying background and linear tails. No flux is inferred from that truncation.

**Flux check.** The radial norm current is $J=\operatorname{Im}(a_n^*\partial_r a_n)$, measured on a grid link by $\operatorname{Im}(a_j^*a_{j+1})/h$. Write $D_c=uK[\rho_n]+\sum V_i c_{n-i}$. Taking imaginary parts of the two forced equations after eliminating the potential gives

$$
J_\infty=2\,\operatorname{Im}\int (a_n^*D_a+b_n^*D_b)\,dr .
$$

The common response operator is real symmetric and the negative sideband decays. The positive outgoing nonrelativistic energy current at infinity is $eJ_\infty$ in these units. The physical leading norm flux is $\epsilon^{2n}J_\infty$. This calculation concerns the first radiative coefficient of a small perturbation. An eternal monochromatic outgoing solution would have an infinite tail. A finite-energy preparation instead radiates over time and the core must change.

| Mode | First open order | Open energy | $J_\infty$ at $h=0.2$ | $h=0.1$ | $h=0.05$ |
|---|---:|---:|---:|---:|---:|
| Fundamental | 3 | 0.041981 | 0.082439 | 0.092703 | 0.095579 |
| Second radial | 2 | 0.078451 | 0.00038440 | 0.00038178 | 0.00038113 |

The fundamental's second harmonic remains bound at −0.026276 and lies only 0.00115 in frequency below the third radial mode. Its driven response is sensitive to detuning. The last refinement changes its outgoing coefficient by about 3%. Report the sign and scale with this uncertainty. At $h=0.1$ changing the radius from 60 to 120 changes either flux by less than 0.002% and changing the tail extent from 4 to 32 grid radii changes either by less than 0.01%. Changing the initial width of the ground-state iteration from 4 to 6 gives the same solution to the displayed precision. At the finest spacing the virial residual is $8.31\times10^{-6}$ and the chemical energy residual is below $10^{-12}$. Work and link currents agree to $10^{-11}$ absolute and the currents at radii 30 and 45 have reached the same plateau.

![Self-consistent radial modes, harmonics and outgoing flux](../results/phase20/harmonics.png)

A separate nonlinear initial-value check uses a half potential kick, exact discrete sine kinetic propagation and a recomputed half kick. For $\epsilon=0.005$, $h=0.2$ and three periods the norm error stays below $10^{-12}$. Halving the time step from 0.1 to 0.05 reduces the maximum energy error from $1.54\times10^{-8}$ to $3.84\times10^{-9}$. Enlarging the finite interval from 240 to 360 changes enclosed norm at radius 4 by at most $4.1\times10^{-9}$. Halving the perturbation at the finer step reduces the maximum difference from the linear prediction from $3.77\times10^{-5}$ to $1.40\times10^{-5}$. This short check resolves the motion, **not** the much smaller predicted decay. It has a distant numerical wall. The independent outgoing calculation determines the leakage estimate.

[Grid and boundary checks](../results/phase20/checks.json) · [Time evolution](../results/phase20/transient.json) · [Verification](../results/phase20/verification.txt)

## Falsification and handoff

Under the exact scaling $U_s(r,t)=sU(sr,s^2t)$, $V_s=s^2V(sr,s^2t)$, the norm scales as $s$ and both $E$ and $\omega$ scale as $s^2$. No positive rescaling reverses a harmonic sign. Restoring relativistic corrections can change the branch. A matter-controlled mass maximum such as Phase 15's $0.633\,m_P^2/\mu$ is a different phenomenon. In one separable quantum theory an uncountable set of normalizable orthogonal sharp masses at fixed momentum is unavailable. Direct integrals and classical families are possible, without implying dynamical stability.

**Independent checks.** A real oscillaton has no complex phase symmetry protecting a stationary stress. Its weak-field outgoing tail [O4] can be beyond all algebraic orders in the background amplitude. This differs from perturbing a complex soliton. Numerical multi-frequency solutions [O5] merit testing harmonic by harmonic with an outgoing condition. Our calculation does not exclude other nonlinear branches. A material pulsation with no monopole gravitational waves still admits scalar escape here. Restoring a quadrupole generically permits power $G\langle\dddot Q_{ij}\dddot Q_{ij}\rangle/(5c^5)$ in the slow-motion weak-field regime. Pure geons [O6] require their own finite-wavelength leakage analysis. No exact protection follows from period averaging. A common sector with arbitrarily light daughters has no positive lower edge against an oppositely directed soft pair. Charge conservation, dressing, spin-singlet multiparticle radiation and fragmentation must be tested in the full state space. Allowed kinematics gives no lower bound on transition rates.

| Test for Phase 21 | Role | Falsifier or missing input |
|---|---|---|
| A. Identify a nonconstant invariant observable, preparation and regular continuation | Necessary for a physical cycle | A stationary expectation, coordinate oscillation or an undefined endpoint |
| B. Establish return of initially outward energy | Necessary for the proposed recollapse route | An escaping family with positive irreversible flux |
| C. Check all asymptotic channels and the signed ledger | Necessary for exact isolated periodic return | Positive integrated escape after returns on any cycle, with no compensating input |
| D. Supply an invariant localized subspace with recurrent observable, or a regular exact periodic solution | Sufficient for recurrence in the specified dynamics with suitable preparation | An open channel with nonzero coupling. Stability under perturbations requires a separate estimate |
| E. Derive a common stable interval and upper edge | Additional requirement for the mass hypothesis | A scale transformation keeping channel signs fixed, or leakage within the proposed interval |

Use $f_n=\Delta E_{\rm irreversible}/E_n$ only where nonnegative fractions are justified. Report 57's summable counterexample allows nonzero limiting energy without recurrence. A gravitational origin of the required exact protection remains unresolved.
