# Phase 23 · Can stress fluctuations reverse an expanding ray?

**Decision.** A sign reversal is possible in a specified stochastic extension of a two-dimensional evaporation model. Even the entire symmetrized two-point function of the sampled source fails to decide whether a reversal is possible. We construct two stochastic laws with that same function, one forbidding the reversal and one allowing it. Neither gives a probability for a real black hole to form. In the controlled four-dimensional scattering problem, conditioning on any finite number of reflected photons still leaves a strictly positive escape probability in an open thermal mode.

[Four-dimensional calculations](65-noise-and-escape.md) · [Sources](66-stress-noise-references.md) · [Data](../results/phase23/checks.json) · [Verification](../results/phase23/verification.txt)

## 1. Target and level of evidence

[Phase 22](62-hawking-counterstreams.md) found a negative *mean* radial focusing source in both photon stress fits. With spherical shear-free affine evolution, a ray initially expanding at rate $d>0$ needs $4\pi G\int R T_{kk}d\lambda>d$ to become contracting. If the integrated mean on a reference ray is $\mu\le0$, a fluctuation would have to exceed $d-\mu$. In a dynamical solution the ray, $R$ and the source fluctuate together. An incoming expansion of the correct sign is also necessary.

For a centered variable $Y$ of variance $V$ and gap $h>0$, Cantelli's bound is

$$
\Pr(Y\ge h)\le V/(V+h^2).
$$

On this event $(hY+V)^2\ge(h^2+V)^2$. Take expectations and divide. This applies to one scalar observable, including a single spectral measurement. Replacing a first crossing anywhere in time with a tail at the end can miss most crossings. [Lean](../formal/SubcriticalDM/StressNoise.lean) checks the finite weighted proof. At mean zero and variance one, equal weights on $-1,1$ give zero probability at or above 2, whereas weights $4/5,1/5$ on $-1/2,2$ give $1/5$, saturating the bound.

For renormalized matter stress define $\hat t=\hat T-\langle\hat T\rangle$ and $N_{abcd}(x,x')=\langle\{\hat t_{ab}(x),\hat t_{cd}(x')\}\rangle/2$. Linear stochastic gravity couples a conserved source with this covariance to a causal linearized metric response. Schematically $h=h_{\rm hom}+8\pi G\,G_{\rm ret}\xi$, with the variation of the mean stress and counterterms incorporated into the inverse response. For independent homogeneous data the induced covariance is $(8\pi G)^2 G_{\rm ret} N G_{\rm ret}^{*}$. This determines second moments under the stated assumptions. Gaussian noise discards higher cumulants. It cannot certify a rare nonlinear transition of a quantum geometry [S1–S2].

## 2. One measurement whose probability law is known

We use the conventions of [Phase 21](60-self-gravitating-hawking-rays.md) with RST scale $\lambda=1$, positive matter central charge $N$, $\kappa=N/12$ and $a=N/48$. This is a matter-only convention at leading large $N$. After the classical pulse let $v=\log X$ be the incoming affine vacuum coordinate. The mean constraint is $H_{XX}=a/X^2$, with $H=A-a\log A$ on $A>a$. A centered incoming chiral stress perturbation in the affine vacuum gives the **tested source prescription**

$$
\partial_v H_X=e^{-v}(a-\pi T(v)).
$$

Here $T$ uses the usual chiral CFT normalization with Schwarzian coefficient $-N/(24\pi)$. Multiplication by $\pi$ matches the Phase 21 coefficient $-\kappa/2$. The anomaly is already included in the mean. This prescription tests matter fluctuations on the reference solution. It does not derive a quantum operator equation for $H$.

Let $f_\sigma(v)=\exp(-v^2/\sigma^2)/(\sqrt{\pi}\sigma)$. For the vacuum of one chiral component [S3–S4],

$$
\pi T(f_\sigma)=(G_\alpha-\alpha)/\sigma^2,\qquad
G_\alpha\sim\operatorname{Gamma}(\alpha,\,\mathrm{rate}=1),\quad\alpha=N/24 .
$$

This is a distribution of measurements of one smeared operator. The opposite chiral sector is not added. In the ideal translated post-pulse equation a Gaussian weighted derivative also samples this law because
$-(v-v_0)^2/\sigma^2-v=-(v-v_0+\sigma^2/2)^2/\sigma^2-v_0+\sigma^2/4$.
An actual pulse or endpoint in the infinite Gaussian tails invalidates this exact identity for the full dynamical source. Restrict the exact claim to the vacuum operator. In the stochastic experiment we instead smooth the incoming fluctuations before evolution.

A kick above $a$ would locally oppose the mean slope. Its probability is $\Pr(G_\alpha>\alpha(1+\sigma^2/2))$. Its standard deviation relative to $a$ is $r=\sqrt{96/N}/\sigma^2$. No invariant mass threshold entered. Width is specified in this model's affine coordinate.

| $N=2400$ | Exact single-window tail | Matched Gaussian | Moment upper bound |
|---:|---:|---:|---:|
| $\sigma=0.5$ | 0.10852 | 0.10565 | 0.39024 |
| 0.75 | 0.004426 | 0.002458 | 0.11223 |
| 1 | 5.925e−6 | 2.867e−7 | 0.03846 |
| 1.5 | 2.631e−18 | 1.158e−29 | 0.007839 |

A Gaussian with the same variance even assigns probability $\Phi(-\sqrt{\alpha})$ below the exact lower endpoint. Matching a typical fluctuation can fail badly far out in the tail. Gaussian *sampling* in the exact result specifies the measuring window. It does not impose Gaussian statistics.

## 3. Response with correlations and both expansion signs

The vacuum two-point function is $N/[8\pi^2(v-v'-i0)^4]$. Its positive-frequency representation follows by integrating $k^3 e^{-ik(v-v'-i0)}/6$ from zero to infinity. After two Gaussian smearings and normalization to unit variance the real symmetrized correlation is

$$
C(t)=\int_0^\infty p(x)\cos(xt/\sigma)\,dx,\qquad
p(x)=x^3 e^{-x^2/2}/2 .
$$

Here $C(\sigma)=-0.22478$ and $C(2\sigma)=-0.36001$. Independent draws from the exact one-window law would erase these correlations. Overlapping quantum observables need not commute. Symmetrized moments alone provide no unique time series of actual measurements.

**Explicit closure.** Replace only the incoming fluctuating source by $arZ(v)$ where $Z$ is a real stationary unit Gaussian process with covariance $C$. Keep the outgoing constraint fixed. The change to $H$ depends only on $X$, preserving $H_{Xy}=-1$ and the other second derivative. At a chosen post-pulse cut $X_0$ set the perturbation and its first derivative to zero. This artificial initialization omits fluctuations in the initial geometry and their correlations with the future. The Gaussian smearing is a resolution prescription, not a causal detector filter. The response to the resulting smooth source is retarded. The construction is consistent with the chosen local constraints and is not the full Einstein–Langevin theory.

At fixed outgoing $u$, choose $B_0=X_0e^{-u}=a(1+m)$ with $m>0$. This $m$ is a dimensionless *expansion margin*, not a mass or a percentage of areal radius. Write $t=\log(X/X_0)$ and $S=X_0 H_X/a$. Then

$$
S(t)=m+1-e^{-t}-r\int_0^t e^{-s} Z(s)\,ds .
$$

At zero noise this recovers the monotone Phase 21 result. A negative slope at one time need not erase the positive margin. A first change from $S>0$ to $S<0$ is a genuine change of the outgoing dilaton sign in this model. Indeed $\partial_v H=ae^t S$ and $\partial_u H=-B+aq$ with $B=B_0 e^t$ and $q=(1+P e^u)^{-1}<1$. The ingoing derivative is negative. With one shock, $M/a=12$ and $Pe^u=24$, the cut is after the shock by $\log[2(1+m)]$ and $[H_0-H(a)]/a=m-\log(1+m)+12-\log 25>0$. Before the first crossing $H$ only increases. Thus the crossing is on the regular branch and the signs persist immediately after a strict crossing by continuity. The test stops there. A change of sign on one ray does not show a new disconnected trapped region, an event horizon, a new asymptotically defined mass or another release.

![Single stress law, temporal anticorrelation, selected derivative paths and crossing bounds](../results/phase23/fluctuations.png)

### Continuous-time cross-check

With $k=x/\sigma$, let $A_t=(e^{(-1+ik)t}-1)/(-1+ik)$ and $B_t=e^{(-1+ik)t}$. Use the real inner product $\mathrm{Re}\int p(x) A\overline B\,dx$. The variance of $S$ is $r^2\|A_t\|^2$. Put $b=\langle A_t,B_t\rangle/\|A_t\|^2$. At $S=0$ the Gaussian conditional derivative has mean $\nu=e^{-t}-b(m+1-e^{-t})$ and deviation $s=r\|B_t-bA_t\|$. If $p_t$ is the density of $S(t)$ and $\varphi,\Phi$ are the unit normal density and CDF, the Rice formula [S6] yields

$$
\sup_{0<t\le T}\Pr(S(t)<0)
\le \Pr(\min_{[0,T]} S<0)
\le \min\left(1,\int_0^T p_t(0)[s\varphi(\nu/s)-\nu\Phi(-\nu/s)]\,dt\right).
$$

The integral counts expected downcrossings. The Gaussian spectral tail gives smooth paths. For $t>0$ the two mode functions are linearly independent over the continuum, giving nondegenerate joint laws. Apply the formula first away from zero and take the limit using $S(0)=m>0$. At an individual finite time the Gaussian variance is nonzero, so a negative value has strictly positive probability even when a simulation sees none. That strict statement depends on the unbounded Gaussian law.

### Results for $T=4$ and $m=0.05$

| $N$ | $\sigma$ | Lower estimate | Hits / 65,536 | Upper estimate | Negative at $T$ in linear continuation |
|---:|---:|---:|---:|---:|---:|
| 240 | 1 | 0.03172 | 2,668 | 0.04195 | 8.36e−4 |
| 2400 | 0.5 | 0.05698 | 5,168 | 0.07938 | 1.62e−5 |
| 2400 | 0.75 | 3.47e−4 | 38 | 4.65e−4 | 4.72e−12 |
| 2400 | 1 | 2.19e−9 | 0 | 2.87e−9 | 1.41e−23 |
| 9600 | 0.5 | 7.86e−4 | 76 | 1.08e−3 | 4.69e−17 |

The inequalities are analytical. The displayed limits use numerical quadrature and a sampled maximum for the lower bound. Counts estimate probabilities with sampling error. For example, 38 hits exceed the upper estimate times the sample count (30.5) by about 1.4 binomial standard deviations. The selected crossing in panel C is the largest drop of the first batch and carries no frequency information. The last column evaluates the linear process beyond first passage for comparison only.

We used Gauss–Legendre modes on $0<x<12$, with independent real normals multiplying the real and imaginary weighted integrals. Omitted spectral weight is $73e^{-72}$. At $N=2400,\sigma=0.5$ the nested time grids (64, 128, 256 steps) give 5138, 5158 and 5168 hits. At the finest spacing changing the initial margin from 0.01 to 0.2 lowers the count from 8163 to 1163. The same seed couples runs for comparison. Increasing the frequency and time quadratures from 96 and 256 to 144 and 512 changes all reported Rice upper estimates by less than $2\times10^{-7}$ relatively. A direct time-domain covariance integral and an independent initial-value solver test the response. No finite grid or ensemble establishes a zero probability.

## 4. A counterexample using the entire covariance

**Conditional mathematical result.** Let $X$ have density $p$ above, $\phi$ be uniform on $[0,2\pi)$ and $I$ be Bernoulli with success probability $p_0$. Draw them independently once per history and set

$$
Z(t)=I\sqrt{2/p_0}\cos(Xt/\sigma+\phi).
$$

Averaging the phase gives zero mean and a product equal in expectation to $C(t-s)$ for *every* $p_0$. These stationary classical processes and the Gaussian control have identical first two moments at all times. All give the same mean and covariance for the linear response $S$. They can nevertheless disagree on the support of the crossing event.

Take $N=240,\sigma=1,m=0.05$, so $r=\sqrt{0.4}$.

- For $p_0=1$, $r\sqrt2<1$. Every realization has $S'>0$. A crossing is **exactly excluded** for any positive margin.
- For $p_0=1/4$, $r\sqrt8>1$. On active histories with $0<X<1$ and $|\phi|<0.1$ modulo $2\pi$, the cosine is at least $\cos(0.4)$ up to $t=0.3$. The decrease is at least $(r\sqrt8\cos(0.4)-1)(1-e^{-0.3})>0.05$. This event has strictly positive measure. Integration over all frequencies and phases gives $\Pr(S(0.3)<0)\simeq0.06582$, a lower bound on earlier passage. For each frequency the conditional active fraction is $\arccos[(m+1-e^{-t})/(r\sqrt{2/p_0}|A_t|)]/\pi$ when the ratio is below one and zero otherwise.

Both laws respect the lower bound $Z\ge-\sqrt{N/24}$ of the single smeared stress at these parameters. Neither reproduces its exact shifted Gamma distribution or follows from a quantum state. They are counterexamples to inference from the covariance and that lower bound alone. They do not prove that the correct quantum histories admit both possibilities. Even at fixed one-time distribution, a measurement prescription and noncommuting multi-time observables remain relevant.

A separate distribution-free statement for classical histories follows from Cauchy–Schwarz. Any crossing needs $r\int_0^T e^{-s}|Z(s)|ds>m$. For a unit second moment at every time,

$$
\Pr(\text{crossing by }T)\le\min(1,r^2(1-e^{-T})^2/m^2).
$$

At fixed positive margin and width this tends to zero as $N$ increases. It gives no exact exclusion at finite $N$. The limit is nonuniform near the marginal ray or at vanishing width. Varying $N$ changes the matter model, rather than evaporating a hole in a fixed theory.

## 5. What would count as evidence for the original hypothesis?

| Question | Phase 23 finding | Missing physical information |
|---|---|---|
| Can a negative mean hide positive focusing? | Yes for a single chiral measurement and in a specified stochastic response. | A measured stress outcome is not automatically a classical source history. |
| Can a ray become trapped? | Yes in the reduced Gaussian closure. Identical noise kernels permit opposite outcomes under other closures. | Causal, state-specific higher correlations and validated geometry through first passage. |
| Can the outgoing Hawking field itself be identified as the cause? | No. The chiral test injects incoming vacuum fluctuations present even without an evaporating object. | Compare the collapse state against a matched reference with identical resolution and track correlations with emitted energy. |
| Does recapture erase all escape? | No inference. An open thermal photon mode permits escape even conditional on reflection. | Joint asymptotic energy, both expansions, all other open channels and history-dependent backreaction in a single model. |
| Is there a recurrent branch with a critical mass? | No branch or threshold was obtained. | A return map preserving observable energy after every release and an independent spectral or dynamical transition. |

**Next test.** On a fixed four-dimensional collapse background first compute a finite-resolution *joint* outgoing-wave and near-zone stress observable, with reference subtraction at the level of comparison between states. Determine whether the connected signal follows reflected quanta or is already present in the incoming vacuum. Use a conserved response and a detector prescription before treating its histories as classical. Only proceed to nonlinear capture where the approximation and both null expansions remain controlled. Neither a variance nor a scattering coefficient can replace that calculation.

[Models](../models/stress_noise.py) · [Experiment](../experiments/stress_noise.py) · [Tests](../tests/test_stress_noise.py) · [Formal scope](../formal/proof-status.md)
