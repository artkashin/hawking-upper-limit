# Phase 18 · Exact exclusion in an external field

[Issue 1](https://github.com/artkashin/hawking-upper-limit/issues/1) asks whether a real example of channel closure can explain a gravitational endpoint. This part derives the QED result. [Part II](55-gravitational-channels.md) tests the proposed identification. [Sources](58-pair-production-references.md) label the regimes.

## Which observable vanishes?

Use $\hbar=c=1$, positive charge magnitude $e$, and a prescribed field in flat 3+1 dimensions. No incident particles, no collisions, no depletion, no photon loops. For independent Bogoliubov modes let $N_i=|\beta_i|^2$. The expected number of pairs is $\sum_i N_i$. The vacuum persistence probability is $\exp(-2\,\mathrm{Im}\,W)$ with

$$
2\,\mathrm{Im}\,W=-\sum_i\log(1-N_i)\quad\text{(fermions)},\qquad
2\,\mathrm{Im}\,W=\sum_i\log(1+N_i)\quad\text{(bosons)}.
$$

These follow by multiplying the zero-occupation probabilities of Bernoulli and geometric distributions. A detector additionally specifies outgoing modes, acceptance and propagation. For this stationary open scattering problem without rescattering, unit collection on either side gives one charge of the corresponding sign per created pair. Counting particles on both sides doubles the count. The outgoing kinetic energies including rest mass sum to the potential energy drop per pair. The external source supplies the work. Neither the vacuum exponent nor a local field strength alone specifies a flux at infinity.

**Established external-field result [Q1–Q2].** Write $F=|eE|$ and $d=2,1$ for Dirac and charged scalar respectively. For a uniform field the long-pulse mean occupation is $\exp[-\pi(m^2+k_\perp^2)/F]$. The longitudinal density of swept modes per time is $F/(2\pi)$. Integrating the transverse Gaussian and expanding the logarithm gives

$$
\frac{\langle n\rangle}{VT}=\frac{d F^2}{(2\pi)^3}e^{-\pi m^2/F},\qquad
\frac{2\,\mathrm{Im}\,W}{VT}=\frac{d F^2}{(2\pi)^3}
\sum_{j=1}^\infty \frac{s^{j-1}}{j^2} e^{-j\pi m^2/F}
$$

with $s=+1$ for Dirac and $-1$ for scalar. One inverse power comes from the log, another from the integral. The mean is strictly positive for every $F>0$. At $F/m^2=0.001$ the normalized Dirac log mean is −3160.23. Numerical exponentiation would lose the effect. The 500-term series is used only up to $F/m^2=10$ (tail bounded by the geometric tail divided by $501^2$). A uniform infinite field has no finite potential drop or finite collector.

## Why spatial localization changes the answer

Use mass units $m=1$ below. Choose the orientation with potential energy $V=a\tanh(x/L)$, $a=|eE_0|L$. The field magnitude is $|E_0|\operatorname{sech}^2(x/L)$, integrated magnitude $2|E_0|L$. Time and planar translations conserve $\omega,k_\perp$. Write $b=\sqrt{1+k_\perp^2}$. Positive kinetic frequency on the left requires $\omega+a>b$ and negative kinetic frequency on the right requires $\omega-a<-b$. Therefore

$$
1\le b<a,\qquad |\omega|<a-b,\qquad
p=\sqrt{(a+\omega)^2-b^2},\quad q=\sqrt{(a-\omega)^2-b^2}.
$$

At equality $a=1$ only $\omega=k_\perp=0$ touches, with both longitudinal momenta zero and no asymptotic current. Below it there is no overlap. This excludes the stationary inter-continuum process exactly. A bare voltage condition alone would not ensure transmission for arbitrary boundary conditions. Here the exact Sauter occupations [Q2, Eq. 25] are positive throughout the open region,

$$
N=\frac{2\sinh(\pi Lp)\sinh(\pi Lq)}
{\cosh(2\pi\lambda)-s\cosh[\pi L(p-q)]},
\quad \lambda^2=(aL)^2-\begin{cases}0&\text{Dirac}\\1/4&\text{scalar}.\end{cases}
$$

Use cosine for imaginary scalar $\lambda$. With spin counted once via $d$, the mean per area per time in units $m^3$ is

$$
\Gamma=\frac{d}{4\pi^2}\int_1^a b\,db\int_{-(a-b)}^{a-b}d\omega\,N.
$$

Replacing $N$ by the statistics-dependent log above gives the vacuum exponent. With SI units restored the stationary condition at zero transverse momentum is **$|eE_0|L>mc^2$**. A narrow strong field may fail it, a broad weak one may pass it.

### Deeply critical limit [Q3–Q4]

Set $\delta=a-1$, $y=b-1$, $\omega=(\delta-y)\sin\theta$. At fixed finite $L>0$, $pq=2(\delta-y)\cos\theta[1+O(\delta)]$. Let $D=\cosh(2\pi\lambda|_{a=1})-s$. Then $N\sim 2\pi^2 L^2 pq/D$. The energy Jacobian adds $(\delta-y)\cos\theta$, so the leading integral contains $\int_{-\pi/2}^{\pi/2}\cos^2\theta\,d\theta=\pi/2$ and $\int_0^\delta(\delta-y)^2dy=\delta^3/3$. Thus

$$
\Gamma\sim\frac{d\pi L^2}{6D}\delta^3.
$$

The vacuum exponent agrees to leading order. $1-(1/a)^2\sim2\delta$. This expansion requires small longitudinal arguments $L\sqrt{\delta}\ll1$. Taking a weak-field, broad-profile limit first can probe a different intermediate scaling. No extrapolation of the cubic law to arbitrary tails or dimensions is implied.

**Numerical verification.** Tensor Gauss–Legendre quadrature uses the transformed variables and log sums. In the first twelve points starting at $\delta=10^{-7}$, all six fitted powers lie in [2.999998, 3.000013]. At the first point the largest relative coefficient error is below $2.7\times10^{-6}$. The largest log-rate difference at orders 40 and 80 over the sweep is below $3\times10^{-14}$. At $L=500,a=1.05$ the channel remains open even though the rate underflows in ordinary arithmetic. The support flag uses the inequality exclusively.

| $L$ | Dirac coefficient | Scalar coefficient |
|---:|---:|---:|
| 0.3 | 0.03978464 | 0.24674389 |
| 1 | 0.00392581 | 0.00449887 |
| 3 | 1.22756e−7 | 7.98936e−8 |

An independent Klein–Gordon check solves $y''+[(\omega-V)^2-b^2]y=0$ backwards from $(1,-iq)$ on the right. Negative frequency requires negative momentum for outward group velocity. For left incident coefficient $A=(y+y'/(ip))/2$ up to phase, the excess reflected flux is $q/(p|A|^2)$. At $a=1.5,L=1,k_\perp=0.1,\omega=0$, matching at $\pm16L$ gives 0.15088848836 versus 0.15088848835 analytically. With $z=x/L$, replacing tanh by $z$ or $(3z-z^3)/2$ on $[-1,1]$ continued by constants gives 0.328658 or 0.693973. Equal support need not imply equal flux. The tests also check nonzero frequencies and imaginary $\lambda$.

## Switching and assistance

**Counterexample to a universal voltage gate.** Multiply the spatial field by $\operatorname{sech}^2(t/T)$. Even if the instantaneous drop is always subcritical, the source can supply timelike four-momentum. At total spatial momentum zero the field Fourier component is $2L E_0\pi\Omega T^2/\sinh(\pi\Omega T/2)$. In temporal gauge, for $\Omega>2m$ the first-order vacuum-to-pair matrix element is proportional to this divided by $i\Omega$ times $\bar u(p)\gamma^x v(-p)$. There are spin choices with nonzero current already at rest and by continuity above threshold. A neighborhood has nonzero weight. This weak-source argument concerns externally switched fields. It identifies exactly the missing stationary conservation law.

**Independent temporal control [Q5].** In a homogeneous Dirac mode at zero canonical momentum, evolve the negative in eigenvector under $H=\sigma_x+\sigma_z\sum_j F_j T_j\tanh(t/T_j)$ and project onto the positive out eigenvector. Boundaries are at 18 times the longest duration. The single-pulse benchmark is $[\sinh(\pi FT^2)/\sinh(\pi T\sqrt{1+(FT)^2})]^2$. At $(F,T)=(0.15,6)$ and $(0.03,0.4)$ the probabilities are $5.109\times10^{-8}$ and $8.723\times10^{-5}$. Together they give $9.595\times10^{-5}$, above the sum. This is a specific mode, with no universal enhancement factor. The temporal duration is independent of a spatial width.

## Dimensions

$eE_S=m^2c^3/\hbar$ is a force. Multiplying by $c$ gives $P_S(m)=m^2c^4/\hbar$, in watts. The substitution $m_P^2=\hbar c/G$ gives $P_S(m_P)=c^5/G$. The actual local electromagnetic work rate involves $\mathbf j\cdot\mathbf E$ integrated over volume. The mass in $E_S$ belongs to the produced species. It has no established identification with the source ADM mass.

The SI check gives $m_P=21.76434$ micrograms, $E_P=1.956082\times10^9$ J, $20$ micrograms times $c^2=1.797510\times10^9$ J, $c^5/G=3.62825\times10^{52}$ W and $E_S(e^-)=1.32329\times10^{18}$ V/m. None bounds total luminosity.

![Mean rates, exact profile support, scalar scattering and escape estimate](../results/phase18/thresholds.png)

[Full sweep](../results/phase18/support.csv) · [Diagnostics](../results/phase18/checks.json) · [Verification](../results/phase18/verification.txt)
