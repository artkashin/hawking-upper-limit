# Phase 23 · Four-dimensional resolution and escape

[Main assessment](64-stochastic-trapping.md) · [Primary sources](66-stress-noise-references.md) · [Numerical record](../results/phase23/checks.json)

Two questions are accessible without guessing a microscopic metric. How does the measured noise change when a light ray is given finite resolution? Does seeing a large returned population force the escaping population to vanish? The first test uses the Minkowski vacuum of a conformal scalar. The second uses free photon scattering on fixed Schwarzschild. They are separate calculations. Units are $\hbar=c=G=1$.

## 1. Finite resolution near a null direction

For a conformal massless scalar in four-dimensional flat vacuum, use [S2, Appendix B] with the half-anticommutator convention. With signature $(-+++)$, define $D_{ab}=\eta_{ab}\Box-\partial_a\partial_b$. The tensor operator on the scalar kernel is $(2/3)(3D_{a(c}D_{d)b}-D_{ab}D_{cd})$. The scalar Fourier density is $\Theta(-p^2)/(1920\pi)$ in measure $d^4p/(2\pi)^4$. Contracting with four copies of the same null vector $k$ gives the weight

$$
C_0(k\cdot p)^4\Theta(-p^2)d^4p,\qquad C_0=1/[1440\pi(2\pi)^4].
$$

Use $u=t-x,v=t+x$, $k=\partial_v$ with temporal component $1/2$. Average $T_{vv}$ with unit-integral independent Gaussians of standard deviations $a,b,w,w$ in $u,v$ and the transverse plane. These widths differ from the convention in report 64. Write the phase as $-p_u u-p_v v+\mathbf p_\perp\cdot\mathbf x_\perp$. The two longitudinal momenta have the same sign on the support, with Jacobian 2 and $|\mathbf p_\perp|^2<4p_u p_v$. Integrate the transverse disk and both signs. With $x=a|p_u|$, $y=b|p_v|$ and $\gamma=w^2/(ab)$,

$$
\begin{aligned}
V &= \frac{4\pi C_0}{ab^5 w^2} I(\gamma),\\
I &= \int_0^\infty\!\!\int_0^\infty y^4e^{-x^2-y^2}(1-e^{-4\gamma xy})\,dx\,dy\\
  &=\int_0^{\pi/2}\sin^4\theta\,[1-(1+2\gamma\sin 2\theta)^{-3}]\,d\theta .
\end{aligned}
$$

The radial Gaussian integral gives the third power. The folded quadrature resolves the narrow layer near the axes at large $\gamma$. Independent Cartesian integration tests the reduction. Uniform dilation by $L$ scales variance as $L^{-8}$ as required for squared stress.

- $I\to3\pi/16$ for large $\gamma$. At fixed $b,w$ taking $a\to0$ makes $V$ diverge as $1/a$. A finite transverse beam alone does not cure the null restriction.
- $I\sim2\gamma$ for small $\gamma$. With both null widths positive, $w\to0$ gives $8\pi C_0/(a^2 b^6)$, finite.

An arbitrary choice of a very small width can therefore create a very large variance. Removing the width is a singular change of observable. It cannot establish physical collapse or select a minimum length. These are local flat-space diagnostics, without the curvature, state-dependent terms or metric response of an evaporating black hole.

![Null averaging and angularly coherent spherical averaging](../results/phase23/resolution.png)

## 2. A whole sphere is a different measurement

One large local value need not persist over a sphere. Average $T_{kk}$ at fixed radius $R$ over the whole sphere with $k=(1,\mathbf n)$ the outward null direction at each point, and over inertial time with Gaussian standard deviation $\sigma$. Each spatial point is on a timelike tube. This is a fixed-radius angular average, not a null congruence integral.

Here is a reduction allowing all angular covariances. Align the spatial momentum with the polar axis, put $q=|\mathbf p|/\omega\in[0,1]$ for $\omega>0$, $\mu=\mathbf n\cdot\hat{\mathbf p}$ and $z=|\mathbf p|R$. In the timelike momentum rest frame the noise tensor projects onto symmetric traceless spatial tensors by transversality and tracelessness. The boosted vector has longitudinal component $(\mu-q)/\sqrt{1-q^2}$ and transverse squared length $1-\mu^2$. Azimuthal averaging leaves the longitudinal minus either transverse diagonal coefficient. Multiply by $1-q^2$ from the spectral tensor at the amplitude level. The resulting weight is

$$
(\mu-q)^2-\tfrac12(1-q^2)(1-\mu^2)
 =4q^2/3-2q\mu+(1-q^2/3)P_2(\mu).
$$

The projection normalization is fixed by the same-axis contraction in Section 1. Integrate the amplitude over $\mu$ with $e^{iz\mu}/2$ **before squaring**. For spherical Bessel functions $j_l$,

$$
\begin{aligned}
A(q,z)&=\tfrac43 q^2 j_0(z)-2iqj_1(z)-(1-q^2/3)j_2(z),\\
V_{\rm sph}&=8\pi C_0\,\sigma^{-8} J(R/\sigma),\\
J(s)&=\int_0^\infty x^7e^{-x^2}\int_0^1 q^2 |A(q,sxq)|^2\,dq\,dx .
\end{aligned}
$$

In the limit $R\to0$ the average is $4T_{00}/3$ by the trace identity, and $J(0)=16/21$. For large $s$, use $zA\sim(1+q^2)\sin z+2iq\cos z$. The functions $zj_l(z)$ are bounded and the oscillatory integrals vanish, leaving
$s^2 J(s)\to\int_0^1(1+6q^2+q^4)dq/2=8/5$.
Thus the variance falls like inverse area at fixed duration. At $R/\sigma=4,8,16,32$ the scaled values are about 1.479, 1.569, 1.592 and 1.598. The two quadratures (256 and 384 nodes per axis, $x\le10$) agree to better than $10^{-11}$ relatively on the saved grid. Tests integrate the complex angular polynomial directly. This result quantifies coherence in one specified vacuum. It does not impose spherical symmetry on individual field modes or determine a black-hole capture probability.

## 3. Photon return and leakage in the same scattering channel

For a stationary Schwarzschild up mode set $x=2M\omega$, $s=e^{-4\pi x}$, $n=s/(1-s)$, transmission $g$ and reflection $1-g$. Use the late-time free thermal marginal, vacuum in the other input and passive linear scattering [S8]. These assumptions apply to a narrow mode or a stationary frequency bin. No superradiance occurs. For incident number $j$, the transmitted number is binomial. For random geometric input $\Pr(j)=(1-s)s^j$ the joint outgoing and returned counts $K,B$ have law

$$
\Pr(K=k,B=b)=(1-s)\binom{k+b}{k}(sg)^k[s(1-g)]^b .
$$

At fixed $j$, energy is split exactly. At fixed *returned count alone*, summation over the unobserved input yields

$$
\Pr(K>0\mid B=b)=1-(1-sg)^{b+1}>0
$$

for every finite $b$ with $0<g<1$ and finite positive frequency. This is an exact conditional counterexample to perfect recapture by the linear barrier. For the dipole table entry $x=0.4076923$, $g=0.147033$, this chance is 0.000876, 0.001751 and 0.009592 at $b=0,1,10$, respectively. Conditioning on ten returns selects an extremely rare high-input realization. It does not cause additional emission. Fixing both $j$ and $b=j$ would instead force $K=0$. The canonical input has unlimited support and is unsuitable for a microscopic finite reservoir.

The covariance is $g(1-g)n^2>0$. The negative binomial partition covariance at fixed input combines with fluctuations in the incident number. This returned port is a mode observable. Its number operator cannot be used as a positive inward contribution in addition to the complete renormalized stress [Phase 22](62-hawking-counterstreams.md).

### Far-field consistency check

Use $d\mathcal D=\sum_{\ell\ge1}2(2\ell+1)d\omega/(2\pi)$ per unit Schwarzschild time in long stationary bins. The occupation at infinity is geometric with mean $n_o=g n$. Then $\dot N=\int n_o\,d\mathcal D$, $L=\int\omega n_o\,d\mathcal D$ and

$$
S_E=\int\omega^2 n_o(1+n_o)\,d\mathcal D,\quad
S_{EB}=\int\omega^2 g(1-g)n^2\,d\mathcal D,\quad
\chi=\int\log(1+n_o)\,d\mathcal D .
$$

These are the leading extensive variance and covariance per time and the no-detection exponent $-\log P_0/\Delta t$ in an independent-bin description. The variance excludes vacuum switching noise and drift of the geometry. The approximation requires many wave periods with negligible fractional mass change. A finite quiet window is compatible with an open channel.

| Quantity | Through dipole | Through $\ell=9$ |
|---|---:|---:|
| $M\dot N$ | 1.46321e−4 | 1.47971e−4 |
| $M^2 L$ | 3.29620e−5 | 3.36395e−5 |
| $M^3 S_E$ | 8.11892e−6 | 8.40959e−6 |
| $M^3 S_{EB}$ | 3.27206e−8 | 3.27561e−8 |
| $M\chi$ | 1.46274e−4 | 1.47923e−4 |

The shot-only term gives $M^3 S_E=8.40464\times10^{-6}$ before the small positive bunching correction. These are numerical estimates from the [Phase 4 table](../results/phase4/greybody.csv). We interpolate logarithms per multipole, use the low-frequency power $x^{2\ell+2}$ matched at 0.04, and stop at 2.6. Four, eight and sixteen Gauss nodes per panel test quadrature. Multipole and frequency truncation and the original scattering errors remain. A nonzero measured outgoing energy cannot be counted again as stored mass. For signed boundary fluxes, conservation over a slab gives $E_{\rm outer}+E_{\rm inner}=-\Delta E_{\rm stored}$. It does not imply perfect instantaneous anticorrelation of horizon and asymptotic fluctuations [S2].

**Conclusion.** The calculations supply resolution tests and a channel-level escape result. There is no controlled identification between the flat scalar variance, the thermal photon count variance, and the horizon noise of the collapsing state. The missing joint calculation is specified in [report 64](64-stochastic-trapping.md).
