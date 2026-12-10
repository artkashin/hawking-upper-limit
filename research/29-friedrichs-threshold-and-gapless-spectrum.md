# Phase 12 · Friedrichs spectrum, threshold and gapless control

The Phase 11 threshold follows from the pole equation of an explicit
self-adjoint Hamiltonian. For the square-root form factor the bound state
ceases to be normalizable exactly at the continuum edge. Changing the
infrared exponent changes that conclusion. If the coupled continuum
starts at zero *absolute total energy*, a state strictly below it has
negative energy in that convention. A positive-energy protected state
requires a different argument.

## Regular Friedrichs Hamiltonian

Use dimensionless energies measured in a unit $E_{\rm unit}>0$ and time
in $\hbar/E_{\rm unit}$, unless stated otherwise. The Hilbert space is
$\mathcal H=\mathbb C\oplus L^2([\mu,\infty),dE)$, with $e_d=(1,0)$.
The uncoupled operator $H_0=E_0\oplus H_c$ uses
$(H_c f)(E)=E f(E)$, with domain
$D(H_c)=\{f\in L^2: E f\in L^2\}$. For a real $E_0$ and
$v\in L^2$, the map $Vq=qv$ and its Hilbert adjoint are bounded.
The block perturbation $W=(0,V^\dagger;V,0)$ is bounded self-adjoint
with $\|W\|=\|v\|_2$. Thus $H=H_0+W$ is self-adjoint on
$D(H_0)$, bounded below by
$\min(E_0,\mu)-\|v\|_2$, and its finite-rank perturbation preserves the
essential spectrum $[\mu,\infty)$. This regular one-excitation operator
is related to the Friedrichs and Lee families. A singular coupling outside
$L^2$ must be treated by a specified extension or renormalized model,
not by the same bounded perturbation argument.
[N1–N3](../REFERENCES.md#phase-12-dressed-states)

Solving $(z-H)(q,f)=(1,0)$ for $z$ off the spectrum gives
$f(E)=v(E)q/(z-E)$ and the projected resolvent

    G(z) = ⟨e_d,(z-H)⁻¹e_d⟩ = 1/[z-E₀-Σ(z)],
    Σ(z) = ∫_μ^∞ J(E)/(z-E) dE,            J(E)=|v(E)|².

For $z=\mu-a$, $a>0$, set $x=E-\mu$ and

    I(a) = ∫₀^∞ J(μ+x)/(x+a) dx,       Σ(μ-a)=-I(a).
    D(μ-a) = μ-a-E₀+I(a).
    D'(z) = 1+∫₀^∞ J(μ+x)/(x+a)² dx > 0.

$I(a)\ge0$, decreases with $a$, and tends to zero as $a\to\infty$
by $I(a)\le\|v\|_2^2/a$. It follows by continuity and monotonicity that
there is exactly one strictly subcontinuum eigenvalue if and only if
$E_0< E_{0,c}=\mu+I(0+)$, with the inequality interpreted in extended
reals. For $a>0$ the corresponding continuum component is in $D(H_c)$:
both $(z-E)^{-1}$ and $E/(z-E)$ are bounded on the support. A pure
continuum eigenstate with zero discrete component cannot occur because
Lebesgue multiplication has no point spectrum. A normalized eigenvector
and its bare spectral residue are

    ψ_b = √Z (1, v(E)/(z_b-E)),
    N(a) = ∫₀^∞ J(μ+x)/(x+a)² dx,        Z=1/(1+N(a)).

The pole is the dressed energy $z_b=\mu-a$, not the prescribed bare
matrix entry $E_0$. The bare vector's spectral weight at $z_b$ is
$Z$. Equality in the bare threshold equation gives an edge candidate
and requires a separate normalization test $N(0)<\infty$. Under \(v\in
L^2\) and $\mu$ finite, that condition also suffices for the continuum
component to lie in $D(H_c)$, since $E/(\mu-E)=-1+\mu/(\mu-E)$.

### Independent Phase 11 reproduction

For $J(\mu+x)=g^2 \sqrt{x}\exp(-x)$, $g>0$, the exponential unit is
$E_{\rm unit}$ and the formula is dimensionless. At the edge,
$I(0)=g^2\Gamma(1/2)=g^2\sqrt\pi$. For $a>0$, the independent
Euler-integral evaluation (splitting \(\sqrt{x}/(x+a)=1/\sqrt{x}
-a/(\sqrt{x}(x+a))\) and using a Laplace integral for the second
term) yields

    I(a) = g² [√π - π√a erfcx(√a)].

The root is unique below the band precisely for
$E_0<\mu+g^2\sqrt{\pi}$. At equality the continuum norm diverges as
$\int_0 x^{-3/2}\,dx$, and the bare residue tends to zero along the
subcontinuum branch. The Lean proof uses the Euler gamma integral,
dominated convergence on nonnegative gaps, strict monotonicity and the
intermediate value theorem. The Python check uses a separately
implemented quadrature and compares with the existing error-function
calculation from Phase 11. The Hilbert-space argument above and the
resolvent boundary calculation below are analytical and are outside the
kernel-checked scalar result.

For the dimensional family $J=C x^s F(x/\Lambda)$, $J$ has units
of energy with the stated $\delta(E-E')$ continuum normalization,
$C$ has units $E^{1-s}$, and $\Lambda$ is an energy. The original
square-root $g^2$ is the numerical coefficient when all energies
are divided by the unit chosen equal to the cutoff scale. For an
exponential $F$, $I(0)=C\Lambda^s\Gamma(s)$ for $s>0$.
A shift of *all* energies by a constant shifts $\mu,E_0,z_b$
together and leaves the gap and residue unchanged. It cannot turn a
below-band state into a positive state within the same interval on a
fixed absolute energy convention.

## Infrared and ultraviolet tests

Assume $F(0)=1$ and $F$ remains bounded above and below by positive
constants near zero. In the ultraviolet first assume sufficient falloff
for $J$ to be integrable, for example the stated exponential or
compact support. Local exponents then give:

| Quantity | Infrared condition | Consequence |
|---|---|---|
| $\int J\,dx$ | $s>-1$ | Bounded $V$ only when also ultraviolet integrable. |
| $I(a)$, $N(a)$, $a>0$ | $s>-1$ | Both finite for regular $V$. For $s\le-1$ the given model is singular even at positive gap. |
| $I(0)$ | $s>0$ | For $-1<s\le0$ every finite $E_0$ yields a sub-band pole. Its gap can become tiny, with no finite bare-level crossing. |
| $N(0)$ | $s>1$ | For $0<s\le1$ there is no edge eigenstate at $E_0=E_{0,c}$. For $s>1$ the edge eigenstate exists with positive residue. |

The marginal cases $s=0$ and $s=1$ give logarithmic divergences of
$I(0)$ and $N(0)$, respectively. For the exponential family, the
finite edge norm correction is
$C\Lambda^{s-1}\Gamma(s-1)$ at $s>1$.
If $F(y)\asymp y^{-q}$ at large $y$, ultraviolet convergence of
$\int J$, $I(a)$, and $N(a)$ requires respectively
$q>s+1$, $q>s$, and $q>s-1$. These distinct convergence conditions
do not authorize the bounded-coupling construction when $\int J=\infty$.
A singular Friedrichs–Lee operator may have a specified subtraction or
bare-energy renormalization. Removing a regulator at fixed bare parameters
is not that construction. The exponential $\Lambda$ specifies the
model's physical form factor. Quadrature limits are numerical and are
varied independently. [N2 and N3](../REFERENCES.md#phase-12-dressed-states)

Let $\delta=E_{0,c}-E_0=a+I(0)-I(a)$ for $s>0$.
Using $I(0)-I(a)=a\int J(\mu+x)/[x(x+a)]\,dx$ gives:

- $0<s<1$. Rescale $x=a u$. Then
  $\delta\sim C\pi a^s/\sin(\pi s)$ and
  $N(a)\sim C\pi s\,a^{s-1}/\sin(\pi s)$.
- $s=1$. The leading terms are
  $\delta\sim C a\log(\Lambda/a)$ and
  $N(a)\sim C\log(\Lambda/a)$ for an ordinary smooth cutoff;
  changing the cutoff scale changes subleading terms.
- $s>1$. Dominated convergence gives
  $\delta\sim (1+N(0))a$ and $Z\to(1+N(0))^{-1}$.
  The bare atom at the edge can retain finite weight even though it
  is absent above the critical bare level.

These are threshold statements on the lower side. Compact support
or multiple bands can add upper or internal gaps. In a connected
real gap the defect is strictly increasing, so there is at most one
coupled pole there, with existence fixed by the signs of its
one-sided limits. For a piecewise constant band of intensity $C$
on $[L,U]$, $\Sigma=C\log|(z-L)/(z-U)|$ off the band.
The constant one-band control produces poles below and above its
support. Two separated constant bands give a pole in the intervening
gap, as the first upper edge makes $D\to-\infty$ from above and
the second lower edge makes $D\to+\infty$ from below. Smoother
finite-band edges may have finite endpoint values, so existence can
change. An uncoupled continuum at the same energy is compatible with
an eigenstate in the coupled sector.

## Resonances and survival

For a smooth positive interior $J$, the boundary value of the
Cauchy transform is
$\Sigma(E+i0)=\operatorname{PV}\Sigma(E)-i\pi J(E)$. The bare
spectral density is

    ρ(E)= J(E) / [(E-E₀-PV Σ(E))² + π² J(E)²].

Strict positivity of $J$ at an interior energy rules out an embedded
eigenstate with a nonzero discrete component. The proposed continuum
component would have divergent $L^2$ norm. If form factors admit a
suitable analytic continuation through the cut, a zero of the continued
defect can give a resonance. In the lower half-plane the continuation
from the upper rim uses $\Sigma_{\rm phys}(z)-2\pi iJ(z)$ when
this continuation is defined locally. A simple weakly coupled pole
can yield an intermediate exponential and an approximate width, and
a branch point or virtual state can intervene near the edge. For the
square-root band, the second-sheet continuation is obtained by changing
the sign of $\sqrt{\mu-z}$ on the continued side of the cut.
Disappearance of a bound state does not guarantee a single pole or an
exponential at all times. [N1–N3 and N8](../REFERENCES.md#phase-12-dressed-states)

In the regular scalar example the bare amplitude is
\(A_d(t)=\sum_b Z_b e^{-iz_b t/\hbar}
+\int e^{-iEt/\hbar}\rho(E)\,dE\), with threshold atoms included
when normalizable. On the smooth open band this density follows by
Stieltjes inversion. A possible exceptional point at an edge gives
an atom only if the corresponding state is normalizable. If the bare
spectral weight is entirely absolutely continuous its amplitude tends
to zero by the Riemann–Lebesgue lemma. With one atom the asymptotic
bare survival probability is $Z_b^2$; a prepared normalized dressed
eigenstate has survival probability one and bare localized occupation
$Z_b$. For a general initial state the survival probability and
occupation of a chosen localized sector are different observables.
A bounded-below spectral measure is incompatible with a nontrivial
exact exponential survival amplitude over its whole time range.
The Fourier contribution of an isolated smooth onset
$\rho(\mu+x)\sim {\rm const}\,x^s$ has an algebraic
$t^{-(s+1)}$ amplitude in the generic noncritical regular example,
assuming the remaining density and other edges are smoother or
subleading. At the square-root critical edge the density behaves as
$x^{-1/2}$, so edge decay is slower. These asymptotics concern
the specified spectral measures. Infrared dressing of gravity can
change both the measure and the interpretation of survival.
[N1–N3, N8](../REFERENCES.md#phase-12-dressed-states)

## What changes with a gapless physical continuum?

A massless quantum can have arbitrarily small *radiation energy*. A
continuum of total energies can still start at the rest energy of a
particular allowed daughter plus that radiation. A positive lower edge
in a conserved sector can therefore be consistent with a globally
gapless spectrum. The edge must be the infimum of all channels actually
coupled to the state and allowed by the same conserved charges, with
momentum and quantum numbers accounted for. If the infimum includes
pure radiation at zero total energy in the specified inertial frame,
a subcontinuum pole $E=\mu-a$ with $\mu=0$, $a>0$, is negative
on that scale. For example setting $\mu=0$, $g=0.4$ and $E_0=0.1$
gives an ordinary scalar pole below zero. This is a property of the
toy Hamiltonian, with no interpretation as negative gravitational mass.
Conversely a negative excitation energy relative to a reference is
compatible with positive physical rest energy if the reference,
including its asymptotic charges, supplies the offset.

The stable-family assumption permits positive daughter masses approaching
zero. Kinematically this can make the infimum of *inclusive* continuum
energies zero in the same sector, even if a pure radiation endpoint is
excluded. Daughters arbitrarily close to the parent mass provide
arbitrarily soft radiative kinematics. These facts do not determine their
actual matrix elements. The exact possible outcomes are a restricted
coupled sector with a different lower edge, a genuinely protected
embedded eigenstate, decay in at least one channel, or a situation
without the usual isolated-pole description. The last case alone is
not evidence for spontaneous mass loss.
[Previous recoil proof](23-formal-verification.md) · [Inclusive and physical assessment](31-gravitational-dressing-assessment.md)
