# Phase 16 · Running scales, dimensional transmutation and spectral controls

**Result.** One running coupling yields different improved horizon thresholds when the position-dependent scale is assigned differently. Two choices agree in the leading large-radius correction and at the classical horizon and still disagree on whether a minimum horizon mass exists. Independently, a renormalized quantum contact model produces a finite localization boundary determined by a matched binding scale. This is a genuine spectral threshold in that operator, with separation as its control variable. It supplies no gravitational mass threshold.

The [primary references](48-quantum-scaling-references.md) specify the assumptions of the running and spectral comparisons. The earlier gravitational and spectral results are reused where they address a distinct question.

## 1. E04 · One RG flow and different improved metrics

**Established RG definitions and unverified physical premise.** In four dimensions a dimensionless Newton parameter is \(g_k=k^2G_k\), so \(\partial_{\log k}g_k=(2+\eta_N)g_k\) with \(\eta_N=\partial_{\log k}\log G_k\). A nonzero fixed point of this convention has \(\eta_N=-2\). A trajectory connecting toward low-energy gravity can introduce a dimensionful crossover through its integration constants or matched relevant couplings. At the fixed point itself one cannot deduce a finite object mass, an event horizon, or an inclusive change of state space from the value of \(g_*\). Functional background-field calculations provide evidence for fixed points in specified truncations. Gauge fixing, regulator shape, background split and truncation can alter individual running couplings and their interpretation. Exact physical observables should be independent of redundant choices once the full calculation and matching are carried out. In perturbative scattering, different gravitational form factors do not generally reduce to one universal momentum-dependent \(G(k)\) [P16-15–P16-19].

Use a common illustrative trajectory \(G(k)=G_0/(1+\omega_R G_0 k^2)\) with \(G_0,\omega_R>0\). It has \(g(k)\to1/\omega_R\) as \(k\to\infty\). Write \(L=\xi\sqrt{\omega_R G_0}\), \(p=2G_0M/L\), and \(x=r/L\), with \(\xi>0\). The single-function improvement is

\[
 F(x)=1-\frac{p}{x[1+B(x,p)]},\qquad B=\omega_R G_0 k(x,p)^2.
\]

This substitution uses areal radius and a reference classical metric characterized by its long-distance ADM mass. It is not a solution of a specified effective field equation. It leaves out metric variations of the scale identification and of other terms in the action. All choices below have \(B\to0\) as \(x\to\infty\), the same asymptotic \(1/r\) ADM coefficient, and the same \(B=1/p^2\) at the reference horizon \(x=p\). They represent different hypotheses for which local length the truncation should resolve. Curvature uses \(k=\xi(K_{\rm Schw}/12)^{1/4}\); proper distance uses a Bonanno–Reuter-type interpolation with a normalization to the same reference-horizon value [P16-18].

| Prescription | \(B(x,p)\) | Root result in the improved ansatz |
|---|---|---|
| Inverse areal radius | \(x^{-2}\) | \(x^2-px+1=0\), a double root at \(p=2,x=1\) and no positive roots below. |
| Inverse curvature length | \(p/x^3\) | \(x^3-px^2+p=0\), a double root at \(p=3\sqrt3/2,x=\sqrt3\). |
| Interpolated radial distance | \((x+bp)/[(1+b)x^3]\), \(b=\gamma/2\) | Finite yes under the prescription, e.g. \(p\simeq2.455704,x\simeq1.571887\) for \(\gamma=4.5\). Across the sampled \(\gamma\) the onset varies. |
| Inverse areal resolution with a core saturation at the reference radius | \(1/(x^2+p^2)+2p^2/(x^2+p^2)^2\) | Positive root for every \(p>0\). The scale saturates as \(x\to0\), without altering the leading IR correction or the matching point. |

For the distance prescription, a root with \(y=x/p\in(0,1)\) satisfies

\[
 p^2=\frac{y+b}{(1+b)y^2(1-y)}.
\]

Its minimum solves \(2y^2+(3b-1)y-2b=0\). In the saturating case, the analogous root condition is

\[
 p^2=\frac{y(y^2+3)}{(1-y)(1+y^2)^2}.
\]

The right-hand side tends from zero to infinity. Its derivative has positive denominator and numerator \(2y^5-y^4+10y^3-6y^2+3\). On \((0,1)\) this is positive, since \(10y^3-6y^2+8/25=2(y-2/5)^2(5y+1)\) and \(3-8/25-y^4>0\). The saturated equation therefore has one positive root. The areal and saturating prescriptions even share \(F(x)=1-p/x+p/x^3+O(x^{-5})\) as \(x\to\infty\) at fixed \(p\). Horizon existence in this comparison is not determined by that large-radius expansion or normalization.

**Numerical evidence and formally verified core.** At \(p=2.5\), areal and interpolated-distance prescriptions have two roots, the curvature prescription has none, and the saturating prescription has one. The [root table](../results/phase16/rg-scale-setting.csv) and [critical comparison](../results/phase16/rg-critical-comparison.csv) give the parameters and consistency checks. Lean verifies the areal existence criterion and the strictly positive saturating root by bracketing the polynomial. Thresholds from this construction are sensitive even when several natural matching conditions agree. These prescriptions are comparable *as kinematic ansätze*. They need not be equally accurate descriptions of a complete diffeomorphism-consistent action. A physical observable would need such a derivation and independent matching before any of the thresholds could be assigned significance. A double zero of this ansatz function does not define a decay amplitude or establish regular causal dynamics.

![Formal cubic lapse root, RG scale sensitivity and the dimensionally generated two-center spectrum](../results/phase16/quantum-scaling-diagnostics.png)

## 2. E05 · A genuine spectral boundary from dimensional transmutation

**Physically motivated analogy.** A two-dimensional attractive contact interaction gives a clean example of a quantum scale and a physical change of normalizability. It describes a nonrelativistic particle with point interactions. It is not a model of gravitational geometry. Use units \(\hbar^2/(2m_{\rm part})=1\), and a circular momentum cutoff \(\Lambda_c\) for the single-center contact with attractive coupling \(-g_{\Lambda_c}\). The negative eigenvalue \(-\kappa_0^2\) requires

\[
 g_{\Lambda_c}^{-1}=\int_{|\mathbf p|<\Lambda_c}\frac{d^2p}{(2\pi)^2}\frac1{p^2+\kappa_0^2}
 =\frac1{4\pi}\log(1+\Lambda_c^2/\kappa_0^2).
\]

Matching \(\kappa_0>0\) makes the bare coupling run. In a logarithmic subtraction convention subtract \((1/(4\pi))\log(\Lambda_c^2/\mu_R^2)\) from the inverse bare coupling before removing the cutoff. The resulting inverse renormalized coupling is \((1/(2\pi))\log(\mu_R/\kappa_0)\). Accordingly \(\kappa_0=\mu_R\exp[-2\pi/g_R(\mu_R)]\) is independent of the subtraction point when the coupling is matched. An attractive two-dimensional contact interaction lacks a classical distinguished length in its dimensionless description. The self-adjoint domain and matched bound energy carry a scale in the quantum problem. The [cutoff calculation](../results/phase16/contact-renormalization.csv) independently integrates the momentum integral as this matched parameter is held fixed [P16-20, P16-21].

Now place two identical centers a distance \(d\) apart, using the *same* single-center matching. For \(E=-\kappa^2<0\), the decaying Green function profiles are proportional to \(K_0(\kappa |\mathbf r-\mathbf r_j|)\). Near a center the self-term behaves as \(-\log r+\log(2/\kappa)-\gamma_E\). The boundary value relating its logarithmic singularity and regular part is set by \(\kappa_0\). Matching the other center's regular contribution yields the two eigenconditions

\[
 \log(\kappa/\kappa_0)=+K_0(\kappa d)\quad\text{(even)},\qquad
 \log(\kappa/\kappa_0)=-K_0(\kappa d)\quad\text{(odd)}.
\]

The even defect is strictly increasing and crosses zero above \(\kappa_0\). The odd defect \(D(\kappa)=\log(\kappa/\kappa_0)+K_0(\kappa d)\) is strictly increasing because \((zK_1(z))'=-zK_0(z)<0\) and the limit of \(zK_1(z)\) at zero is one. It is positive at \(\kappa_0\) and has limiting value \(D(0)=\log[2e^{-\gamma_E}/(\kappa_0d)]\). Hence the odd bound state exists exactly for

\[
 d>d_* = 2e^{-\gamma_E}/\kappa_0.
\]

At equality the threshold odd zero-energy profile at large distance behaves as a difference of logarithms, with a dipole tail proportional to \(d\cos\theta/r\). Its squared radial integral diverges logarithmically in two dimensions. There is no normalized additional state at equality. Even and odd labels are induced by reflection about the midpoint of the two identical fixed centers. The interaction does not have a gate at \(d_*\). The new branch follows from the self-adjoint point interaction and its matched scale. Lean checks the exact conditional sign criterion from a continuous strictly increasing defect and the endpoint signs. Bessel asymptotics, the domain matching and the finite physical control length are analytical inputs. The [eigenvalue table](../results/phase16/contact-two-center-spectrum.csv) shows the below-continuum odd state approaching zero at the derived distance, and tests rescaling by different matched \(\kappa_0\) [P16-21, P16-22].

The control distinguishes a sharp *change in existence of a normalizable stationary state* from an inclusive decay transition. When the system is placed in an isolated state, any subsequent transition still needs an interaction, final states and a conserved-energy ledger. Changing the center separation is changing a physical configuration of the external supports; it is not assigning a mass gate to an isolated gravitating object.

### E06 · Instability and radiation are separate tests

Phase 12 already exhibits a dressed state meeting a continuum or surviving inside it under precise channel conditions. Phase 14 shows loss of a localized lattice state at a real band edge and a conditional no-go for a common analytic channel space. Phase 15 shows an actual stability sign change with the radiative continuum still separated, together with a coupled-mode counterexample that stays evanescent on the unstable side. These controls are not repeated. The new contact problem supplies a case where quantum scale generation changes the number of localized states. It does not show concurrent opening of a mass-reducing transition. Conversely, if a particular hard channel has nonzero amplitude \(A_0\) and the full correction obeys \(\|\delta A\|<\|A_0\|\), its amplitude cannot vanish. Lean verifies this inequality implication. A finite-order calculation generally does not give that bound uniformly near soft limits, and this result cannot be applied to unidentified dressed states. It is useful for clarifying what a genuinely controlled exclusion of a proposed exact shutdown would require.

## 3. E07 · Matched low-energy data leave different short-distance behavior

**Counterexamples.** Two nonnegative, finite pole measures give Euclidean response functions

\[
 D_A(z)=\frac2{z+2},\qquad D_B(z)=\frac{1/4}{z+1}+\frac{9/4}{z+3}.
\]

They share \(D(0)=1\), \(D'(0)=-1/2\), and differ at second order. For example \(D_B(1)-D_A(1)=1/48\). They can be realized by positive combinations of free local scalar spectral weights, with different pole masses and multiplicities. This control uses positive norms and conventional relativistic spectral positivity for the example fields. It is not a proposed gravitational response. Lean checks the fixed matching and inequivalence data. The [samples](../results/phase16/matched-uv-poles.csv) converge in the expected difference divided by \(z^2\) toward \(1/12\).

For a separate kinematic profile control, let \(h_A(x)=x^2/(1+x^2)^{3/2}\) and \(h_B(x)=h_A(x)+1/[x(1+x^2)^3]\), with \(F_i=1-p h_i\). Both functions have the same expansion through the \(x^{-5}\) term at fixed \(p\). Their difference in \(F\) has leading order \(p/x^7\). \(h_A\) has its finite maximum \(2/(3\sqrt3)\) at \(\sqrt2\), so the core-regular profile has no horizon root below \(p=3\sqrt3/2\). For \(h_B\), the extra term diverges at zero, making a root possible for every \(p>0\) by continuity. The second profile is singular at the center. Neither solves a supplied quantum gravitational field equation or supplies a microscopic causal completion. The example uses explicit different UV behavior to show why knowledge of a finite exterior expansion cannot select it [data](../results/phase16/matched-uv-metrics.csv).

## 4. E08 · Discrete geometry with a continuous invariant mass

**Conditional mathematical and numerical control.** On \(\mathcal H=\mathbb C^2\otimes L^2([a,b],dm)\) with \(0<a<b\), let \(\hat A=\operatorname{diag}(A_1,A_2)\otimes1\) with \(A_1\ne A_2\), and \(\hat M=1\otimes(m\cdot)\). They are commuting self-adjoint operators. On either geometry eigenspace the mass is multiplication by a continuous coordinate. A sharp mass eigenprofile would be supported on a measure-zero singleton and is zero in \(L^2\). Each state can be a finite-norm wave packet with a mass distribution. Lean reuses Phase 14's atomless proof in both fibers. The [spectral measures](../results/phase16/discrete-geometry-continuous-mass.csv) give sample normalized window probabilities with the same two discrete eigenvalues; the singleton probability is exactly zero in the model.

If an operator identity \(\hat M=F(\hat A)\) held on the same physical Hilbert space, with the appropriate domains and functional calculus, a complete area eigenbasis would also diagonalize mass. Pure-point spectral measure can have limit points in its closed spectral set, which is not an atomless mass distribution. Commutativity alone only permits a joint spectral measure, with independent mass support inside each area eigenspace. The classical relation \(A_H=16\pi G^2M^2\) for the Schwarzschild family does not give this operator identity across generally dressed physical states. Neither scenario gives zero transitions without a statement about interaction or the full admissible outgoing-state space. See the [framework analysis](46-quantum-gravity-approaches-and-consistency.md) for the distinction between geometric and physical observables in gravity.
