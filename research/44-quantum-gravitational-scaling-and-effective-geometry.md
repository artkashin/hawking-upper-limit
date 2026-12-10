# Phase 16 · Vacuum scaling, effective gravity and corrected Schwarzschild geometry

**Result.** Quantization can make scale-related classical solutions physically distinguishable. The effective theory gives specific scale-dependent observables and some controlled changes of background and perturbation spectra. It supplies no finite critical mass of the proposed kind. The first-order local cubic Schwarzschild coefficients have a seemingly critical lapse root if extrapolated as exact functions. The second radial metric coefficient is nonzero at that point. With controlled sign and slope errors the simple classical root instead persists locally.

Use \(c=\hbar=1\) unless stated otherwise, \(m_{\rm Pl}=G^{-1/2}\), and signature \((-+++ )\). All quantum-gravity reference identifiers are in the [primary bibliography](48-quantum-scaling-references.md). The [separate RG and spectral controls](45-running-scales-and-quantum-spectral-controls.md), [framework and consistency ledger](46-quantum-gravity-approaches-and-consistency.md), and [acceptance assessment](47-quantum-scaling-assessment.md) build on these results.

## 1. In what sense is vacuum GR scale invariant?

**Established classical statement.** Four-dimensional asymptotically flat vacuum GR with \(\Lambda=0\) satisfies \(R_{ab}=0\). If \(D_s(x)=x/s\), the active change \(g_s=s^2D_s^*g\), \(s>0\), gives \(g_{s,ab}(x)=g_{ab}(x/s)\) in the chosen coordinates. This is a pullback and constant metric rescaling, with the asymptotic normalization preserved. It is not a gauge equivalence of physical states with different asymptotic ADM energy. Areal lengths and ADM mass in geometrized units scale by \(s\), and invariant curvature amplitudes in an orthonormal frame scale as \(s^{-2}\) per curvature factor. A normalized Killing surface gravity has weight \(s^{-1}\), area weight \(s^2\), and the ratio \(2GM/r\) is unchanged. For a scaled integration region the vacuum Einstein–Hilbert action including the corresponding homogeneously scaled boundary term has weight \(s^2\) at fixed \(G\). Multiplying an action by a constant leaves its source-free stationary equations unchanged. Classical **solution covariance** does not imply equality of the action or equality of quantum amplitudes at fixed \(\hbar\).

For curvature monomials with \(n\) curvature factors and \(d\) covariant derivatives contracted into a volume scalar, the dilation weight of the integral is \(s^{4-2n-d}\). The cosmological volume term would scale as \(s^4\), the Einstein term as \(s^2\), the quadratic terms as \(s^0\), and the cubic terms as \(s^{-2}\) for fixed coefficients. Their formal ratios to the Einstein term have weights \(s^2,s^{-2},s^{-4}\), respectively, for the cosmological, quadratic, and cubic terms. These ratios compare operator power counting on a general curvature scale. On the Ricci-flat background the Einstein bulk density is zero, so ratios of the actual evaluated bulk actions on that solution are generally undefined. For inference about the equations, compare characteristic sizes of the variational operators, with any exact zero retained.

In SI units the combinations \(\ell_{\rm Pl}=\sqrt{\hbar G/c^3}\) and \(m_{\rm Pl}=\sqrt{\hbar c/G}\) use a quantum constant absent from classical vacuum field equations. At a length \(L\) the Einstein contribution to the quantum phase has a characteristic \(L^2/\ell_{\rm Pl}^2\) factor. At the Schwarzschild radius, \(\ell_{\rm Pl}/r_s=m_{\rm Pl}/(2M)\). This helps organize a low-energy expansion and motivates scale dependence of observables such as \(T_H=\hbar c^3/(8\pi G M k_B)\) in its semiclassical regime. A reference mass or a point where \(L\) equals \(\ell_{\rm Pl}\) supplies no equation for an exact new state or selection rule.

### Renormalization scale, physical scale, and anomaly

A subtraction scale \(\mu_R\) belongs to a description. A physical logarithm arises from a matched combination such as

\[
 I(q)=c(\mu_R)+b\log(q^2/\mu_R^2),\qquad
 c(\mu_R)=c(\mu_0)+2b\log(\mu_R/\mu_0).
\]

Then \(I(q)=c(\mu_0)+b\log(q^2/\mu_0^2)\), independent of the arbitrary \(\mu_R\) at that order. Changing physical \(q\) is independent of changing the subtraction convention. Lean verifies the cancellation for positive scales. The E01 [weights](../results/phase16/action-weights.csv) and [matched log](../results/phase16/matched-running-log.csv) use that difference. Dimensional transmutation instead means an RG-invariant reference is fixed by matching of a dimensionless parameter, such as a contact-interaction binding momentum. A local Weyl anomaly of a classically Weyl-invariant matter sector is a failure of a quantum Ward identity, with separate scheme-independent parts and possible removable local terms. Four-dimensional Einstein gravity at fixed \(G\) has no local Weyl invariance of its classical action. Its solution dilation just described cannot itself be called an anomalous Weyl symmetry [P16-1, P16-4, P16-23].

## 2. What local and nonlocal EFT actually fix

**Established EFT analysis.** At energies well below the relevant cutoff, use an action with \(R/(16\pi G)\), local polynomials of curvature and derivatives, and explicit nonlocal contributions from the propagation of light fields. The EFT is expanded after fixing field variables and specifying its asymptotic or initial-state problem. \(R^2\) coefficients in 4D are dimensionless and a local \(R^3\) coefficient has dimension length squared. Ratios of characteristic correction operators to the Einstein term are of order \(16\pi G |c_4|/L^2\) and \(16\pi G |c_6^{\rm dim}|/L^4\), with geometry factors, derivative scale and loops accounted for separately. A common notation absorbs one \(G\) into the cubic coefficient and calls the remaining coefficient \(c_6\) dimensionless. Large Wilson coefficients can signal an additional scale or changed power counting. Small curvature by itself does not bound unknown sums, enhanced derivatives or large profile-dependent nonlocality [P16-1–P16-7].

In four dimensions the Euler density is

\[
 E_4=R_{abcd}R^{abcd}-4R_{ab}R^{ab}+R^2.
\]

Use the corresponding boundary completion when there is a boundary. Its integral is topological on the applicable class and its local metric variation vanishes. Thus \(aR^2+bR_{ab}R^{ab}+cR_{abcd}R^{abcd}\) is locally equivalent to \((a-c)R^2+(b+4c)R_{ab}R^{ab}\) plus \(cE_4\). To first order, the perturbatively invertible redefinition \(\delta g_{ab}=16\pi G(\xi R_{ab}+\zeta g_{ab}R)\) changes the Einstein Lagrangian by \(-\xi R_{ab}R^{ab}+(\xi/2+\zeta)R^2\) up to a boundary term. The Ricci operators can therefore be shifted away for the pure vacuum on-shell problem at that order. Sources and probe couplings must be redefined along with the metric. A coordinate-dependent potential or individual off-shell coefficient need not be invariant under all such choices.

The local quadratic contributions to the background equations vanish on a Ricci-flat metric in this setting. That is compatible with a quadratic topological term contributing a Wald entropy constant or changing the relative weight of topologies. The original one-loop pure Einstein on-shell ultraviolet divergence in four dimensions vanishes modulo topological, boundary and equation-of-motion issues. It does not imply that the one-loop amplitude vanishes. Massless propagation gives nonanalytic terms including \(R\log(-\Box/\mu_R^2)R\) and tensor extensions. Their discontinuities or long-distance nonanalytic coefficients are fixed by the specified light spectrum and interactions. They cannot in general be removed with local redefinitions. For example, the graviton loop generates a long-distance quantum correction in perturbative gravitational scattering. The precise split between a potential and iterated classical contributions requires a matching prescription. The two-loop Einstein divergence includes a nonredundant Riemann-cubic counterterm. Running or a divergence fixes neither its finite matched coefficient nor all third-order nonlocal terms [P16-1–P16-8].

The actual equations for a causal expectation value use a consistent in-in or initial-value prescription. A Euclidean one-loop determinant or an in-out action is not on its own a source for retarded real-time evolution. Nonlocal identities require the chosen inverses, asymptotics or regularity, and the curvature-order organization. Small \(\ell_{\rm Pl}/L\) controls a loop expansion under the specified conditions but does not uniformly ensure \(R/\Box\ll1\) for every nonlocal term near a horizon. Consequently a curvature-truncated result about an eternal metric does not establish a general theorem about the Unruh state, collapse, or all curvature orders. In the quadratic curvature treatment of the eternal Schwarzschild sector used by Calmet and El-Menoufi, the metric has no correction at that order. There can nevertheless be a logarithmic entropy correction and finite scattering corrections in different calculations. A compact matter source with its own interior data is not interchangeable with that eternal vacuum boundary problem [P16-5–P16-9].

| Input | What it can control | Scope for the threshold question |
|---|---|---|
| Fixed light-spectrum nonanalytic loop terms | Regime-specific long-distance amplitudes, low-energy nonlocal terms, and calculable contributions to some observables. | A power-law or logarithmic correction moves an observable in its domain. It does not establish a new nonperturbative spectrum. |
| Matched higher-curvature Wilson coefficients | Controlled perturbative changes to solutions and effective wave operators if the coefficients and error bounds are known. | Without matching, the sign and size of many corrections remain inputs. Local curvature squared gives no perturbative Schwarzschild modification in pure 4D Ricci-flat vacuum. |
| Treating a fourth-order action as exact | A different classical or proposed quantum model with additional propagating solutions. | Massive poles and new branches are outside the order-reduced Einstein EFT unless additional physics establishes their relevance. |
| Gravitational expectation value with matter in a specified state | Semiclassical matter stress and controlled matter-induced backreaction where the approximation is consistent. | Additional matter and state data are required. The result is not a calculation of pure-gravity endpoint stability. |

## 3. E02 and E03 · Published local cubic correction and the false double root

**Conditional EFT calculation and numerical evidence.** Use the local Riemann-cubic contribution given by Calmet and Kuipers in areal gauge, with fixed matched \(c_6\) and infinity-normalized time. Their action convention uses \(c_6 G\) multiplying the cubic contraction. The calculation does not determine the complete same-curvature-order effective action or the evaporating interior. Set \(r_s=2GM\), \(x=r/r_s\), and \(\epsilon=5\pi c_6/(G^2M^4)\). Their local terms give

\[
 ds^2=-f\,dt^2+\frac{dr^2}{g}+r^2d\Omega^2,
 \quad f=1-\frac1x+\frac{\epsilon}{x^7},\quad
 g=1-\frac1x+\frac{(54x-49)\epsilon}{5x^7},
\]

where only terms linear in \(\epsilon\) are retained. The common perturbed horizon position is \(x_H=1-\epsilon+O(\epsilon^2)\), with the remainder here denoting the expansion in this local control. The local contribution to \(\kappa/\kappa_0\) or \(T/T_0\) is \(1+2\epsilon/5\) from \(\kappa=\sqrt{f'_r g'_r}/2\) at a regular common horizon. Both coefficients preserve the same asymptotic \(1/r\) coefficient and ADM interpretation of \(M\). This geometry is stationary at the level calculated, not an evaporating causal completion. No statement about a central singularity follows by extrapolating the displayed \(r^{-7}\) terms [P16-9].

At fixed exterior areal radius, differentiation of these same local terms gives

\[
 K r_s^4=\frac{12}{x^6}-\epsilon\frac{72(24x-25)}{5x^{12}}+O(\epsilon^2),\qquad
 x_{\rm ph}=\frac32-\frac{32}{81}\epsilon+O(\epsilon^2),
 \quad \frac{b_{\rm ph}}{r_s}=\frac{3\sqrt3}{2}\left(1-\frac{64}{729}\epsilon\right)+O(\epsilon^2).
\]

Here \(K=R_{abcd}R^{abcd}\) and the light ring and capture impact parameter refer to a minimally coupled test probe in the stated metric and field convention. The light ring follows from \(xf_x-2f=0\). For a minimal massless scalar and tortoise coordinate \(dr_*/dr=1/\sqrt{fg}\), the effective potential is \(V_\ell=f\ell(\ell+1)/r^2+(fg)'/(2r)\). Its order-expanded values and curvature at selected radii are given in [cubic probe data](../results/phase16/cubic-probe-observables.csv) and checked by independent symbolic differentiation. These illustrate changes to a scattering operator. They are not gravitational perturbation spectra, which also depend on direct modifications to the kinetic and interaction operators. Explicit higher-curvature EFT studies in their own regimes can shift quasinormal frequencies and response coefficients without making the correction a new stable phase [P16-10].

### Finite local control

**Formally verified mathematical result.** On \(x\in[3/4,5/4]\), the GR function \(f_0=1-1/x\) has endpoint values \(-1/3,1/5\) and derivative at least \(16/25\). A continuous correction bounded in absolute value by less than \(1/5\) at both endpoints leaves opposite signs. A Lipschitz bound less than \(16/25\) on its slope differences preserves strict monotonicity on the interval. Therefore a unique local root persists and cannot be a fold within these controls. Smooth simple-horizon continuation also requires common, compatible metric functions and boundary conditions in the physical solution. This is a local scalar condition on an assumed regular metric expansion, not a proof of global existence or a statement about every gravitational background. A genuinely marginal operator can change its spectrum under small perturbations without this argument applying to it.

The [validity diagnostic](../results/phase16/validity-bracket.csv) bounds the displayed cubic contributions against these margins and reports the background dimensionless curvature \(\ell_{\rm Pl}^2\sqrt K\). With the illustrative \(c_6=1\), the displayed terms satisfy the conservative bracket and slope bounds at \(M=10m_{\rm Pl}\). This numerical check does not bound unknown coefficients, uncomputed nonlocal terms, or global remainder derivatives. At the formal lapse double root the derivative correction cancels the entire GR derivative at that point, so these small-perturbation certificates fail.

### Why exact roots of the truncation do not give a new black hole

**Exact countermodel.** Treating the displayed first-order \(f\) as exact gives \(\epsilon=x^6(1-x)\) at a positive root. The positive maximum is at \(x=6/7\) and \(\epsilon=(6/7)^6/7\simeq0.0566528\). At that alleged double horizon \(f=f_x=0\), but \(g=-9/35\). More generally,

\[
 g-f=\frac{54(x-1)\epsilon}{5x^7}.
\]

At any \(\epsilon\ne0\) the displayed exact functions have no common positive zero. The first-order perturbative common horizon is consistent because the mismatch there is of higher order than retained. This distinguishes a legitimate order-by-order result from spurious extrapolated roots. A vanishing resummed lapse or temperature inferred from these formulas is insufficient for a regular or causal horizon and for any radiation statement. The linearized temperature factor would formally reach zero at \(\epsilon=-5/2\), where its displayed correction already cancels the entire leading term outside the expansion's domain. Lean verifies the exact mismatch and the double-root witness. The [root diagnostics](../results/phase16/cubic-geometry.csv) report the truncation's formal root count with multiplicity and the radial mismatch, with no new solution asserted.

## 4. Extra poles and exact higher-derivative branches

**Controlled distinction.** Order reduction substitutes lower-order equations in the EFT correction terms and retains solutions continuously connected to the specified leading theory within the expansion. If a Euclidean spin-two kinetic factor is extrapolated from \(p^2(1+p^2/\Lambda_*^2)\), the dimensionless inverse at \(z=p_E^2/\Lambda_*^2\) is \(1/[z(1+z)]=1/z-1/(1+z)\). As an exact ordinary Lorentzian theory this example gives an additional massive spin-two pole with negative residue. A positive-Hilbert-space interpretation with the usual pole prescription then fails. In the low-energy expansion \(1/z-1+z+\cdots\) the second pole is not a perturbative excitation in the Einstein EFT. The [resummation table](../results/phase16/higher_derivative_resummation.csv) shows the error of retaining terms through \(z\). Treating a truncated ODE with all its higher-order initial data can create modes nonanalytic in the small coupling, including runaways or extra branches. It does not justify retaining those modes as degrees of freedom of a UV completion [P16-11, P16-12].

As a separate exact model, \(R+\alpha R^2\) has a trace equation \((6\alpha\Box-1)R=0\) in vacuum, with an additional scalaron for appropriate sign and physical branch. Generic curvature-squared dynamics can also contain the massive spin-two ghost. The non-Schwarzschild black-hole branches of Einstein–Weyl gravity and the Lichnerowicz bifurcation studied by Lü and collaborators refer to a specified exact higher-derivative theory and to its extra mode scale. They demonstrate that gravitational field equations with independently different dynamics can have branch crossings. They are not a controlled prediction of weak curvature corrections to Einstein gravity, nor an inclusive computation of decay rates. Renormalizability of a model using a higher-derivative propagator alone does not establish standard unitarity, causality and vacuum stability simultaneously [P16-11–P16-14].
