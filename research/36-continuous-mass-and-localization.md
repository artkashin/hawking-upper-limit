# Phase 14 · Continuous invariant mass and localized states

**Result.** Local relativistic quantum fields can have positive continuous invariant-mass spectra. The same two-point spectral measure can arise from an invariant generalized free one-excitation subspace or from a continuum of two freely separating particles. Identifying neutral, self-gravitating objects requires information about the full dynamics, localization and scattering. The spectral measure alone leaves all three open.

This phase uses one physical theory at a time. Units are \(c=\hbar=1\), the Minkowski metric has signature \((+---)\), and \(s=P^2\) denotes mass squared or the total invariant energy squared, as specified. Primary reference identifiers are in the [annotated bibliography](39-continuous-mass-references.md).

## 1. Mass as a spectral observable

**Established QFT and representation theory.** In an appropriate flat-spacetime positive-energy representation of translations the invariant-mass observable is \(M=\sqrt{P_\mu P^\mu}\). The joint spectrum of \(P^\mu\) carries a mass parameter independent of the continuous momentum within an individual mass representation. Wigner's classification describes irreducible fixed-mass representations. For free or explicitly given reducible representations one can assemble massive spin-zero fibers by direct integration [P14-1].

| Description | Mathematical criterion | Physical inference |
|---|---|---|
| Sharp stable Wigner particle | A one-particle subrepresentation on a positive mass shell, with nonzero spectral projection of the mass operator. | The three-momentum can have a normalized wave packet, even though a sharp momentum ket is generalized. With appropriate interpolating fields and scattering hypotheses the particle has an asymptotic interpretation. |
| Isolated pole in an interpolating two-point function | Positive delta mass at \(s=m^2\), separated from continuum support for an isolated pole. | A pole of this type identifies overlap of that field with a sharp particle. A delta measure can also sit at an edge or in a continuum if an invariant state with overlap exists. An interpolating operator can have zero overlap with a real particle. |
| Continuous mass or multiparticle spectrum | Spectral projections of mass intervals can be nonzero even when every singleton projection vanishes. | A positive measure alone gives no particle count, no location, no decay lifetime, and no interacting localized band. |
| Nonlinear family of configurations | A continuum of classical or effective solutions with different energy. | It does not construct occupied eigenstates or an invariant sector of a linear quantum Hamiltonian. |
| Superselection | Physical observables have no matrix elements between the proposed components. | A direct-integral decomposition of translations is insufficient. Interaction and observables beyond translations can access different partitions of a conserved total four-momentum. |

**Formally verified mathematical result.** Phase 13 proved the separability obstruction for distinct normalizable sharp mass eigenvectors of one symmetric mass operator. The proof uses orthogonality and disjoint equal-radius balls. Phase 14 shows how an atomless multiplication representation evades the premise. If \((m-m_0)f(m)=0\) almost everywhere, then \(f=0\) almost everywhere since the singleton \(\{m_0\}\) is null. A positive measure on a finite interval can have no atoms at all. The statement also applies to an atomless marginal over mass with additional multiplicity fibers. Generalized eigenprofiles and normalized mass packets are distinct mathematical objects.

### Control A · Stable packets of one translation dynamics

Let \(\mathcal H_1=\int_{a}^{b}{}^\oplus \mathcal H_m\,dm\) with each \(\mathcal H_m\) the scalar positive-energy one-particle representation with measure \(d^3p/[(2\pi)^3 2E_m(p)]\), \(E_m(p)=\sqrt{m^2+\mathbf p^2}\). The same Hamiltonian acts by multiplication by \(E_m(p)\). After absorbing the density of the momentum measure into the wave function at a chosen frame, a product \(f(m)g(\mathbf p)\) with the two factors normalized is a normalized state. Under time evolution it gains the phase \(e^{-iE_m(p)t}\). For each mass interval \(I\), the probability \(\int_I dm\int d^3p\,|f(m)g(p)|^2\) is unchanged. The mass is a physical observable for such preparations. Phase 14 Lean verifies the pointwise norm and mass-window integral identity. Restricting the spectrum to \([a,b]\) is an input of this control.

Fixing \(\mathbf p=0\) gives a convenient fiber for the numerical test. A flat mass packet on \([1,2]\) has autocorrelation

\[
\langle f,e^{-iMt}f\rangle=e^{-3it/2}\frac{\sin(t/2)}{t/2}.
\]

At \(t=2\pi\) the autocorrelation is exactly zero and the probability of the mass interval \([1.2,1.6]\) is still \(0.4\). This is reversible dephasing in a fixed sector. The fixed-momentum test is evaluated in a fiber. In the full direct integral a normalizable spatial packet uses normalized momentum data across a range of \(p\).

A smooth momentum envelope can produce a spatially concentrated packet in a chosen frame, with group velocity \(\mathbf p/E_m(p)\), finite spatial width and dispersion. In the scalar fixed-time position representation this can be shown by Fourier transformation of \(g(p)\) after using the corresponding normalization. It is not a generally covariant compact-support prescription for local observables or for a gravitational field. Positive-energy localization and local field algebra localization have different requirements [P14-2]. A physical compact object would also have bounded **internal** extent or a localized stress-energy distribution in a comoving description, and a persistent preparation under the full dynamics. Center-of-mass motion alone tests neither. Universal long-distance gravitational interactions further require a consistent conserved stress tensor or gravitational matching and infrared-dressed states. Neither the construction of the translation representation nor time preservation of its mass distribution supplies those ingredients.

## 2. Källén–Lehmann representation

**Established flat-spacetime result.** For a Hermitian scalar field \(O\) with vanishing vacuum mean, positivity of the Hilbert space, an invariant vacuum, the spectrum condition and Lorentz covariance give the spectral decomposition of its two-point function [P14-3, P14-4]. Translation invariance inserts the projection-valued measure of \(P\). Restricting its positive measure to the forward cone and using Lorentz invariance gives a nonnegative mass-squared measure \(\rho(ds)\) with conventional normalization

\[
\langle \Omega,O(x)O(0)\Omega\rangle=\int_0^\infty \rho(ds)\,\Delta_+(x;s),\qquad
\widetilde\Delta_+(p;s)=2\pi\theta(p^0)\delta(p^2-s).
\]

With the appropriate growth or distributional subtractions, time ordering gives \(i\int \rho(ds)/(p^2-s+i0)\). Local contact terms may appear, particularly for composite fields. They do not change the measure away from coincident points. A term \(Z\delta(s-m^2)ds\) with \(Z>0\) is a sharp spectral contribution of the chosen field. A smooth density is the discontinuity of a two-point function across its cut. A resonance pole on an unphysical sheet has a different interpretation from a real spectral delta. A positive continuous measure alone can cause time decay of particular matrix elements through phase mixing with full norm preserved.

### Controls B and H · Identical two-point measures, different sectors

**Counterexample.** For a canonical free real scalar \(\phi\) of mass \(m>0\), Wick's rule gives

\[
\langle :\phi^2:(x):\phi^2:(0)\rangle=2\Delta_+(x;m^2)^2.
\]

For total four-vector \(P\) with \(P^2=s\), two-body phase space is \(\Phi_2(s)=\sqrt{1-4m^2/s}/(8\pi)\) for \(s>4m^2\) and zero below. In the rest frame, write the relative momentum magnitude as \(q\), use the spatial delta function to set the second momentum to \(-\mathbf q\), and integrate \(\delta(\sqrt{s}-2\sqrt{q^2+m^2})\) against \(4\pi q^2dq/(4(q^2+m^2))\) with the Fourier factors. This gives \(\Phi_2\). The factor of two from Wick contractions and the \(2\pi\) in the spectral convention give

\[
\rho_{:\phi^2:}(s)=\frac{\theta(s-4m^2)}{8\pi^2}\sqrt{1-\frac{4m^2}{s}}.
\]

This measure has no point mass. The state \(:\phi^2:(f)|\Omega\rangle\) is a two-particle state. Its total invariant-mass measure can be continuous though each constituent has sharp invariant mass. For a smooth compactly supported relative momentum packet bounded away from \(q=0\), the relative wave function at fixed \(\mathbf r\) is an integral with phase \(\mathbf q\cdot\mathbf r-2t\sqrt{q^2+m^2}\). At each \(\mathbf r\), change variable radially to relative energy, which is strictly increasing on the chosen support. The resulting integrable energy density goes to zero under the oscillatory time integral by the Riemann–Lebesgue lemma. Dominated convergence on bounded balls follows from the uniform \(L^1\) momentum bound. The probability of finding the relative coordinate in any fixed ball therefore tends to zero. This supplies explicit unbound states with continuous total mass support, even though there is no particle decay.

Construct a generalized free scalar field \(G_\rho\) with exactly that positive two-point measure. Use the symmetric Fock space over the direct integral of Klein–Gordon one-excitation representations with this density. The two-point commutator is an integral of Pauli–Jordan distributions supported in the light cone. Thus spacelike smeared commutators vanish. Higher correlators of the Gaussian field follow Wick factorization [P14-5, P14-6]. Its one-excitation subspace is invariant under the free translation dynamics and has the same continuous \(\rho\) as the composite example. The theories can be distinguished through higher correlators. The centered Gaussian field has zero three-point function, while \(:\phi^2:\) has the three-point function \(8\Delta_+(x_1-x_2)\Delta_+(x_1-x_3)\Delta_+(x_2-x_3)\) at distinct spacelike points, in the same normalization. The integrals in the [comparison experiment](../results/phase14/matching-spectra.csv) change variables from \(s\) to \(q\) independently and verify the equality of spectral moments. The equality of distributions follows analytically.

A generalized free field establishes microcausality, positivity and a one-excitation continuum in the stated Gaussian model. Conventional scattering of sharp particle masses is unavailable from a positive atomless band alone. Haag–Ruelle uses an identifiable stable mass shell plus locality, and LSZ uses a suitable particle pole and asymptotic limits. Extensions treat some massive shells with surrounding massless excitations under further spectral and regularity conditions. They do not construct asymptotic particles for every point of an atomless band [P14-7–P14-9]. Conversely, failure of pole-based LSZ or Haag–Ruelle hypotheses does not diagnose physical decay. Continuous-mass field and unparticle constructions illustrate how continuum support arises from specified dynamics or a spectral input, with observables sensitive to which construction is used [P14-10, P14-11].

## 3. Coupling to gravity and the localized-sector test

**Conditional mathematical restriction.** The translation representation guarantees a total momentum operator. Coupling to a metric as a local theory usually needs more, including a suitable conserved tensor, local or gravitationally dressed observables, and consistency of the interaction. In a particular generalized free theory studied by Dütsch and Rehren the local stress tensor arises as a singular quadratic form outside the ordinary generalized free field algebra. This specific result makes the matching question explicit. It is not a theorem that every continuous spectrum is excluded from a theory containing a metric [P14-6]. Coupling a spectral density to external local operators or to discrete fields can introduce nontrivial self-energies and channel mixing. If one builds an interaction diagonal in the continuum mass labels, that is an extra operator property. The universality of a diagonal long-distance gravitational normalization cannot replace an argument about all off-diagonal transitions.

**Conditional phase-space compactness obstruction.** Suppose a local relativistic theory has the Haag–Swieca or nuclearity-type property that the map

\[
T_{\beta,\mathcal O}: A\mapsto e^{-\beta H}A|\Omega\rangle,
\quad A\in\mathcal A(\mathcal O),\ \|A\|\le1
\]

has relatively compact image for a fixed bounded localization region \(\mathcal O\), \(\beta>0\). Nuclearity is stronger than the compactness used here [P14-12, P14-13]. Take infinitely many pairwise disjoint mass windows in a bounded band and their mutually orthogonal projections \(Q_n\), with common energy-cutoff \(H\le E_*\). Assume one can locally prepare each window at that energy with a fixed nonzero yield, \(\|Q_n A_n\Omega\|\ge\epsilon>0\), with all \(A_n\) in the local unit ball. Because the energy and mass projections commute, \(\|Q_n T_{\beta,\mathcal O}(A_n)\|\ge e^{-\beta E_*}\epsilon\). For any fixed vector \(v\), orthogonality gives \(\sum_n\|Q_n v\|^2\le\|v\|^2\), hence \(\|Q_n v\|\to0\). Contraction of each \(Q_n\) and a finite net in the compact closure give uniform convergence on that closure, a contradiction.

The obstruction applies to a uniformly locally and energetically accessible continuum under the compactness assumption. It already affects infinitely many such separated windows. It does not forbid continuous mass spectra with preparation strengths tending to zero, changing size bounds, or mass-dependent energy costs. It also does not establish compactness or exact local algebras for nonperturbative gravity. Phase 13 independently shows that same-sector arbitrarily light daughters plus massless radiation can remove a proposed positive kinematical edge. Combined, these tests require a candidate theory to specify both how a localized continuum is prepared and why its full interaction preserves it.
