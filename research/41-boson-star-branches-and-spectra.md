# Phase 15 · Einstein–Klein–Gordon branches and the origin of the instability

## 1. The relativistic boundary-value problem

**Established model equations, newly solved here.** In signature \((-+++ )\) take \(\mathcal L_m=-\nabla_a\Phi^*\nabla^a\Phi-\mu^2|\Phi|^2\) and the standard Einstein action. Write

\[
 ds^2=-\alpha^2dt^2+B^{-1}dR^2+R^2d\Omega^2,
 \quad B=1-2GM(R)/R,
 \qquad \Phi(t,R)=\frac{f(\mu R)}{\sqrt{4\pi G}}e^{-i\omega t}.
\]

With \(r=\mu R\), \(m(r)=G\mu M(R)\), \(h=m/r\), \(w=\omega/\mu\), \(u=\log(w/\alpha)\), and prime denoting \(d/dr\), the mass, lapse and radial field equations are

\[
 \rho=(1+e^{2u})f^2+B(f')^2,\qquad
 p_r=(e^{2u}-1)f^2+B(f')^2,
 \qquad m'=r^2\rho,
\]
\[
 u'=-\frac{m/r^2+rp_r}{B},\qquad
 f''=-\left(\frac2r+\frac{2m/r^2-2rf^2}{B}\right)f'
      +\frac{1-e^{2u}}{B}f .
\]

Indeed \(\Box\Phi=\mu^2\Phi\) gives the radial derivative coefficient \(2/r+\alpha'/\alpha+B'/(2B)\). Substituting \(\alpha'/\alpha=-u'\) and \(B'=2m/r^2-2r\rho\) gives the displayed expression. The implementation uses \(h'=r\rho-h/r\) and handles the regular singular terms in a collocation solve. At the center \(f=f_c>0\), \(f'=0\), and \(m=O(r^3)\). At infinity \(\alpha\to1\), \(m\to m_\infty\), and finite mass on the nodeless branch requires a decaying scalar with \(0<w<1\). No wave is injected at the outer boundary [P15-20–P15-22].

Numerically, at a large radius \(r_b\) the exterior time normalization gives \(w=e^{u(r_b)}\sqrt{B(r_b)}\) to the vacuum matching approximation. The tail has exponential rate \(k=\sqrt{1-w^2}\). We use \(f'+(k+1/r_b)f=0\) for a leading flat asymptotic Robin condition, omitting the Schwarzschild power correction of order \(1/r_b\) in the logarithmic derivative. Varying the outer matching radius and comparing with a farther Dirichlet condition tests this approximation. The latter is a numerical truncation whose location is varied, without treating it as a physical confinement wall. Acceptance also checks \(B>0\) on the numerical profiles, absence of significant nodes, \(0<w<1\), and small collocation residual. The observed asymptotic tails remain finite-box approximations rather than a proof of infinite-domain existence.

The global \(U(1)\) current is \(j^a=-i(\Phi^*\nabla^a\Phi-\Phi\nabla^a\Phi^*)\) in the chosen phase convention. Its positive dimensionless charge and the radius convention are

\[
 q=G\mu^2Q=2\int_0^\infty\frac{r^2 e^u f^2}{\sqrt{B}}\,dr,
 \qquad m(r_{99})=0.99m_\infty .
\]

Binding relative to dispersed free quanta of the same charge is \(m_\infty-q\) in these units. Negative binding restricts comparison with freely dispersed quanta alone. It does not exclude other daughters and field degrees of freedom in the same charge sector.

## 2. Numerical branches and two matched pairs

**Numerical evidence with literature-based radial classification.** The nodeless solutions use central field \(f_c\) as the continuation coordinate, held fixed in each boundary-value solve. The first mass maximum lies at \(f_c\simeq0.1916673\), with \(m_\infty=0.63300086\) and \(w\simeq0.8530484\). It agrees with the established rounded mini-boson star benchmark \(0.633\) [P15-20–P15-22]. At that point \(q\simeq0.6530030\), \(r_{99}\simeq7.8597\) and \(\max 2m(r)/r\simeq0.24035\). The branch then reaches the next mass minimum near \(f_c\simeq0.81574\), \(m_\infty\simeq0.34051\). The returned part of the spiral is plotted, with no stability classification assigned here after the second turning point.

![Mass–radius and mass–frequency diagrams for the nodeless mini-boson star family](../results/phase15/boson-star-diagrams.png)

| Match | Side of first turning point | \(f_c\) | \(G\mu M\) | \(\omega/\mu\) | \(G\mu^2 Q\) | \(\mu R_{99}\) | \(\max 2m(r)/r\) |
|---|---|---:|---:|---:|---:|---:|---:|
| Equal mass | Dilute, radially stable branch | 0.113787 | 0.600000 | 0.903472 | 0.615795 | 10.8288 | 0.16023 |
| Equal mass | Denser, one growing radial mode | 0.300894 | 0.600000 | 0.801930 | 0.612677 | 5.8703 | 0.32362 |
| Equal charge | Dilute, radially stable branch | 0.117712 | 0.603793 | 0.900641 | 0.620000 | 10.6123 | 0.16476 |
| Equal charge | Denser, one growing radial mode | 0.288967 | 0.605888 | 0.806420 | 0.620000 | 6.0272 | 0.31591 |

Matching uses a separately bracketed solve on each side. The two equal-mass stars have distinct profiles and frequencies, and the equal-charge stars have different energies and profiles. In particular, both equal-mass cases have negative free-particle binding estimates. Negative \(m_\infty-q\) alone does not classify radial stability. At the peak, increasing outer radius from 28 to 42, changing the numerical boundary condition and tightening tolerance changes the returned mass by about \(1.2\times10^{-10}\). In the two matched mass cases the corresponding variation is below \(4\times10^{-10}\); both values remain equal to six displayed decimal places. Absolute errors in the extreme dilute binding-energy difference can be proportionally larger. The alternate boundary computations and independent mass/charge integrations are linked in the [assessment](42-self-gravitating-assessment.md). This is a numerical witness of overlapping masses with different radial classifications from the same field equations.

### Charge can close a specified channel

**Conditional kinematic result.** If the stable daughter remains on the same monotone charge branch with \(Q_f<Q_i\), then the first law below gives \(M_i-M_f=\int_{Q_f}^{Q_i}\omega(Q)\,dQ<\mu(Q_i-Q_f)\), in units \(\hbar=c=1\), because \(0<\omega<\mu\) on that interval. Outgoing free massive scalars carrying the net lost charge require energy at least \(\mu(Q_i-Q_f)\) at infinity. Neutral radiation can add energy but cannot carry the deficit in charge. The channel to that daughter plus free scalar carriers is therefore energetically closed for an isolated equilibrium under the stated assumptions. The result uses the actual matter mass gap and charge. Other daughters or bound fragments with different energy per charge, and prepared states with additional energy, require new accounting. The [charge ledger](../results/phase15/charged-emission-budget.csv) checks finite differences on the dilute branch. The equal-charge witness separately admits an energy release of about \(0.002095\) in model units from the denser to the dilute equilibrium with outgoing neutral energy at fixed charge, if an appropriate transition is dynamically available. This is a kinematic comparison, not a decay-amplitude calculation. Lean checks the finite energy inequality under its stated first-law input.

### Why the turning-point test is conditional

At stationary configurations the condition is \(D(M-\omega Q)=0\) on the relevant constrained space. Along the branch the normalized first law is \(d m_\infty=w\,dq\). Differentiating stationarity along a parameter \(s\) gives

\[
 L_s \partial_s X=\partial_s\omega\,DQ(X),
 \qquad L_s=D^2(M-\omega Q),
\]

where a bilinear form or linearized operator paired against variations implements the Hessian. At a simultaneous turn of \(M\) and \(Q\), \(DQ[\partial_s X]=0\). If the branch tangent is nontrivial, physical, and in the domain, its constrained Hessian pairings vanish. A one-mode change requires additional information about the signature of the kinetic problem, constraint reduction, degeneracies and the branch's initial stability. The first-law numerical test and simultaneous turning of the two curves check the specific equilibrium data. The radial assignment uses the established nodeless mini-boson star perturbation results and is not inferred solely from plotting the mass. Turning-point arguments in other systems can diagnose secular or constrained energetic instability under different hypotheses. They cannot be applied as a universal mass-only or quantum criterion [P15-22, P15-31, P15-32]. Here we do not solve the full radial eigenvalue ODE independently. We verify the EKG equilibrium and use the explicitly sourced radial result for this model.

## 3. Linearized spectra from a fixed action

**Conditional mathematical and physical distinctions.** After fixing the gauge and taking account of constraints, a time-reversal-symmetric second-order perturbation system can have an eigenvalue problem \(L_s\xi=\sigma^2 W_s\xi\) in a physical inner product with positive kinetic weight \(W_s\). An isolated negative squared frequency yields exponentially growing and decaying solutions. A zero mode can be tangent to a family, due to a symmetry, or an accidental degeneracy. A zero mode in the true constrained space by itself is insufficient to count unstable modes or to prove a change of scattering channels. A localized normal mode is in the Hilbert space with regular and normalizable boundary conditions. A quasinormal mode with complex frequency and outgoing conditions is a resonance problem and generally does not give a normalizable stationary state. The continuous spectrum describes propagating asymptotic modes in the applicable channel.

For spherical mini-boson star perturbations of a harmonic background, the matter sidebands are proportional to \(e^{-i(\omega\pm\sigma)t}\). In the asymptotically weak-field region the scalar radial momentum obeys \(p_\pm^2=(\omega\pm\sigma)^2-\mu^2\) for real \(\sigma\) with the relevant positive-energy branch. The first zero radial frequency occurs with \(\mu-\omega\simeq0.14695\mu\). The linear scalar sidebands of the marginal real-frequency mode are therefore **below** their propagating threshold. Classical spherical gravitational waves are absent in the vacuum exterior by symmetry. A growing mode on the unstable side is not a real-frequency outgoing scattering state. This does not exclude radiation from evolved perturbations, nonlinear harmonics, nonspherical gravitons or other quantum transitions.

### E06 · A coupled negative mode without a radiative opening

**Counterexample in an autonomous model.** Consider an oscillator \(q\) and a real massive Klein–Gordon field \(u(x)\), \(x\ge0\), with conserved quadratic energy

\[
 \mathcal E=\tfrac12\dot q^2+\tfrac12 a q^2+gq u(0)
       +\tfrac12\int_0^\infty [\dot u^2+(u')^2+\mu^2u^2]dx .
\]

The quadratic form is bounded below at fixed norm by the trace inequality and defines the usual symmetric oscillator and half-line boundary problem. Variations give \(\ddot q+a q+g u(0)=0\), \(u'(0)=gq\), and the free Klein–Gordon equation in the bulk. The vanishing perturbation is an exact background for all detunings, even when unstable. For \(\ell=\sigma^2<\mu^2\) set \(u(x)=b\,e^{-\kappa x}\), \(\kappa=\sqrt{\mu^2-\ell}\), with the same time factor as \(q\). The boundary equation gives \(b=-gq/\kappa\), and the eigencondition is

\[
 a=\ell+\frac{g^2}{\sqrt{\mu^2-\ell}},\qquad
 \frac{|q|^2}{\|(q,u)\|^2}=\frac{1}{1+g^2/(2\kappa^3)}.
\]

For nonzero \(g\), the right-hand side of the eigencondition grows continuously from \(-\infty\) to \(+\infty\) as \(\ell\) increases to \(\mu^2\). There is one below-band eigenvalue. Its sign changes at \(a_c=g^2/\mu\). The state at the sign change has a strictly decaying tail with \(\kappa=\mu\), while the continuum stays at \(\ell=\mu^2\). The unstable eigenfunction for \(a<a_c\) has an exponentially growing time factor and an evanescent spatial tail. Its local energy distribution can change in time, but this pure eigenmode is not a propagating radiation channel. No coupling was switched off. Lean checks the strict monotonicity, sign change, gap and real stationary-current identity.

An independent harmonic forcing at a real frequency \(\Omega\) in the far field gives an evanescent solution if \(\Omega<\mu\), with zero cycle-averaged propagating flux. If \(\Omega>\mu\), an outgoing wave \(\operatorname{Re}(b e^{i(kx-\Omega t)})\) gives average flux \(\Omega k|b|^2/2\), \(k=\sqrt{\Omega^2-\mu^2}\). The source is external in this separate flux test, and the chosen boundary amplitude is an input. This exhibits a genuine propagating threshold different from a stability crossing. With \(g=0.3,\mu=1\), the numerical eigenvalue changes sign at \(a=0.09\), with a unit gap to the continuum there and an eigen-equation residual below \(2\times10^{-16}\) on the selected grid.

**Relation to Phases 12 and 14.** The below-band self-energy equation resembles the Friedrichs model. In Phase 12 a pole could reach a continuum boundary; here it crosses zero strictly below it. The single-Hamiltonian Phase 14 surface example loses square integrability at a band edge. Here normalizability survives the classical instability threshold. In the actual relativistic star the perturbation operator varies with the self-consistent background, while the underlying action remains unchanged. This distinction matters for the Phase 14 conditional no-go: it would require the amplitudes for the same fully specified quantum channels, not a classical eigenvalue plotted versus central field.

## 4. E01 and E07 · Dilution at small positive mass

**Mathematical result under Newtonian scaling.** Phase 11's Schrödinger–Poisson equation admits \(\psi_s(x)=s^2\psi(sx)\) with \(M_s=sM\), \(R_s=R/s\), and frequency shift proportional to \(s^2\). Hence \(M_sR_s=MR\) and \(C_s=s^2 C\) for \(C=2GM/R\). In its Gaussian subspace, \(E(R)=3M/(4R^2)-M^2/(\sqrt{2\pi}R)\), and the minimizing radius \(R=3\sqrt{2\pi}/(2M)\) makes \(E_{\min}\propto - M^3\). There is no Newtonian maximum mass from this variational dilation. Arbitrarily large formal \(M\) eventually leaves the weak-field regime, so this statement does not extrapolate physical Newtonian stability to that region. Lean verifies the scale identities and explicit witnesses of small mass with arbitrarily large radius. The new data evaluate the original Phase 11 Gaussian energy at dilated widths. They do not repeat its Schrödinger–Poisson eigenvalue experiment [P15-33].

In the relativistic mini-star dilute limit, expanding \(w\approx1\), \(B\approx1\) and the lapse recovers Schrödinger–Poisson. The dimensionless central field scales as \(f_c\propto s^2\), so \(m_\infty\propto\sqrt{f_c}\), \(r_{99}\propto1/\sqrt{f_c}\), \(1-w\propto f_c\) and \(\max 2m/r\propto f_c\). The [dilute sequence](../results/phase15/dilute-limit.csv) follows these trends, with \(m_\infty r_{99}\) approaching approximately \(9.93\) at the small end of the grid. An increasingly low mass is spatially localized at any fixed member in the classical family. There is no uniform radius bound along its approach toward zero mass, and its compactness approaches zero. The low-mass objects become dilute. At a fixed \(\mu\), the Compton length is \(1/\mu\), \(R_{99}\) increases relative to it, and \(2GM\) shrinks. For a fixed microscopic field mass the mean-field occupation also falls. The classical positive continuum cannot be assumed to be a continuum of arbitrarily small stable quantum objects.

## 5. E08 · Reduced nonlinear evolution

**Physically motivated analogy.** Full relativistic time evolution would require evolving the constrained EKG initial-value problem, control of outgoing boundaries, and a horizon diagnostic. A converged evolution of that kind was not performed. We instead use a conservative Gaussian collective coordinate for the Newtonian kinetic, attractive gravitational and attractive quartic energies at fixed norm. In reduced units and after a time normalization its potential is \(V(R)=A/R^2-B/R-D/R^3\), with \(A=B=1,D=0.28\), \(A,B,D>0\), and \(\ddot R=-V'(R)\). The attractive quartic supplies extra matter dynamics. With \(A^2>3BD\) there are two positive equilibria

\[
 R_\pm=\frac{A\pm\sqrt{A^2-3BD}}{B},\qquad
 V'(R)=\frac{B(R-R_-)(R-R_+)}{R^4}.
\]

The inner point has negative curvature, and the outer point has positive curvature. An exact unperturbed unstable equilibrium remains stationary. A small inward displacement from \(R_-\) focuses toward the imposed diagnostic stop \(R=0.15\). A small outward displacement at bound energy makes a large excursion and returns in the same conservative system. Small disturbances near \(R_+\) undergo bounded oscillation in the integration window. Adding sufficient outward kinetic energy gives monotonically expanding motion on the shown trajectory, with positive total energy and no asymptotic barrier in the outward direction. These are trajectories of a **width**, so focusing is not a relativistic collapse conclusion and expansion is not a complete field simulation. The reduced model has no dissipation to settle a new equilibrium and no physical radiation variables, so migration and radiative relaxation must be taken from actual evolutions, not assigned to a sampled width. Loss of local concentration at fixed norm is mathematically possible even without an emitted daughter particle. The [width trajectory table](../results/phase15/width-trajectories.csv) includes the conserved energy for each test.
