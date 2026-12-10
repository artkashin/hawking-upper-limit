# Phase 13 · Gravitational constraints and physical channels

**Result.** Gravitational constraints can restrict the physical state space and boundary conditions can specify sectors. The ADM constraints, diffeomorphism invariance, and the known spacetime symmetries supply no demonstrated separation between a neutral localized configuration and all lighter daughters with radiation. The decisive comparison takes place *within* the physical state space at fixed total charges. See the [assessment](34-geometric-protection-assessment.md) for the conditional obstruction and what remains open.

This phase carries forward the full-evolution exclusion and controlled Hawking test of [Phase 5](11-exclusion-and-Hawking.md), the conditional consistency results of [Phase 9](23-formal-verification.md), the distinction between full history resources and individual output quanta of [Phase 10](25-creation-resource-assessment.md), the constraint/reachability distinction of [Phase 11](28-configuration-assessment.md), and the all-channel spectral test of [Phase 12](31-gravitational-dressing-assessment.md). References marked **P13** are in the [Phase 13 source notes](35-geometric-sector-references.md). Equations use \(G=c=\hbar=1\) unless indicated. "Established" below is scoped to the theory stated with each result.

## 1. ADM reduction and the role of the boundary

**Established in classical GR.** Write \(ds^2=-N^2dt^2+h_{ij}(dx^i+N^i dt)(dx^j+N^j dt)\). With the convention \(K_{ij}=(\partial_t h_{ij}-\mathcal L_{\vec N} h_{ij})/(2N)\), the conjugate density is \(\pi^{ij}=\sqrt h(K^{ij}-h^{ij}K)/(16\pi)\). The lapse and shift impose normal and tangential constraints, and differentiability of the Hamiltonian supplies the boundary term \(B\) [P13-1–P13-4]:

\[
H[N,\vec N]=\int_\Sigma (N\mathcal H+N^i\mathcal H_i)\,d^3x+B[N,\vec N],\qquad
\mathcal H=\frac{16\pi}{\sqrt h}(\pi^{ij}\pi_{ij}-\tfrac12\pi^2)-\frac{\sqrt h}{16\pi}{}^{(3)}R+\mathcal H_{\rm matter},
\quad \mathcal H_i=-2D_j\pi^j{}_i+\mathcal H_{i,\rm matter}.
\]

For proper smearings, with no uncompensated boundary terms and consistent matter, normal smearings \(H[N]\) and tangential smearings \(D[X]\) satisfy

\[
\{D[X],D[Y]\}=D[[X,Y]],\quad
\{D[X],H[N]\}=H[\mathcal L_XN],\quad
\{H[N],H[M]\}=D[h^{ij}(N\partial_j M-M\partial_jN)].
\]

The inverse metric is a structure function. The first-class algebra enforces propagation of the constraints, subject to the equations and compatible boundary evolution. At regular points the six spatial metric components and their conjugates give twelve local canonical coordinates before reduction. Four independent first-class constraints remove eight phase-space dimensions through equations and gauge, leaving two metric polarizations per point in generic vacuum GR. Global data, singular strata, matter, and boundaries require their own analysis. Lapse and shift are treated here as multipliers. Keeping their vanishing canonical momenta gives an equivalent enlarged description.

A proper diffeomorphism acts redundantly on Cauchy data under the chosen boundary conditions. A transformation with nontrivial asymptotic action can instead have a physical generator. For lapse approaching one in an asymptotically flat rest frame, the bulk term vanishes on shell and the Hamiltonian is the ADM energy. Spatial asymptotic translations have ADM momentum generators. Angular momentum requires falloff, parity, and a choice of asymptotic frame. The statement that the proper Hamiltonian is a constraint cannot be transferred to those boundary generators. Dirac observables commute weakly with proper constraints in the classical formulation. Their algebra can still distinguish, and describe change between, physically inequivalent configurations [P13-1–P13-6].

| Space or relation | What the construction establishes |
|---|---|
| Kinematical field data | Metric and momentum data, plus matter and any prescribed boundary variables. |
| Constraint surface | Initial data solving the Hamiltonian and momentum constraints and applicable gauge constraints of matter. |
| Gauge orbit | Equivalent representatives under proper gauge transformations compatible with the boundary. |
| Reduced physical space | Gauge orbits of admissible data, with boundary observables and reduced symplectic structure where regular. |
| Reachability | Solutions of physical evolution with the selected initial and boundary conditions. A path in the reduced space need not be a physical trajectory. |

**Conditional quantum statement.** The expression \(\mathcal H_{\rm phys}=\bigcap_a\ker\widehat C_a\) assumes a representation, common domains, a physical inner product and anomaly-free constraint implementation. In field theory the physical states can be distributional in the kinematical representation. An evolution preserving this common kernel implies \(U\mathcal H_{\rm phys}\subseteq\mathcal H_{\rm phys}\). Both a localized state and a radiative state can belong to the same kernel. The off-diagonal condition \(P_{\rm red}UP_{\rm protected}=0\) for all physical times or the complete scattering operator requires a further statement. For example, a reducing projector defined by physical operators can separate **every** lower-mass channel. Domain compatibility or strong commutation with spectral projections is needed for an unbounded Hamiltonian. A generator entry that vanishes for one pair gives no result about indirect evolution. A superselection label would require a restriction on physical observables as well as dynamical invariance [P13-5, P13-6, P13-15, P13-16].

### Minimal controls for reduction

**Model A, actual disconnected reduced components.** Use canonical pairs \((q,p_q),(y,p_y)\) and any spectator canonical pair. Impose \(q^2-1=0,p_q=0\) as a second-class pair (mutual bracket \(2q\) is nonzero on the constraint surface), and \(p_y=0\) as a first-class constraint. Quotient by translation of \(y\). The physical space has two components, each with the spectator dynamics. A continuous admissible solution cannot change sign of \(q\) by the intermediate value theorem. The disconnection is exact within this phase space. A larger theory allowing intermediate off-surface histories, topology changes, or extra operators needs its own exclusion proof. The two components are already supplied by the defining constraint. There is no derivation of their gravitational counterpart.

**Model B, one gauge constraint and actual motion.** On canonical pairs \((x,p_x),(y,p_y)\), let \(p_y=0\) and \(H=p_x\). Both \(x=0\) and \(x=1\) are admissible and inequivalent, \(x(t)=x(0)+t\), and the gauge label \(y\) has no effect on that motion. In the discrete Lean control an independent physicality flag stays true as a radiative flag changes. Reachability projects to the physical variables and any reduced path lifts with a fixed gauge label. Given an invariant subset of that reduced space, projections of its trajectories remain inside it. The model establishes why the subset must be identified independently. The outgoing spherical GR example below adds a physical mass-loss counterexample to the proposed ADM argument.

## 2. Symmetries, Birkhoff's theorem and multiparticle channels

| Symmetry or property | What it constrains | Surviving channel or limitation |
|---|---|---|
| Time translations at infinity | Total energy including radiation and interaction contributions. An exact stationary eigenstate evolves by a phase given its existence. | A lighter final level and outgoing energy conserve total energy. Classical stationarity does not prove a normalizable stationary state of the complete quantum Hamiltonian. |
| Rotations and parity | Total angular momentum and overall parity when exact. | Two equal multipoles of integer \(j\) can couple to \(J=0\). Matching their parities makes the product even. |
| Time reversal | In a reversible theory with matched boundary/preparation it relates a process to its reverse. | The reverse of a decay from an excited level is absorption into that level. A collapse state and its time reverse have different boundary data. |
| Killing symmetry | Helps classify modes, define positive frequencies and conserved currents on a given background. | Fields and the full scattering state need to respect only the total imposed symmetry. A Killing horizon still has Hawking emission in the appropriate state. |
| Proper diffeomorphisms | Ward identities, allowed gravitational dressing, and removal of gauge polarizations. | Gauge-invariant multiparticle operators and transverse on-shell channels are admissible in low-energy EFT. |

**Established in classical GR.** Birkhoff's theorem gives the local Schwarzschild family in spherical vacuum (up to coordinate patches and with zero cosmological constant here). A spherical *vacuum* solution has no propagating tensor mode. Maxwell's spherical source-free \(\ell=0\) sector carries the Coulomb field and no radiative Maxwell degree of freedom. Spherical scalar matter can carry energy flux. Spherically symmetric null dust supplies an exact gravitational example. Exact truncation to spherical classical metrics and fields drops the nonspherical radiative sectors before quantization. It can therefore show stability within fewer channels. It cannot determine the inclusive rate in the unreduced theory [P13-9, P13-17, P13-18].

**Explicit quantum counterexample, Model C.** For two photons in identical angular multipole representations with \(j\ge 1\), the symmetric angular state

\[
|0,0\rangle=(2j+1)^{-1/2}\sum_{m=-j}^j(-1)^{j-m}|j,m;j,-m\rangle
\]

is annihilated by total \(J_z\) and \(J_\pm\). The \(J_z\) contributions cancel within each term. Raising one term and raising the other term at the neighboring \(m\) have equal ladder factors and opposite signs. Integer \(j\) makes the exchange parity even. For example, two electric dipole multipoles yield total \(J=0\) and even parity. Wave packets can be chosen to symmetrize the remaining variables. The tensor proof in Lean verifies the underlying \(j=1\) scalar contraction in a real Cartesian basis for any orthogonal rotation. The complete state can be a coherent rotational scalar while each field mode carries angular momentum. An analogous angular construction uses \(j\ge2\) radiative graviton multipoles in perturbative gravity.

There is also a dynamical compatibility check. Two neutral even scalar levels \(A,B\) may be coupled in a local EFT by \(\sqrt{-g}\,g_* A B F_{\mu\nu}F^{\mu\nu}\). With metric signature \((-+++ )\), the on-shell scalar amplitude is proportional to

\[
(k_1\cdot k_2)(\epsilon_1\cdot\epsilon_2)-(k_1\cdot\epsilon_2)(k_2\cdot\epsilon_1).
\]

Back-to-back momenta of energy \(e\) and a shared perpendicular linear polarization give \(-2e^2\), nonzero at every \(e>0\) if the coefficient is nonzero. The amplitude tends to zero for soft photons. A parity-even two-graviton operator \(\sqrt{-g}\,A B C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma}\) has an analogous allowed contraction. Each plane wave alone has zero Weyl-squared invariant, but counter-propagating TT waves with the same plus polarization have a nonzero cross term because their magnetic Weyl tensors have opposite signs at fixed electric Weyl tensors. This uses perturbative radiation and assumed EFT coefficients. It shows a symmetry permits couplings. It gives no matching coefficient or rate for a black hole. A conservation-law counterexample in Lean also transfers unit norm between two states in the same charge eigenspace by a rotation.

## 3. Asymptotic charges and a controlled gravitational counterexample

**Established in four-dimensional asymptotically flat GR.** The ADM energy describes the total isolated system at spatial infinity, with appropriate falloff and matching. Bondi four-momentum describes cuts of future null infinity. In standard Bondi conventions with news \(N_{AB}=\partial_u C_{AB}\) and matter limit \(T_{uu}^{(2)}=\lim_{r\to\infty}r^2 T_{uu}\),

\[
\frac{dM_B}{du}=-\frac1{32\pi}\int N_{AB}N^{AB}\,d\Omega-\int T_{uu}^{(2)}\,d\Omega.
\]

For the mass-aspect convention \(g_{uu}=-1+2m/r+\cdots\), the local balance contains an additional \(\tfrac14D_A D_B N^{AB}\). Integrated against an angle-dependent supertranslation parameter it produces the soft shear term. Energy and momentum correspond to translation harmonics. Angular momentum and extended BMS constructions also depend on boundary conditions, cut and matching prescriptions. Arbitrary singular superrotations cannot be treated as a universal set of exact charges under all asymptotic conditions [P13-7, P13-8, P13-10–P13-14].

**Model D, explicit Einstein solution in an exterior.** The outgoing Vaidya metric in areal radius is

\[
ds^2=-[1-2m(u)/r]du^2-2\,du\,dr+r^2d\Omega^2,
\qquad T_{uu}=-\frac{m'(u)}{4\pi r^2}.
\]

The field equations with outgoing null dust allow smooth \(m'(u)<0\) on a bounded interval between positive constants. The total loss is \(\int -m'(u)du=m_i-m_f\). The geometry is spherically symmetric, the Bondi shear/news can be taken zero in this Bondi frame, all \(\ell\ge1\) angular energy-flux moments vanish, and the translation charge matches by including the outgoing flux. There is no nonspherical angular-momentum flux. The same exterior topology and boundary falloffs accommodate both masses. Restrict to the exterior and its stationary retarded ends. There is no claim of a regular evaporation interior or a semiclassical stress tensor determined by a quantum state. The null dust is the physical source supplied to this exact classical solution [P13-9].

**Infrared caution.** A pair of opposite beams cancels the spatial momentum and generally has higher angular moments. A rotationally invariant quantum state can make those moments vanish in expectation without being an eigenstate of all charges. BMS balance can relate a changed hard flux to a changed soft configuration and gravitational memory. Massive daughters require timelike-infinity contributions and matching to null infinity. Infrared dressing, including possible orthogonal sectors and the failure of bare Fock overlaps, matters to amplitudes. An exclusive amplitude with no soft partners can vanish or be ill-defined while an inclusive observable still has support. Neither the soft theorem nor the BMS Ward identity calculates the hard transition amplitude after fixing the full initial and final boundary specifications. The Vaidya example is an exact classical same-total-charge balance in its spherical setting. It does not construct an all-charge quantum S-matrix for microscopic black holes [P13-10–P13-16].

## 4. Topology, horizons and physical accessibility

| Candidate | Controlled result | Test against partial mass loss |
|---|---|---|
| Cauchy surface topology and spin structure | Regular globally hyperbolic evolution uses a fixed Cauchy topology. Classical Lorentzian topology change encounters hypotheses involving causality, singularity or degeneracy. A fixed spin structure constrains admissible fields. | Adding exterior radiation can keep the topology and spin structure. A restriction on disappearance or extending the manifold says nothing by itself about lower masses in the same topological class. |
| Topological censorship | Under its asymptotic, causal and averaged null-energy assumptions, traversable access to hidden topology from infinity is restricted [P13-19]. | It constrains causal curves accessible from infinity, with no implication that every localized energy in that class is fixed. Semiclassical matter may not obey the theorem's energy hypotheses. |
| Geons and horizon topology | The \(\mathbb{RP}^3\) geon is a single-exterior discrete quotient of Kruskal with the Schwarzschild mass parameter. The same topology occurs at different masses. Its scalar Hawking–Unruh correlations have thermal and nonthermal features [P13-20, P13-21]. | Horizon topology classifications under classical hypotheses do not label each mass. Geon spin/statistics or spin structures can constrain the allowable representations. A gravitational instanton computation would require an action, quantum measure, boundary data and control of the saddle. The lack of a known instanton proves no superselection rule. |
| Event horizon | Global causal boundary of the past of future null infinity, in spacetimes with that infinity. | Causal nonescape from the interior coexists with particle creation for exterior observables in controlled semiclassical collapse. A global event horizon needs the complete future. |
| Apparent, trapping and dynamical horizons | The apparent horizon is slice dependent. Trapping horizons use local expansions. A spacelike dynamical horizon obeys matter and shear flux balances under its hypotheses. | Changes of area and mass can track flux. Classical area increase uses energy assumptions and cannot bound all quantum processes. A shrinking effective trapping region need not be a standard future spacelike dynamical horizon. |
| Isolated horizon | An inner null boundary with equilibrium and no-influx conditions imposed on that phase space. | Within that description there is no prescribed area growth. The full physical evolution could leave the isolated-horizon phase space. A boundary condition used to exclude flux cannot derive the exclusion. |
| Edge modes and horizon charges | Gauge generators with interior boundaries can require edge variables and gluing conditions. Dressing modifies subsystem localization. | Boundary algebra can distinguish states. It must still be shown to commute with the physical evolution and distinguish *all* allowed radiative states when the regions are glued. |
| Horizonless compact object | No horizon causality condition is needed for a ground state or a matter-supported stationary solution. | Presence or absence of a classical horizon alone is neither a stability criterion nor a construction of a conserved sector. |

A topological or boundary obstruction could protect a family from a specified class of transitions. Exact quantum superselection would additionally require that observables and allowed histories respect the sector. A topology-dependent energy lower bound in a specified theory might protect a least-energy state at fixed topology. That is different from protecting every mass of a continuous family sharing the topology. Conditions on complete boundary data can restrict candidate channels and must be applied to parent **and** daughter plus all radiation [P13-15–P13-25].
