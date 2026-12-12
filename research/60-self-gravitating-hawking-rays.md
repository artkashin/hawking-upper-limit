# Phase 21 · Can Hawking radiation trap itself again?

[Issue 4](https://github.com/artkashin/hawking-upper-limit/issues/4) · [Phase 20 criteria](59-gravitational-oscillations.md) · [Sources](61-oscillation-and-evaporation-references.md)

**Decision.** The post-infall equations of a soluble semiclassical dilaton model forbid the required outward-to-trapped sign change along an initially expanding null ray. The outgoing luminosity is positive before terminal matching. A separate four-dimensional spherical energy bound excludes a new enclosing trapped sphere outside the initial Schwarzschild radius under the stated budget. Neither argument controls an arbitrary four-dimensional microscopic collapse. The proposed recurrent mechanism has no established activation mass.

## 1. Audit of the original power argument

For a Schwarzschild reference mass $M$ use $r_s=2GM/c^2$, $m_P^2=\hbar c/G$, $x=M/m_P$ and $t_c=r_s/c$. Taking the ideal two-polarization blackbody luminosity at infinity,

$$
P_H=\frac{\hbar c^6}{15360\pi G^2M^2},\qquad
\eta=\frac{P_H t_c}{Mc^2}=\frac{1}{7680\pi x^2}.
$$

$t_c$ is a dimensional scale. A static clock at the horizon does not exist. The product of a mean asymptotic power and this time does not measure stress in a local freely falling frame. Outgoing Hawking quanta are predictions for an asymptotic field state. Their construction does not prescribe a shell of positive particles created at a unique radius. No direct observation of astrophysical Hawking radiation is assumed [H1].

**Formal extrapolation.** $\eta=1$ gives $x=0.0064379034$. In Planck units, integrating the very same law $\dot x=-C/x^2$, $C=1/(15360\pi)$ over the initial crossing time gives a fractional change $1-(1-3\eta)^{1/3}$ only for $3\eta<1$. At the proposed equality the law exhausts its formal positive-mass solution already at one third of the reference interval. Even the fixed-rate estimate is inconsistent there. The adiabatic approximation requires much smaller fractional change. Curvature control can fail earlier.

Using Phase 4's spin-one transmission table and independently integrating the moments, the unrestricted photon luminosity is approximately $3.364\times10^{-5}/x^2$, moving the formal equality to 0.00820238. For $n$ identical copies of the ideal field the root scales as $\sqrt n$. Real species have different spin, rest thresholds and transmissions. These shifts diagnose dependence on the assumed spectrum.

| Photon prescription at the ideal equality | $P t_c/(Mc^2)$ |
|---|---:|
| Unrestricted ideal | 1 |
| Unrestricted Schwarzschild | 1.62327 |
| Energy-truncated ideal | 5.80e−11 |
| Energy-truncated greybody | 3.19e−19 |
| Phase 4 microcanonical sum | 2.82e−22 |
| Greybody with single-photon recoil cap | 9.97e−21 |

These are counterfactual continuations of specified spectra. No entry gives a reliable endpoint probability. For one photon of energy $e$ in the parent rest frame, $M_f^2=M^2-2Me$ in natural units, so $e\le M/2$. Mean invariant mass drift differs from luminosity by recoil. Balanced radiation can use up to the full budget. For the truncated greybody model the soft rate survives at any positive mass and the small-$x$ power scales as $x^8$ within its assumptions. An upper cap on available energy alone gives no zero transition amplitude.

## 2. What would count as capture in 4D?

Use $G=c=1$. The spherical Misner–Sharp mass satisfies $1-2m/R=\nabla^a R\nabla_a R$. Future trapping requires **both** future null derivatives of the areal radius to be negative [H2]. Along a future outgoing generator initially expanding, a transition to negative expansion before escape is required for capture by a newly formed spherical future-trapped region. This is a causal test with no arbitrary synchronization of a distant clock and a central proper time. A marginal surface does not determine the global event horizon. A material particle can turn without a trapped surface.

For shear-free radial null congruences, affine Raychaudhuri evolution in Einstein gravity gives
$$
\theta'=-\theta^2/2-8\pi T_{ab}k^ak^b,\qquad
R''=-4\pi R\,T_{ab}k^ak^b.
$$
Hence a sign reversal on a regular segment requires $4\pi\int R T_{kk}d\lambda>R'_{\rm start}$ by its end. For purely outward null dust parallel to $k$, $T_{kk}=0$ at any intensity. Gravity is present, yet this direct co-propagating focusing term vanishes. Angular spread, counterstreaming matter and quantum stress can change the conclusion. In nonspherical geometry shear also enters. A real Hawking state cannot simply be replaced by a single null-dust beam near the horizon.

**Energy bound.** For an isolated spherical configuration with initial total energy $M_0$, assume $m(R)\le M_0$ on the tested surfaces. This holds in the exterior control below. It is not a general energy condition for renormalized quantum stress. For $R>2M_0$, $2m(R)/R<1$. Converting central energy into radiation cannot enlarge this bound by counting both reservoirs twice. Radiation alone from one recoil-limited photon would have a spherical compactness estimate at most $1/2$ at $R\ge2M_0$. A photon itself is not a spherical shell. A smaller trapping surface after the original horizon retreats requires separate dynamics, as do angularly localized collisions.

### Exterior control with a specified luminosity

For retarded Vaidya $ds^2=-(1-2m(u)/R)du^2-2\,du\,dR+R^2d\Omega^2$, take $dm/du=-C/m^2$ during a finite pulse, constant mass otherwise. This is a **prescribed closure** for comparison. The reduced solution below supplies the independent coupled calculation. The positive outgoing density is $T_{uu}=-m'(u)/(4\pi R^2)$. Along spacelike slices $t=u+R$ the enclosed mass is $m(t-R)$, with $\partial_R m|_t=-m'(u)$. The shell energy between cuts equals the integral of the luminosity between the corresponding retarded times. Future expansions in the chosen normalization are $2/R$ and $-(1-2m/R)/R$.

At $M_0=100$ in Planck units take $R\ge3M_0$ and duration $8M_0$. At $t=14M_0$ the outgoing shell occupies $6M_0<R<14M_0$, and its energy is $1.658\times10^{-6}$ in Planck units. The interior mass falls by the same amount. All these spheres remain untrapped. Nothing here resolves the near-horizon stress.

![4D exterior energy and null expansions](../results/phase21/exterior.png)

At the same total mass 1 and radius 3, the Phase 19 matched outward and inward null shells have the same compactness 2/3 but different futures. The outward shell disperses, the inward one can reach 2. A massive dust shell of proper mass 1.15 initially moving outward at proper speed 0.35526 turns at 4.40833. These controls distinguish orientation and binding. A turning shell supplies neither a Hawking production state nor a subsequent bounce.

## 3. Coupled calculation in RST dilaton gravity

**Scope [H3–H5].** Use the large-$N$ Russo–Susskind–Thorlacius model with massless conformal matter, anomaly and the particular local dilaton counterterm enabling exact semiclassical equations. Use $\lambda=1$, positive anomaly coefficient $\kappa$, $a=\kappa/4$. Values printed at $a=1$ are scaled illustrations of the dimensionless equations. The physically controlled interpretation takes large $N$, with masses and dilaton area scaled accordingly, and stays away from strong coupling. Finite ghost shifts in the literature depend on conventions. No conversion of $a$ into a 4D Planck-mass threshold is implied.

### State, field equations and initialization

Use linear dilaton vacuum before the collapsing classical pulses, no incoming thermal bath, and normal ordering in past affine vacuum coordinates. In Kruskal gauge $ds^2=-e^{2\phi}dX\,dy$, $X>0,y<0$, write $A=e^{-2\phi}$ and $H=A-a\log A$. This is an area analogue, not a 4D radius. On the regular branch $A>a$ the transformation is increasing. In the equal-field gauge the two kinetic terms of the transformed constraints cancel and the exponential interaction becomes constant. The anomaly and vacuum boundary functions give
$$
H_{Xy}=-1,\qquad H_{XX}=a/X^2-T^{\rm in}_{XX},\qquad H_{yy}=a/y^2.
$$
Vacuum has $A=-Xy$ on the physical patch. Integrating a shock $T^{\rm in}_{XX}=\sum_i(M_i/X_i)\delta(X-X_i)$ yields
$$
H=-Xy-a\log(-Xy)-\sum_i(M_i/X_i)(X-X_i)_+ .
$$
The geometry follows from inversion of $H$, including the anomalous logarithm. The code excludes post-endpoint infall. The examples start with a forming shock. We use only the exterior domain determined by the chosen initial state up to the first relevant terminal boundary.

After the final pulse define $M=\sum M_i$, $P=\sum M_i/X_i$, $v=\log X$, $y=-P-e^{-u}$, $B=e^{v-u}$, $q=(1+P e^u)^{-1}$. Here $P$ denotes an incoming Kruskal momentum, distinct from luminosity. Define the regularity excess
$$
D=H-H(a)= B-a-a\log(B/a)+M-a\log(1+Pe^u).
$$
The metric is $ds^2=-(B/A)dv\,du$. No time-dependent mass loss function was inserted. Null derivatives of the dilaton measure are
$$
\theta_v=\partial_v\log A=\frac{B-a}{A-a},\qquad
\theta_u=\partial_u\log A=\frac{-B+aq}{A-a}.
$$

**Conditional analytical obstruction.** For fixed outgoing $u$, $B=X e^{-u}$ increases strictly with $X$. An expanding ray with $B>a$ cannot later cross to $B<a$. Both signs are negative in the regular strip $aq<B<a$. The marginal line $B=a$ has excess $D_h=M-a\log(1+Pe^u)$, strictly decreasing. It meets the critical line at
$$
u_s=\log[(e^{M/a}-1)/P].
$$
The $A>a$ marginal dilaton shrinks toward $a$. A new incoming pulse changes the solution and can focus rays. After the last pulse, no additional outgoing-to-trapped reversal is available in this branch. This is stronger than a finite-time failure to see a return.

### Radiation, energy and local stress

The past outgoing affine coordinate is $p(u)=-\log(P+e^{-u})$ up to an additive constant. Thus $p'=q$, $q'=-q(1-q)$. The Schwarzian in the RST stress convention gives $F_\infty=-(\kappa/2)\{p,u\}=a(1-q^2)$, strictly positive before matching for positive input and finite $u$. This is the Phase 2 conformal calculation with the RST stress normalization. The ray map follows from the same constrained geometry. Integrating from the past gives [H4]
$$
E_{\rm out}=a[\log(1+Pe^u)+1-q],\qquad M_B=M-E_{\rm out}.
$$
Along a fixed $B$ tube the evolution is $\dot A=-a(1-q)A/(A-a)$, $\dot q=-q(1-q)$, $\dot M_B=-a(1-q^2)$. The common vacuum data and constraints fix all three. No additional pair-production rate is added.

For $\sigma=\tfrac12\log(B/A)$ the renormalized conformal matter stress after the pulses in this convention has
$$
T_{uu}=\kappa(\sigma_{uu}-\sigma_u^2)+F_\infty,\qquad
T_{vv}=\kappa(\sigma_{vv}-\sigma_v^2),\qquad T_{uv}=-\kappa\sigma_{uv}.
$$
The metric derivatives describe polarization and anomaly contributions. These are state-dependent expectation values with vacuum subtraction and the local geometric terms fixed by the model. The measured outward flux on a fixed-$B$ timelike tube is $(A/B)(T_{uu}-T_{vv})$, from the orthonormal tangent and outward normal. These observers are accelerated but regular at $B=a$ for $A>a$. They are not static Schwarzschild observers. Their local readings need not agree across tubes or equal an accumulated conserved energy. The exact asymptotic ledger supplies that energy. At $M=12,a=1,u=5$, local fluxes are about 10.07, 1.73 and 1.00085 for $B=1,12,10^4$, while $F_\infty\simeq1$. Large frame flux and the absence of renewed trapping coexist. Negative $T_{vv}$ on the marginal tube is not an exterior supply of positive particles.

At $u_s^-$ the formal emitted energy is $M+a(1-e^{-M/a})$. The corresponding Bondi energy is negative. The conventional matching supplies a negative burst of energy $-a(1-e^{-M/a})$ and a shifted vacuum. That **extra boundary prescription** is not simulated as a prediction. The experiments stop before $u_s$. The anomalous endpoint exposes loss of control, not a measured negative-mass object. Even the usual matching leaves a positive net energy $M$ outside.

### Numerical falsification checks

The reference runs use $a=1$, one shock at $X=1$ of mass 8, 12 or 20, and a split profile $(1,8),(1.5,4)$ of the same total mass 12. A rescaling to $a=10,M=120$ tests parameter dependence. We integrate the coupled tube system with RK4 from its first post-pulse cut, solve the outgoing characteristic constraint by midpoint steps, compare with the exact field and independently integrate the flux. Nested tubes are evaluation surfaces in the open solution. There is no reflecting outer grid.

| Mass 12, single pulse | 32 steps | 64 | 128 | 256 |
|---|---:|---:|---:|---:|
| Maximum marginal $A$ error | 1.47e−5 | 1.08e−6 | 7.25e−8 | 4.66e−9 |
| Maximum Bondi energy error | 3.75e−7 | 2.18e−8 | 1.31e−9 | 8.05e−11 |
| Outgoing integration error from $B=2$ to 64 | 0.03077 | 0.007694 | 0.001924 | 0.000481 |

The standard cuts end at $u_s-0.5$. The single and split pulses have $u_s=9.51509$ and 9.63287. In all runs energy balance errors are below $5\times10^{-12}$. Along the exterior grid $1.05a\le B\le64a$, the outgoing sign stays positive and the ingoing sign negative. In the single mass-12 run the largest local flux discrepancy from infinity falls from 0.132 to 0.0132 to 0.00132 as $B$ goes from 100 to 1000 to 10000. Direct unshifted-coordinate reconstruction loses precision through cancellation at late times, reaching an absolute area discrepancy of $5.6\times10^{-6}$ at mass 20. The shifted formula avoids that subtraction. The near-terminal portions of the plots are formal, including the local flux upturn.

![Crossing estimates, RST frame flux, expansion signs and energy](../results/phase21/rays.png)

[Full diagnostics](../results/phase21/checks.json) · [Verification](../results/phase21/verification.txt)

## 4. Phase 20 handoff and decision

| Condition | Status here | Test that could change the decision |
|---|---|---|
| A. Observable repeated trapping | Fails before the RST endpoint. Later continuation undefined | Demonstrate a regular sequence of distinct trapped regions and releases using invariant or relational observations |
| B. Recapture of outward energy | Excluded on expanding post-pulse RST rays. The 4D radial dust control also escapes | Show a self-generated counterstream, finite-angle focusing or another mechanism giving a sign reversal before escape |
| C. Zero inclusive leakage | Fails in RST by a positive massless flux. In the 4D exterior control luminosity is supplied | Compute a single renormalized state and its inclusive flux over a complete cycle, with no external replenishment |
| D. Dynamically protected sector | Unresolved in full gravity. A singular termination cannot supply a recurring orbit | Construct its preparation and show zero coupling to every independent open channel plus stability under perturbations |
| E. Upper stable mass | No edge found. For every $P>0$ the preterminal RST flux has the same positive sign. The power equality is spectrum-dependent | Derive a mass-dependent change in physical support or coupling that survives finite energy and recoil |

**Remaining scope.** Two-dimensional massless conformal fields propagate along characteristics without a 4D angular barrier, massive timelike ejecta or propagating tensor degrees of freedom. In four dimensions curvature can return some waves. The nonzero spin-one transmission in the controlled Schwarzschild calculation leaves escaping flux. Massive products may return when bound or escape to timelike infinity, which requires a separate detector and energy ledger. Soft gravitons, spin-singlet multiple quanta, lighter daughters and fragmentation must all be included if available. A leading soft theorem alone cannot force a hard transition. Even summable losses may preserve a limiting mass without exact return. Local signed flux cannot be inserted as a positive cycle fraction.

A decisive microscopic calculation would require regular collapse-state data, causal renormalized stress including fluctuations or a justified substitute, dynamical geometry through the strong regime, and all asymptotic channels in one theory. No bounce, minimum radius or perfect reflector follows here. The original hypothesis fails in the tested evaporation model. Its unrestricted quantum-gravity version remains unresolved.
