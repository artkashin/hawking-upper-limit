# Phase 5: scales, fluxes and invariants

## Dimensions

Write dimensions as powers of (mass, length, time). The columns for (G,c,hbar) are (-1,3,-2), (0,1,-1), (1,2,-1). The corresponding matrix is invertible, so each dimensional monomial is unique given these constants and a convention for dimensionless prefactors. SymPy solves each system over the rationals. A second check constructs E_P=sqrt(hbar*c^5/G), l_P=sqrt(hbar*G/c^3), t_P=l_P/c and forms ratios independently.

| Quantity | Natural scale |
|---|---|
| Energy, length, time | E_P, l_P, t_P |
| Momentum | E_P/c |
| Force and energy per length | c^4/G |
| Power | c^5/G |
| Energy density | E_P/l_P^3 = c^7/(hbar*G^2) |
| Mass density | c^5/(hbar*G^2) |
| Energy per area | E_P/l_P² = c^(11/2)/(hbar^(1/2)*G^(3/2)) |
| Energy per spatial volume per time | Q_P = E_P/(l_P³*t_P) = c^(19/2)/(hbar^(3/2)*G^(5/2)) |
| Energy per geometric four-volume (x0=ct) | Q_P/c |
| Action and action per geometric four-volume | hbar, hbar/l_P^4 |
| Curvature and curvature squared | l_P^-2, l_P^-4 |
| Spatial and temporal stress gradients, in a specified orthonormal frame | (E_P/l_P³)/l_P, (E_P/l_P³)/t_P |

The suggested c^10/(hbar*G²) is E_P/t_P³ with dimensions J/s³, rather than J/(m³ s). The correct transfer scale is about 8.59346e156 J/(m³ s). E_P/(geometric four-volume) is numerically Q_P/c when evaluated at l_P^4. Stress-energy gradients can depend on the frame and index contraction; dimensional units do not select a tensor norm. Force, tension, and power admit hbar-free scales and can be conjectured in classical GR. The appearance of hbar in the other scales supplies a reference unit, with no deduction of a bound or quantization.

## Defining the quantity before testing a ceiling

Use -+++ and c=1 in the geometric formulas. A detector with normalized 4-velocity u measures density T_ab u^a u^b; in its frame a unit spacelike normal n selects signed flux -T_ab u^a n^b. Proper time is defined along that detector. Proper 3-volume depends on the chosen spacelike slice; the spacetime measure dVol_4=sqrt(-g)d^4x is invariant for a specified region. Neither a region nor its invariant measure uniquely selects energy or energy transfer.

The measured energy current J^a=-T^a_b u^b obeys divergence(J)=-T^{ab} nabla_(a u_b) for conserved matter stress. It is conserved for Killing u (or for a suitable Killing field without local normalization); generic dynamical geometry has no such field. Signed boundary integrals count net transfer; taking positive outgoing flux, total magnitude, exchanged subsystem energy or stored energy gives different quantities. Positive-only operator definitions must specify spectral projection or a measurement protocol; taking the positive part of an expectation is not generally the same as the expectation of the positive part. Negative quantum energy makes this distinction important. On null boundaries one needs the directed surface element and, for separately normalized null energies, a normalization tied to an observer or a physical boundary rule. Rescaling the null parameter rescales T_kk and affine measure differently; using the full directed flux of a specified current is covariant.

A plausible *relational* candidate uses a causal diamond D defined by two timelike-separated physical events, their comoving geodesic axis in Minkowski space, and the positive entrance/exit energy of a specified current. Use q_D=l_P^4 E_enter/[E_P Vol_4(D)]. Coordinates can be changed without changing this scalar when all data transform together. Changing the diamond or observer changes q_D. In curved spacetime an extension of u and a choice of energy accounting are additional inputs. If the bound applies to operationally recognized events rather than every geometric subdiamond, the event-size rule itself is additional physics.

## Two exact counterexamples

1. **Null radiation and boosts.** For T^{ab}=rho k^a k^b with k=(1,1,0,0), the mixed tensor is nonzero and nilpotent: its square and all eigenvalues vanish, as do the trace and T_ab T^ab. With u=(cosh y,sinh y,0,0), measured density is rho exp(-2y); there is no timelike rest frame of a single beam. Every nonzero beam would violate any finite ceiling on density imposed in every observer frame, without changing its intrinsic dynamics. A relational detector criterion does not have this contradiction, but a preferred cosmic coordinate frame would fail the stated relativity requirement. Ellis-type algebraic stress eigenvalues do not recover null flux. Similarly, a vacuum plane gravitational wave can have nonzero tidal components and vanishing polynomial curvature invariants [X10]. Timelike tidal contractions or direction-dependent observables can detect it; they require additional data.
2. **Arbitrary diamonds.** In Minkowski space use a constant plane beam with density rho in the diamond frame, tip-to-tip time T, and ball radius r(t)=min(t,T-t). Four-volume is pi T^4/24. On the growing half, the outward normal motion outruns the normal beam speed except along a set of zero area, so all boundary crossings there enter. Angular integration gives entrance flux rho*4 pi r²; the directional beam term integrates to zero. Total E_enter=rho*pi T³/6, and the same energy exits. Net transfer is zero, while E_enter/Vol_4=4 rho/T, unbounded for T->0. This test-field example works with arbitrarily weak, smooth local radiation. Backreaction cannot cure its small-diamond scaling by claiming collapse, since enclosed energy is O(T³) and compactness O(T²). A universal maximum throughput evaluated over arbitrary subdiamonds would reject ordinary smooth transmission. A minimum admissible resolution or a covariant event definition could evade this test and needs independent motivation.

Stored local rest energy can be large in a time-independent configuration while the net flux or source conversion remains zero. For transition-specific bookkeeping use a defined subsystem (e.g. changes in matter composition or detector energy). A separately nonconserved split into interacting subsystems permits exchange currents, but the split is interaction dependent and is not specified by total T_ab alone.

## Candidate inventory

| Functional | Invariant status | Main obstacle | Classification |
|---|---|---|---|
| T_uu or local normal flux bounds | Scalar with a physical observer/surface | All-observer universal reading fails for boosts; a relational version needs detector data | C,D or H (all-observer) |
| E_enter/Vol_4 for all diamonds | Covariant for specified observer/diamond | Arbitrarily small diamond counterexample | H |
| Event-defined causal-region transfer density | Relational scalar with specified support, energy operator and frame | Soft energy, enlarged duration, and multiparticle channels permit evasion | C,D |
| Traces/eigenvalues of T and its products | Scalar | Miss null stress, classify a state rather than a process | B for diagnostic; H as universal flux diagnostic |
| Horizon curvature or local K ceiling | Scalar once the location/region is fixed | Curvature can be large with zero flux, vanish for waves, or change only field equations/geometry | C,G unless a separate dynamics is specified |
| Local action density or total S/hbar | Action integral invariant for specified region and boundary terms | Lagrangian densities differ by total derivatives; boundary conventions, phase interference, and soft operations prevent universal per-transition interpretation | B as scale; C for any new operator restriction |
| Compactness, localization and causal connectivity | Relational and geometric, rigorous in some symmetric settings | Trapping depends on expansions and geometry. Operational impossibility of localization is not necessarily a ban on the physical scattering state | A/B in scope, G outside |
| Number of distinguishable state changes per proper time | Worldline/system dependent | Only applies to a defined quantum system and distinguishability criterion | B,E in scope |
| Invariant-sector rule for an interaction | Covariant if the projector is physical and invariant under the symmetries | Need an independent symmetry or a new interaction rule and a proof that all radiation operators preserve the sector | C,F at the level of a viable toy model |

A=established, B=deduced under stated assumptions, C=unverified postulate, D=transfer bound, E=rate bound, F=exact exclusion, G=approximation breakdown, H=inconsistent or falsified as claimed.
