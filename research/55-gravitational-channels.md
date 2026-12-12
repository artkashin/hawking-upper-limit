# Phase 18 · Is there a gravitational Klein region?

**Assessment for [issue 1](https://github.com/artkashin/hawking-upper-limit/issues/1).** A finite electrostatic voltage closes a specified massive channel exactly [under stationary scattering conditions](54-critical-schwinger.md). Gravity has controlled comparisons. None provides an analogous neutral all-channel exclusion or an upper stable ADM mass. The extrapolation to microscopic isolated configurations is unresolved.

## What supplies the energy?

1. **Static horizonless comparison.** Let $ds^2=-N^2dt^2+h_{ij}dx^idx^j$, $N>0$, with a complete future timelike Killing field normalized at infinity. For a neutral freely propagating massive mode, local dispersion in a static frame gives $\omega=\pm N\sqrt{m^2+|\mathbf p|^2}$. Positive and negative branches with the same conserved Killing energy cannot propagate at opposite ends with opposite signs. Redshift multiplies both signs. A static voltage shifts the center of the two branches. More generally, assume a time-independent positive spatial wave operator, stable self-adjoint boundary conditions, no zero-mode ambiguity and the same ground-state splitting in and out. Evolution preserves the positive-frequency subspace, so $\beta=0$ at any curvature allowed by these assumptions. A curvature-induced unstable mode, rotating ergoregion, excited source with lower levels or changing background invalidates this argument. Vacuum polarization can be nonzero.
2. **Charged comparison [G6].** In a fixed Reissner–Nordström exterior, units $G=c=\hbar=1$, choose $A_t=-Q/r$ with zero potential at infinity. For a charged scalar the horizon frequency is $\omega-qQ/r_+$ and the infinity wave number is $\sqrt{\omega^2-m^2}$. The conserved radial Wronskian gives $k_\infty(1-|R|^2)=(\omega-qQ/r_+)|T|^2$ for unit incidence. Thus the propagating superradiant window is $m<\omega<qQ/r_+$ for aligned charges. This is a genuine sign overlap for bosonic scattering, with extraction from a Coulomb reservoir. At fixed $Q/M$ the potential is independent of $M$. The neutral Schwarzschild case has no such overlap. No vacuum pair rate follows from the window alone.
3. **Horizon states [G5].** In Schwarzschild the static splitting fails across the horizon. The Boulware state has no steady particle flux at infinity but is singular at the horizon. Hartle–Hawking equilibrium has incoming and outgoing populations with zero *net* flux. The Unruh state appropriate to late collapse has no incoming thermal bath and a positive outgoing flux. These share the same exterior curvature in the fixed-background comparison. Global mode propagation and the state matter. The absence of the classical superradiant window leaves semiclassical Hawking production intact.
4. **Tidal and scale tests.** At fixed $r/(GM)$, $\sqrt{K}=\sqrt{48}GM/r^3$ scales as $(GM)^{-2}$. Relative acceleration across proper size $\ell$ is of order $GM\ell/r^3$ in a local freely falling frame for $\ell$ much shorter than the curvature radius. A work estimate $mGM\ell^2/r^3$ has no sign-changing Killing offset. Equating it to $m$ leaves that local approximation. A static observer's divergent acceleration is observer-dependent. At the horizon the peeling scale $1/(4GM)$ increases as $M$ decreases. A putative overlap $C/M>m$ opens at *small* mass, the opposite of the desired activation. $CM>m$ has the desired orientation for one massive species, but no universal $C$ is derived. For zero gap both tests remain open at every positive drop. The reservoir constraint $M\ge2m$ can eliminate a heavy pair under simple asymptotically free kinematics, independently of any curvature estimate.

## Reproducing the curvature proposal [G1–G4]

For one massless scalar in Ricci-flat Schwarzschild, the proposed curvature-squared term gives $2\,\mathrm{Im}\,W/\hbar$ per $dt\,dr$ equal to $(GM)^2/(30r^4)$ after angular integration. Integrating from $2GM$ gives $1/(720GM)$. The paper then imports the bosonic mean-to-exponent ratio $12/\pi^2$ from the massless constant-field series, counts both members and assumes isotropy in a static local frame. With $x=r/(GM)$ the escape fraction is

$$
f_{\rm esc}=\frac{1+(x-3)\sqrt{(x+6)/x^3}}2.
$$

This follows by choosing the appropriate sign on each side of the photon sphere in $1-\cos^2\alpha=27(1-2/x)/x^2$. The numerical integral of $2(12/\pi^2)f_{\rm esc}/(30x^4)$ gives $0.00122645689$, consistent with $2059/(170100\pi^2)$, with shell maximum at $x=2.46621$. Divide by $GM$ for the proposed number rate. This reproduces the prescription, including its extra hypotheses. It is neither a second independently additive Hawking flux nor a causal stress-tensor calculation. Geometric optics itself requires short wavelengths, questionable for typical energies of order $1/(GM)$.

**Published dispute.** Ferreiro, Navarro-Salas and Pla test the proposed use of a local quadratic expression against parallel equal electric and magnetic fields (one invariant zero, another nonzero), purely magnetic backgrounds and conformally invariant propagation. Wondrak and coauthors distinguish a curvature expansion from a proper-time truncation, discuss nonanalytic dependence after resummation, positivity and possible state dependence beyond the leading term. A failed exact comparison need not disprove every perturbative coefficient. Equally, a state-independent local coefficient does not fix a positive outgoing number current. Total derivatives and boundary terms must be treated before interpreting any integrated invariant.

Boasso, Franchino Viñas and Mazzitelli retain nonlocal form factors at quadratic order about flat spacetime. The absorptive cut requires timelike Fourier support $p_0^2-|\mathbf p|^2\ge4m^2$ with appropriate phase space. A stationary localized weak perturbation has zero frequency and no such ordinary cut. This argument cannot exclude nonperturbative supercritical electrostatics or replace a collapse calculation. The subsequent long-pulse FLRW model of van Suijlekom, Wondrak and Falcke derives frequency restrictions in a changing geometry with specified switching. Its late-time frequency parameter is distinct from an isolated object's invariant mass.

### Independent exact mode control [G7]

Use flat spatial slices, $ds^2=a^2(\eta)(-d\eta^2+d\mathbf x^2)$ and $a^2=1+B[1+\tanh(\eta/T)]$. For a conformally coupled 4D scalar $\chi=a\phi$ obeys $\chi''+(k^2+m^2a^2)\chi=0$. This is the same oscillator as in the soluble two-dimensional example, with different field rescaling. With positive-frequency asymptotic in data and $\omega_\pm=\sqrt{k^2+m^2a^2(\pm\infty)}$, hypergeometric matching gives

$$
|\beta|^2=\frac{\sinh^2[\pi T(\omega_+-\omega_-)/2]}{\sinh(\pi T\omega_+)\sinh(\pi T\omega_-)}.
$$

For example substitute $z=(1+\tanh(\eta/T))/2$, factor out $z^{-iT\omega_-/2}(1-z)^{iT\omega_+/2}$ and use hypergeometric parameters $a_h=iT(\omega_+-\omega_-)/2$, $b_h=1+a_h$, $c_h=1-iT\omega_-$. The coefficient of the negative-frequency power at $z=1$ is $\sqrt{\omega_+/\omega_-}\,\Gamma(c_h)\Gamma(a_h+b_h-c_h)/[\Gamma(a_h)\Gamma(b_h)]$. Its modulus gives the formula. Plane-wave matching at $\pm18T$ gives 0.00943963 and 0.00217340 for $k=0.4,1$, $m=B=1,T=0.6$, absolute errors below $10^{-13}$. For $m=0$ or $B=0$ the oscillator frequency is constant and the exact answer vanishes. A nonzero numerical residual of order $10^{-30}$ is immaterial. The massless evolving case has nonzero curvature during switching.

## Channel completeness and validity ledger

| Test | Result | Status and scope |
|---|---|---|
| Massive charged continuum | Empty at or below the static voltage threshold | Exact in the external scattering model. Switching or other final states require separate tests |
| Gapless channel | Any positive voltage admits sufficiently small transverse mass for a massless charged field | Kinematic counterexample. Neutral gravitons have no charge to insert in this formula |
| Continuous lighter objects | For every $M>0$ take $0<e<M/2$, a resting daughter $M-2e$ and two opposite null momenta of energy $e$ | Exact conservation, arbitrarily soft. Requires daughter states. Rotational singlets are possible as in Phase 13 |
| Fragmentation | Two fragments of mass $\mu<M/2$ and momenta $\pm\sqrt{M^2/4-\mu^2}$ along one axis conserve four-momentum | Conditional channel, even with no separate emitted pair |
| Soft gravity and dressing | Include radiation, memory, recoil and soft clouds in total charges. The leading soft factor multiplies an underlying hard amplitude | Perturbative asymptotic result from Phases 13–14. Neither a proof of hard decay nor a universal selection rule |
| Common sector and analytic continuation | If the same sector contains arbitrarily light daughters plus unconstrained radiation, the continuum infimum is zero. A fixed analytic kernel zero on an open interval remains zero on a connected analytic continuation | Conditional. Separate sheets, new support or a failure of analyticity can evade the latter. The stationary QED threshold changes support |
| Proposed remnant | No derived common positive gap, dark subspace or all-history exclusion | Unresolved in quantum gravity. A finite upper stable mass does not follow |

The appropriate new evidence would be a neutral, dressed, single-theory scattering problem with a demonstrated loss of **every** mass-reducing channel over a finite interval. A nonzero amplitude in just one accessible channel would defeat that claim. [Phase 19](56-pair-recollapse.md) tests whether return after production could suffice instead.
