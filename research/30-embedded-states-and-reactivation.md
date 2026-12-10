# Phase 12 · Embedded states, protected branches and excitation

## The all-channel eigenstate criterion

Let the localized block be $\mathbb C^n$ with Hermitian $H_d$, and let
the continuum block be the direct sum of multiplication operators on
bands $j$. On each band use a row map $V_j(E):\mathbb C^n\to\mathbb C$
(or one row per degeneracy). Assume square-integrable entries so the
off-diagonal block is bounded. An eigenstate at real $\lambda$, with
nonzero discrete component $q$, must satisfy

    f_j(E) = V_j(E) q / (λ-E)  (almost everywhere),
    [H_d + Σ(λ)] q = λ q,
    Σ(z) = Σ_j ∫ V_j(E)† V_j(E)/(z-E) dE.

For an embedded eigenstate the real equation means the action on the
particular vector $q$ after removing the singularity in each
$f_j$, rather than a freely assumed real self-energy. The necessary
test is $f_j\in L^2$ for every $j$; in the regular model this and
the action equation suffice for a genuine eigenvector in the operator
domain, because $E f_j=\lambda f_j-V_j q$ is then square integrable.
For continuous $V_j$ at an open energy $\lambda$, normalizability
implies $V_j(\lambda)q=0$. Vanishing at one point alone is not
sufficient. For example, a local power
$V_j(E)q\asymp |E-\lambda|^\alpha$ needs $\alpha>1/2$ for the
continuum norm, and still needs the real discrete equation. A smooth
first-order zero passes the local norm test. A threshold state requires
the analogous one-sided integral. For an exact normalized eigenvector
unitary evolution leaves it stationary up to phase.

For real open-band energies the absorptive self-energy is the
negative semidefinite matrix
\(\operatorname{Im}\Sigma(E+i0)=-\pi\sum_{j\ {\rm open}}
V_j(E)^\dagger V_j(E)\). Therefore its quadratic form can vanish only
if each open row annihilates the same $q$. Amplitudes into a common
final sector can cancel before squaring. Orthogonal final sectors
contribute a sum of nonnegative terms. A Fano zero in one scattering
amplitude or a finite resonance lifetime is a different observation.
[N3–N7](../REFERENCES.md#phase-12-dressed-states)

## C, D and E · Symmetry, tuning and multiple continua

**Model C.** Start in symmetric and antisymmetric localized combinations
$|b\rangle$ and $|d\rangle$. A symmetry exchanging two localized
sites makes the tracked continuum and its kernel even. The even bright
row is $(v(E),0)$ and the localized Hamiltonian is diagonal in these
coordinates. For $E_d>0=\mu$, $(|d\rangle,0)$ is a normalizable
embedded eigenstate. The coupling $v$ can be nonzero, and hence the
model contains both a propagating sector and an interacting localized
state. Adjusting $E_b,E_d$ while preserving the even row and diagonal
localized block leaves the dark state exact, for every $E_d>0$. The
model's physical assumption is that *all included* radiation modes
have even parity. Another parity-allowed final sector changes the test.

**Model D.** Take a gapless band and one bare level with the engineered
node $v(E)=g(E-E_*)e^{-E/2}$, $E_*>0$ in unit energy scale.
At $\lambda=E_*$ the continuum component per unit discrete
coefficient is $-g e^{-E/2}$, which is normalizable and nonzero.
The continuum contribution to the discrete equation is
$g^2(E_*-1)$, so choose
$E_0=(1-g^2)E_*+g^2$. The norm factor $1+g^2$ gives
$Z=1/(1+g^2)$. Lean verifies the removable-node equation,
continuum norm and discrete integral. This is a true tuned embedded
eigenstate in the analytic model, with finite continuous admixture.

Perturbing the form factor to $[g(E-E_*)+\eta]e^{-E/2}$ moves the
possible node to $E_*-\eta/g$ when it remains in the open band.
At fixed $E_0$ the discrete equation no longer holds for generic
nonzero $\eta$ and $g^2\ne1$. There is no embedded eigenstate of
this type after that perturbation. An engineered on-shell zero by
itself has thus failed the stability criterion. The special
$g^2=1$ cancellation in this family illustrates again that an
isolated-value statement needs a nondegeneracy assumption.

An independent mixing control starts in Model C and adds real
bright–dark mixing $\epsilon$. For any nonzero $\epsilon$, the
only vector killed by the original bright row is dark, and that
vector is no longer an eigenvector of $H_d$. For distinct
nondegenerate levels and a regular bright response at $E_d$, the
continued dark pole satisfies

    z - E_d - ε²/[z-E_b-Σ_b(z)] = 0.

Write $E_d-E_b-\Sigma_b(E_d+i0)=A+iB$, where $B=\pi J_b(E_d)>0$.
The leading width $-2\operatorname{Im}z$ is
$2\epsilon^2 B/(A^2+B^2)$, positive for nonzero small $\epsilon$.
The numerical complex poles reproduce quadratic small-mixing scaling.
This approximation does not determine the ultimate time tail.

**Model E.** Add a second independent row $(0,w(E))$ with nonzero
on-shell coupling. The common on-shell kernel is then trivial when
both rows are open. Adding a channel that is still even, so its
row has zero dark component at every energy, preserves the exact
dark state. A closed second channel with dark coupling can shift
the real energy and modify normalizability without adding on-shell
width below its edge. Such a shift can detune an accidental BIC in
another channel. Adding a new massless channel of the required
quantum numbers removes protection whenever its on-shell amplitude
is nonzero. A massive channel is tested only once open. Multiparticle
and virtual processes require the full Hamiltonian and scattering
spaces. A two-row counterexample is a check on the logical inference
from one channel, rather than a model of all interactions.
[N3–N7](../REFERENCES.md#phase-12-dressed-states)

## F · A continuous protected interval with a genuine endpoint

Build a fixed-sector architecture with an even continuum $[0,\infty)$
and an odd Friedrichs block with edge $\mu>0$, exact parity and
$s>1$ in the odd form factor. There is no coupling from the odd
localized state to the even sector. Vary the bare parameter $E_0$
in the odd block. Its dressed energy in the interval
$0<E\le\mu$ remains an eigenstate in the *full* globally gapless
spectrum. Its physical energies occur for

    I(μ) < E₀ ≤ μ + I(0).

Here $E=\mu-a$, $E_0=E+I(\mu-E)$, with a normalizable
edge eigenstate at the upper equality. Above that bare value the odd
state disappears into its own continuum. In the regular exponential
one-band block, $J>0$ on the open band and there is no embedded
eigenstate there. The bare state has absolutely continuous weight
and its survival amplitude decays. Parity has not been broken.
It still excludes the even band, and the same odd band now has
access. For $0<s\le1$ the comparison gives a strictly sub-edge
stable branch, with no stable edge eigenstate. Its endpoint convention
is physically significant when modeling $M\le M_c$.

The mathematics demonstrates both a continuous protected family and
loss of a localized branch from continuous underlying spectral dynamics.
It does not derive $\mu$, parity, or a dependence of $E_0$ on an
ADM mass. The variable $E_0$ changes the Hamiltonian in this family.
The dressed energies alone are not a sequence of available masses
within one isolated, fixed model unless a separate theory constructs
them as such. In particular, changing $E_0$ by hand is not an
absorption mechanism.

For a real analytic amplitude $f$ defined on a connected parameter
domain, zero on a nonempty open subinterval implies zero throughout
that domain. Lean verifies the implication through Mathlib's
analytic identity theorem. It applies to each fixed meaningful
amplitude analytic across the domain, not to an arbitrary total
rate glued from different on-shell state spaces. A structurally
vanishing row may remain zero for the entire parameter family, and
an accidental nontrivial analytic amplitude has isolated zeros.
A spectral endpoint, change of operator domain, branch point or
loss of the discrete-state continuation violates some premise of
the identity argument across the boundary. Channel opening can
then give zero-to-positive *inclusive support* without any imposed
piecewise coupling. Model F does precisely this by changing which
continuum energies are reachable in the already allowed sector.
In a physical application the analytic domain, conserved labels and
new open channel must be derived.

## G · A nonlinear self-consistent spectral control

Consider a normalized state $(q,f)$ with energy functional
$\mathscr E=\langle\psi,H_F\psi\rangle-\kappa|q|^4/2$, with
$\kappa\ge0$. Stationarity at fixed norm gives an effective
localized entry $\varepsilon-\kappa|q|^2$, where $\varepsilon$
is the bare control in $H_F$. For a bound solution of gap $a$,
$|q|^2=Z(a)$, and the branch equation is

    ε(a)=μ-a+I(a)+κZ(a).
    E_functional = (μ-a)+κ Z(a)²/2.

The term is a variational toy feedback. It represents attractive
self-binding in a chosen localized coordinate, with no solution
of Einstein's equations or guarantee of dynamical stability.
Take $s=1/2$ and the original unit-scale exponential. The small
$a$ behavior gives

    ε(a) - [μ+g²√π] ∼ [2κ/(πg²)-πg²] √a

when the coefficient is nonzero. If $\kappa>\pi^2g^4/2$, the
branch initially increases away from the edge and tends to
$-\infty$ for large gap. Thus an interior maximum and a range
with at least two stationary solutions follow from continuity.
The numerical control reports two distinct gaps at the same
bare parameter, and distinguishes each Lagrange-multiplier spectral
energy from its total energy functional. The shape can change if
feedback is removed or altered. A fold does not establish that one
solution is stable, that decays connect them, or that a gravitational
rest mass equals the bare control. The effect identifies an
operator problem to solve from microscopic matter and geometry.
[Earlier Newtonian self-gravity comparison](27-spectral-geometry-and-models.md)

## H · Excitation while the autonomous Hamiltonian stays fixed

Take a stable eigenvector $|s\rangle$ at energy $E_s>0$, and an
orthogonal regular Friedrichs block with bare excited vector
$|b\rangle$ and an open continuum of a stable daughter $|d\rangle$
and radiation. A daughter level of energy $E_d$ can also be taken
as a decoupled eigenvector in the no-radiation sector. The band edge
for the daughter plus massless radiation at zero total spatial
momentum is $E_d$, including recoil when determining the band
measure. Model H prescribes the spectral density in *total* final
energy. Above the scalar bare crossing the excited block has no
localized eigenvector. The isolated dynamics leave $|s\rangle$
unchanged up to phase and use the same excited block before and
after any drive.

An idealized external pulse with a Hermitian coupling proportional to
$|b\rangle\langle s|+|s\rangle\langle b|$ and pulse area $\theta$
prepares $\cos\theta\,|s\rangle-i\sin\theta\,|b\rangle$.
This expression is exact for an impulsive rotation, with finite-pulse
engineering and energy supplied by an external device in a physical
realization. It changes the energy expectation by
$\sin^2\theta(E_0-E_s)$ in this direct-sum model. It is not spontaneous
motion of the initial eigenstate or a change to the post-drive
Hamiltonian. The probability outside the two localized basis states
after the pulse is
$\sin^2\theta[1-|A_b(t)|^2]$ and tends to $\sin^2\theta$ when
the excited block's bare spectral measure is purely continuous.
The daughter's rest mass may differ from the original $E_s/c^2$.
A broad impulsive preparation is not absorption of a single
energy-sharp photon. The complementary Lean example checks a graph
with spontaneous dynamics held fixed and explicitly checks the
single-photon absorption and recoil energy ledger for its selected
masses.

A physical absorption or merger model would require the drive to
represent actual matrix elements of external fields or two-gravitating
body interactions, all applicable conserved quantities and total
four-momentum to be tracked, and the proposed protected sector to
relate to those physical states. Interacting in an infrared-theory
sector with soft clouds also changes the asymptotic observables.
These toy models place no lower mass bound on a black-hole remnant
and establish no merger rate.
