# Phase 11 · Spectral geometry, self-binding and exact thresholds

## Geometry, operator domain and radiation

A spectral statement needs a spatial Hilbert space, an operator and its domain
including boundary behavior. In a static, suitably globally hyperbolic setting
one can separate a wave equation as $\partial_t^2\phi+L\phi=0$. The free
scalar operator is related to the spatial Laplace–Beltrami operator, with lapse,
mass and curvature-coupling terms as appropriate. For Maxwell one applies the
constraints and removes pure gauge degrees of freedom before interpreting the
physical mode spectrum. Stationary spacetimes with ergoregions can require a
different energy setup. Without a physical timelike evolution or asymptotic
time, a spatial eigenvalue alone gives no invariant particle frequency.

| Situation | Spectral behavior and interpretation |
|---|---|
| Compact spatial slice or bounded smooth cavity | The elliptic Laplace operator with a standard self-adjoint domain has compact resolvent. Positive eigenvalues are discrete. Neumann and periodic cases can have a constant zero mode, while Dirichlet excludes it. In Maxwell theory harmonic forms and gauge and constraint zero modes require separate treatment. A static zero mode does not carry radiative flux. |
| Noncompact asymptotically flat massless wave problem | Plane-wave generalized modes give a continuum down to zero in the free exterior. Short-range scattering does not remove that continuum. A boundary, asymptotic mass, waveguide cutoff or confining potential can change this conclusion. Noncompactness alone does not force any one spectrum. |
| Bound state | A normalizable eigenfunction in the stated self-adjoint domain. Changing the geometry, domain or potential can move the eigenvalue through a continuum edge. Symmetry can also allow an embedded eigenstate. |
| Resonance and quasinormal mode | An outgoing or outgoing/ingoing boundary condition defines a pole after analytic continuation in typical scattering problems. A complex resonance frequency describes decay or an instability. Discrete resonances are compatible with a real-frequency continuum. |
| Stable trapping and narrow resonances | Geometry can suppress leakage and support very slow decay. A small transmission coefficient, slow wave decay or finite pole width must be distinguished from absence of a mode or exact protection of a subspace. |

Mode existence or a continuum gap is a statement about one operator and
sector. Radiation also needs a source supplying the conserved quantities and
a nonzero coupling. The vacuum cannot radiate simply because modes exist.
A gapped theory admits radiation with adequate energy, and another massless
field can remain open when one field's radiative sector is inaccessible.
[G16–G19, G21 and R3–R4](../REFERENCES.md#phase-11-spacetime-configurations)

## Schwarzschild control

Let $x=r/r_s$, $\tilde t=ct/r_s$, $f=1-1/x$, and
$x_*=x+\log(x-1)$ outside the horizon. For every $M>0$,

    ds²/r_s² = -f d(t̃)² + f⁻¹ dx² + x² dΩ²
    ψ''(x_*) + [ν² - ℓ(ℓ+1) f/x²] ψ = 0,     ν = ω r_s/c,  ℓ ≥ 1.

The second equation describes the fixed-background electromagnetic master
modes. The normalized radial operator, horizon structure and boundary
locations are identical throughout the positive-mass family. The field
equation and the time/length normalization show why there is no intrinsic
classical critical mass or disappearance of exterior Maxwell modes. Restoring
physical units stretches frequencies by $c/r_s$. Holding one dimensional
frequency fixed changes $\nu$, so its transmission can change smoothly
without removing the channel. The curvature at the horizon
$K_H=12/r_s^4$ and dimensionful surface gravity change with the scale.
In ingoing coordinates the future horizon remains a regular null hypersurface
for every $M>0$. The $M\to0$ limit at fixed nonzero $r$ is a different
geometric limit from holding $x$ fixed. No positive critical mass follows.

For fixed $\ell$, the real barrier in $x_*$ is integrable at both ends:
exponential decay toward the horizon and inverse-square decay toward
infinity. At every real $\nu>0$, the scattering solutions with specified
asymptotic waves are constructed by the usual short-range integral
equations. For a solution normalized to pure unit ingoing horizon wave,
conserved Wronskian flux gives
$\lvert A_{\rm in}\rvert^2-\lvert A_{\rm out}\rvert^2=1$ at infinity.
The finite coefficients imply a positive transmission
$\mathcal T=1/\lvert A_{\rm in}\rvert^2$. This is a fixed-background
scattering result. Coupling to a source and the particle-creation amplitude
are distinct calculations. The numerical experiment uses the Phase 4
tortoise-coordinate integration and varies the far extraction radius and
solver tolerance. The known low-frequency dipole transmission scales as a
positive constant times $\nu^4$. The numerical scan complements the
asymptotic argument and neither establishes exact zeros nor extrapolates
an evaporation endpoint.

With $\hbar$, dimensionless ratios such as $r_s/\ell_P=2M/m_P$ and
$\ell_P^4K_H$ can be formed. Classical Schwarzschild and linear Maxwell
already have the form displayed above. A new dimensionless ratio supplies
a place to look for corrections. A breakdown of the semiclassical expansion
does not by itself specify new states or a transition law. A mass, an AdS
length, a boundary length or an interaction coupling can give a new scale.
A scale-invariant theory can have a dimensionless bifurcation in a family
of initial data. Choptuik's massless scalar collapse provides a critical
parameter and classical masses scaling toward zero at threshold in that
setup. An absolute fundamental mass of a neutral, boundary-free,
scale-invariant Schwarzschild theory is a different claim. The
Hawking–Page transition compares thermal saddles with an AdS scale and
boundary ensemble. It does not impose a flat-space decay threshold.
[G15–G17, G22 and R3](../REFERENCES.md#phase-11-spacetime-configurations)

## Six controls and their limitations

### A. A cavity and a bound-state edge

For $L=-d^2/dx^2$ on $0<x<L_0$ with Dirichlet endpoints, solving the
eigenvalue equation gives $\phi_n=\sin(n\pi x/L_0)$,
$\lambda_n=(n\pi/L_0)^2$ for $n=1,2,\ldots$. In wave units $c=1$, the
lowest positive frequency is $\pi/L_0$. Negative eigenvalues and a zero
mode fail these boundary conditions. With Neumann conditions the
constant function is a zero eigenfunction. Removing a wall and going to the
unbounded line with vanishing potential replaces the discrete positive
sequence by continuous $\omega=|k|$, with arbitrarily small positive
frequencies. At positive available frequency $E$, the Dirichlet
comparison changes at $L_0=\pi/E$. An available discrete mode can still
decouple by symmetry. A strictly monochromatic drive in a lossless finite
box resonates only at matching frequencies, so the Lean comparison with an
energy *budget* is a necessary support check, not a resonance calculation.

For a separate smooth variation of the operator domain, take the
self-adjoint Robin Laplacian on $x>0$, $u'(0)=\alpha u(0)$.
A negative normalizable eigenstate $u\propto e^{-\kappa x}$ requires
$\kappa=-\alpha>0$. It has eigenvalue $-\alpha^2$ and exists only for
$\alpha<0$, whereas the continuum $[0,\infty)$ remains. The mode width
diverges on approach to $\alpha=0$. The zero-energy constant solution at
that edge is not normalizable. A change of boundary can take a previously
prepared eigenstate into the continuous spectral subspace, without deleting
the exterior propagating states. This model varies a boundary condition
and is not an isolated compact gravitational body.

### B. Nonlinear self-consistent localization

In Newtonian units $G=\hbar=m_b=1$, the stationary Schrödinger–Poisson model
for a complex field is

    -½∇²ψ + Vψ = εψ,       ∇²V = 4π|ψ|²,
    M = ∫ |ψ|² d³x,       V(∞)=0.

For $\psi_\lambda(r)=\lambda^2\psi(\lambda r)$,
$V_\lambda(r)=\lambda^2 V(\lambda r)$, the equations give
$\varepsilon_\lambda=\lambda^2\varepsilon$ and
$M_\lambda=\lambda M$. This scale family has no positive lower mass in
the equations. The Newtonian, mean-field and continuum limits still
require separate applicability checks. A fixed-mass dilation
$\psi\mapsto\lambda^{3/2}\psi(\lambda r)$ gives energy
$E(\lambda)=\lambda^2 T+\lambda W$, $T>0$, $W<0$. A stationary
constrained ground state therefore obeys $2T+W=0$. Removing the attractive
interaction makes this trial energy approach its infimum under spreading.

For density $M\pi^{-3/2}R^{-3}e^{-r^2/R^2}$, the energy is
$E(R)=3M/(4R^2)-M^2/(\sqrt{2\pi}R)$. For positive coefficients $a,b$,
$a/R^2-b/R+b^2/(4a)=a(1/R-b/(2a))^2$. The minimum at $R=2a/b$
has negative binding energy and is strict within this trial family.
A true Schrödinger–Poisson ground-state existence result uses the
constrained Choquard variational problem. The trial minimum does not by
itself establish existence or stability in the full PDE. At each mass the
width can adjust, so the simple self-binding mechanism does not create an
evaporation threshold. Excitations can eject energy and mass where
kinematically allowed, and interacting fields can introduce additional
channels. The finite-box numerical experiment iterates the lowest radial
eigenfunction and updates its potential from spherical shells. We check the
discrete residual, norm, virial defect and box/grid variation. A converged
numerical solution tests the chosen sector, and cannot alone certify
absolute stability. [G8 and G18](../REFERENCES.md#phase-11-spacetime-configurations)

### C. Conserved labels and protected sectors

Suppose a label $Q$ is unchanged by every legal step. It is constant along
every finite path. Then a radiative sector with a different value of $Q$
cannot be reached. For exact protection in quantum theory, every term in the
full dynamics must preserve a corresponding sector, including the coupling
to any additional fields. Disconnection of a classical graph is insufficient.
An off-diagonal coupling in a two-level quantum model produces nonzero
transition probability across the two states of that graph. A lower-mass
state in the same sector also defeats an exclusion argument based only on
$Q$. Lean checks both examples. A protected sector can be stable across all
masses, so a separate mechanism would have to make protection relevant
specifically below a critical mass. A topological charge need not be a
long-range electromagnetic charge, but the absence of an observed Maxwell
charge does not establish such protection. [G12–G14](../REFERENCES.md#phase-11-spacetime-configurations)

### D. Continuous stability bifurcation

For $\dot a=p a-a^3$ with
$U_p(a)=a^4/4-pa^2/2$, the energy decreases as
$\dot U_p=-(U'_p)^2$. At $p<0$ the origin is a stable minimum, at
$p=0$ it remains attracting with algebraic relaxation, and at $p>0$
it is unstable and the branches $a=\pm\sqrt p$ are strict local minima
with linearization $-2p$. This switch emerges from a smooth vector field.
The exactly stationary origin at $p>0$ does not leave without a perturbation
and the variables contain no radiation sector. A bifurcation of solutions or
sign change of a linear mode does not constitute a decay-amplitude
calculation.

### E. Reachability changes while states remain definable

At every parameter put a source node and an outgoing node in the graph.
Use the kinematic rule in Model F for the directed connection in the
specified channel, and no other spontaneous connection in the minimal
graph. The reachability change is derived from dispersion and the assigned
source resource, even though the two labels still exist at each parameter.
This separates the change in available edge from a change in the set of
labels. A boundary alteration can change the cutoff at fixed drive
frequency, and an external drive can move the source from a closed to an
open frequency at fixed geometry. A multichannel extension with a massless
branch can transmit throughout; stability of the minimally drawn graph
gives no all-channel exclusion theorem.

### F. Exact onset from continuous wave and quantum dynamics

A specified transverse waveguide profile reduces propagation down a
semi-infinite guide to
$(\partial_t^2-\partial_x^2+\mu^2)\phi=0$, with speed units $c=1$.
Here $\mu$ is the transverse eigenfrequency (or a field mass in
frequency units for the corresponding massive scalar problem). A prescribed
harmonic boundary amplitude $A$ at angular frequency $\omega>0$ has an
outgoing wave $A\cos(\omega t-kx)$ with
$k=\sqrt{\omega^2-\mu^2}>0$ above the edge. For $\omega<\mu$ the
bounded solution is evanescent and the time-averaged energy current is
zero. At equality the bounded harmonic solution has $k=0$ and zero
outgoing current. The average of $-\partial_t\phi\,\partial_x\phi$
is $A^2\omega k/2$ on the open side. This flux tends continuously to
zero at the edge, with no switch in the wave equation. Exact zero refers
to a selected branch and monochromatic steady drive. Switching transients,
different polarizations, higher frequencies, leaky boundaries or a
different asymptotic channel can change the outcome.

A complementary isolated quantum model uses a discrete state of bare
energy $E_0$ coupled to one continuum $E\ge\mu$ in a conserved
one-excitation sector. On $\mathbb C\oplus L^2([\mu,\infty))$, use the
diagonal bare energy and multiplication by $E$, and bounded
off-diagonal coupling $v$ with
$\lvert v(E)\rvert^2=g^2\sqrt{E-\mu}\exp[-(E-\mu)]$, $g>0$.
The unit exponential scale fixes energy units. The scalar resolvent is

    G(z) = 1 / [z - E₀ - Σ(z)],
    Σ(z) = ∫ |v(E)|²/(z-E) dE.

Below the band $z-E_0-\Sigma(z)$ is strictly increasing, since its
derivative is $1+\int |v(E)|^2/(z-E)^2\,dE$. It goes from $-\infty$
to $\mu-E_0+g^2\sqrt\pi$, so a unique dressed bound eigenstate exists
if and only if $E_0< E_{0,c}=\mu+g^2\sqrt\pi$.
At equality the formal continuum component has divergent norm. The
integrand in the norm behaves as $(E-\mu)^{-3/2}$. Inside the band
the imaginary part of the denominator is $\pi|v(E)|^2>0$, excluding
a dressed real pole with discrete overlap. A multiplication operator
on the non-atomic band has no eigenstates with zero discrete component.
The bare vector's spectral density on the open band is

    ρ(E) = |v(E)|² / [(E - E₀ - PV Σ(E))² + π² |v(E)|⁴].

Its spectral measure consists of this continuum and the sub-band atom when
present. On the open band the smooth form factor gives the above absolutely
continuous part via the boundary values of the resolvent. At the remaining
band edge a singular weight would have to be an atom, which is absent by the
norm check. At and above the threshold, the survival amplitude of the bare
state is the Fourier transform of an integrable density and tends to zero.
This demonstrates access to a continuum under one smooth Hamiltonian family,
without assuming an exact exponential decay rate. Below threshold the
*dressed eigenstate* is stable for the specified Hamiltonian. A bare source
prepared below threshold also has a continuum component and can emit.
Extra continua and departures from the fixed excitation sector can reopen
the stable state's decay. External detuning or a boundary change can remove
its discrete eigenstate and permit leakage. A photonic band edge provides
a physical setting for related inhibited emission and bound dressed states,
with additional channels and material losses controlled separately.
[G19 and G21](../REFERENCES.md#phase-11-spacetime-configurations)

The numerical Friedrichs example finds the real pole, obtains its residue,
and integrates the continuum density as a check of unit spectral weight.
At the critical parameter the code uses the analytic edge inequality;
a small numerical fitted residue never decides whether the pole exists.
The complete operator calculation is analytic in this report. Lean checks
the related propagating-mode support, exact continuous flux and Robin
boundary root algebra. It does not formalize this resolvent on Hilbert space.
