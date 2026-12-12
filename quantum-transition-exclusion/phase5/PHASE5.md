# Phase 5 · Finite-energy formation and coherent precursor conversion

## Result

A time-independent, energy-conserving scattering model can populate the Phase 3 remnant-pair channel from a finite incoming spherical mode. In the benchmark packet centered at the 20 μg precursor mass, the pair probability is **21.73%** with both paths active and **10.20%** in the direct-only comparison. In a nearby packet the precursor suppresses production instead. The direct and precursor-mediated contributions have the same final state and interfere.

There are two distinct zeros in this problem. A packet supported wholly below the two-remnant threshold produces exactly zero pairs. The open-channel interference zero is an isolated energy in a control with the precursor's separate radiative channel closed. Restoring that channel lifts the zero, and a finite-bandwidth packet gives a positive pair yield even with the radiative channel closed.

An independent general-relativistic shell control shows how an outward-moving massive configuration can return because its conserved energy is below its rest mass. This is a gravitational escape condition. The model does not calculate the probability for an evaporating black hole to prepare the shell, the localized precursor, or the chosen incoming quantum packet.

## 1. One closed quantum model

Phase 3 supplies the remnant mass $m_R=0.35m_{Pl}$, a precursor reference mass $m_B=0.918934222m_{Pl}$ (20 μg), the exact-parity hypothesis, and two leading on-shell partial widths. Phase 4 shows that the precursor mass is deeply suppressed in the controlled large-hole Hawking regime and that an externally driven metric can produce a scaled analog. Phase 5 tests production with a finite incoming energy support and no time-dependent drive. [Phase 3](../phase3/PHASE3.md) · [Phase 4](../phase4/PHASE4.md)

Use natural units $G=c=\hbar=1$ for the Planck reference scales. Work in a fixed center-of-mass frame and the even, $J=0$ sector. The model has two localized scalar configurations, $C$ and $B$, and three asymptotic continuum channels:

| Channel | Role | Threshold in $E_{Pl}$ |
|---|---|---:|
| $I$ | Prepared incoming two-quantum spherical mode. The same channel is allowed in the output. | 0 |
| $\chi\chi$ | Distinct even radiative pair. | 0 |
| $RR$ | Pair of identical lightest odd remnants in a rotationally invariant state. | $2m_R=0.70$ |

An outgoing $RR$ state at total energy $E$ has positive-energy, back-to-back momenta with magnitude $\sqrt{(E/2)^2-m_R^2}$. The pair carries all of $E$. Even parity forbids a single odd remnant accompanied solely by even radiation. Creating an $RR$ pair is consistent with the exact stability of an isolated lightest odd $R$. The radial-mode calculation leaves out higher partial waves, extra multi-particle channels and a positive-mass residual black hole. Its $I$ channel is not a calculated black-hole in-state. The shell control in §4 includes a residual mass and supplies a separate energy ledger. [Relativistic thresholds](REFERENCES.md#kinematics-and-continuum-scattering)

Take a self-adjoint Friedrichs-type Hamiltonian on $\mathbb C^2\oplus L^2([0,\infty))\oplus L^2([0,\infty))\oplus L^2([2m_R,\infty))$. The free continua multiply by the total invariant energy. The discrete matrix contains the bare $C$ and $B$ levels and real mixing $\lambda$. The real channel coupling matrix $K(E)$ has columns along the $C$ direction for the entrance, along the $B$ direction for the independent radiation, and along both for the pair. The Hamiltonian form factor is $K(E)/\sqrt{2\pi}$. Its square integrability makes the coupling a bounded finite-rank perturbation of the free self-adjoint operator.

The squared shape is
$$
q_0^2(E)=\frac{E}{m_B}\exp[-(E-m_B)^2/\Lambda^2],
\qquad
q_R^2(E)=q_0^2(E)\frac{\sqrt{1-4m_R^2/E^2}}{\sqrt{1-4m_R^2/m_B^2}}
\quad(E>2m_R).
$$
The pair shape is exactly zero otherwise. The Gaussian cutoff is a specified model form factor. The shape for energies away from the reference point is not inferred from Phase 3 or from gravity. The reference $C$ energy is $0.924E_{Pl}$, $\lambda=0.002E_{Pl}$, and $\Lambda=0.16E_{Pl}$. The reference widths from $C$ into $I$ and $RR$ are $0.006E_{Pl}$ and $0.0006E_{Pl}$. The $B$ reference widths to $RR$ and $\chi\chi$ match the Phase 3 values $1.79532\times10^{-4}E_{Pl}$ and $1.55876\times10^{-4}E_{Pl}$. Dispersive diagonal counterterms match the nominal $C,B$ references one diagonal entry at a time. Mixing shifts the observed line shapes. The $B$ mass parameter therefore is a reference for the resonance, not a second freely escaping particle counted in addition to the pair.

The resolvent and on-shell scattering matrix are
$$
\Sigma(z)=\int\frac{K(E')K(E')^{T}}{2\pi(z-E')}\,dE',
\qquad
D(E)=EI-H_d-\operatorname{Re}\Sigma(E+i0)+\frac{i}{2}K(E)K(E)^T,
$$
$$
G(E)=D(E)^{-1},
\qquad S(E)=I-iK(E)^T G(E)K(E).
$$
These equations include the dispersive shift and energy-dependent decay widths from the **same** form factors. Solving on the physical scattering subspace excludes an uncoupled level at its exact eigenenergy. Below threshold the pair column vanishes. The identity on that unused output coordinate is a bookkeeping convention and the physical matrix is restricted to open channels. From $D-D^\dagger=iKK^T$ one obtains $G-G^\dagger=-iG^\dagger KK^T G$, which gives $S^\dagger S=I$. The maximum sampled unitarity error in the reported controls is $1.11\times10^{-15}$. A Schur-complement check gives positive minimum eigenvalue for $H_d+\Sigma(0^-)$ in all three benchmarks, at least $0.91825E_{Pl}$. Positivity of this finite matrix and the nonnegative continuum suffice to exclude negative total energy by completing the continuum quadratic form. [Friedrichs and interference references](REFERENCES.md#kinematics-and-continuum-scattering)

## 2. Interference and finite incoming packets

The incoming $I$ couples only to $C$. Writing the components of its pair amplitude in the stipulated $C,B$ operator basis yields
$$
S_{RR,I}=-iK_{C,I}\left(K_{C,RR}G_{CC}+K_{B,RR}G_{BC}\right).
$$
Only the squared sum is the observed probability. Individual path squares and their interference term depend on the chosen operator basis. The direct-only comparison removes $B$'s couplings and the bare mixing while preserving the original $C$ sector. Setting only $\lambda=0$ still permits continuum-mediated mixing because the two configurations share the $RR$ continuum. In that control the squared $B$-path term at $m_B$ is still $0.03105$. In the full calculation at that energy, the path squares are $0.00529$ and $0.21796$, and the interference term is $-0.00567$. The enhancement relative to a Hamiltonian with $B$ decoupled is therefore compatible with weak destructive interference in the full Hamiltonian.

There is an exact analytical distinction between the two kinds of zeros. The numerator determining the pair amplitude, apart from $-iK_{C,I}$, is
$$
N_R(E)=K_{C,RR}D_{BB}-K_{B,RR}D_{CB},
\qquad
\operatorname{Im} N_R=\frac{K_{C,RR}K_{B,\chi\chi}^{2}}{2}.
$$
The common pair term cancels from the imaginary part. If the independent $\chi\chi$ channel is closed by removing its coupling, the associated dispersive term also vanishes and the real shared pair term cancels. In that control the root is
$$
E_{\rm zero}=H_{d,BB}-\lambda\sqrt{\gamma_{B,RR}/\gamma_{C,RR}}.
$$
It is inside the open pair continuum at $0.917861948369E_{Pl}$ in the benchmark. The predicted exact point zero is represented by about $1.8\times10^{-28}$ in the floating-point output. Opening $B\to\chi\chi$ gives a positive imaginary numerator part for every energy on the open pair continuum where both couplings are positive. At the reference dip energy, that part is $1.90407\times10^{-6}$ in the chosen units and the full probability is about $1.12\times10^{-3}$. The radiation carries energy within the same unitary scattering process. It is not a sink outside the model.

For each finite incoming packet the normalized energy density is $w(E)=2\sin^2[\pi(E-a)/(b-a)]/(b-a)$ on $[a,b]$, with compact energy support and no imposed compact spatial or timing support. Each outgoing channel uses $\int w(E)|S_{fI}(E)|^2\,dE$. Orthogonal energies are summed probabilistically. Competing amplitudes at each energy remain coherent. The outgoing total energy distribution is identical to the incoming one when summed over channels. A pure isolated interference zero covers zero measure in the packet, whereas a below-threshold interval excludes pair production throughout its energy support.

| Incoming packet | Full pair yield probability | Direct only | Independent B radiation closed |
|---|---:|---:|---:|
| $0.640$–$0.690$ | 0 | 0 | 0 |
| $0.696$–$0.705$ | $6.30\times10^{-8}$ | $6.36\times10^{-8}$ | $6.30\times10^{-8}$ |
| Width $5\times10^{-5}$ centered at the dip | $1.137\times10^{-3}$ | 0.07663 | $1.714\times10^{-5}$ |
| Width 0.001 centered at $m_B$ | 0.21734 | 0.10196 | 0.24904 |
| 0.922–0.925 near the $C$ resonance | 0.39425 | 0.31827 | 0.39709 |
| 0.916–0.925 spanning the two lines | 0.22412 | 0.17369 | 0.23412 |

The broad and narrow packet results are checked by quadrature refinement with cuts at support boundaries and near the dressed levels. The vertical scale for the dip probabilities in the [figure](plots/finite-energy-endpoint.png) is logarithmic. In the closed-radiation case a smooth amplitude with a simple zero gives packet probability proportional to the squared bandwidth at small bandwidth. For the chosen profile the energy variance is $(b-a)^2(1/12-1/(2\pi^2))$. Doubling a sufficiently small width gave approximately four times the pair probability. At the packet centered on $m_B$, the mean outgoing remnant count per prepared source is $2P(RR)\simeq0.435$. The conditional mean individual remnant momentum is $0.297668m_{Pl}c$. These are yield and recoil **per modeled incoming packet**, without a black-hole capture probability or population abundance. Changing the form-factor cutoff from 0.10 to $0.24E_{Pl}$ with the same on-shell widths and reference levels gave central-packet probabilities from 0.21465 to 0.22089 over the tested cutoffs. The exact numerical values remain properties of the chosen couplings, energy band and cutoff family.

## 3. Scattering delay and the power hypothesis

The entrance Wigner–Smith delay in the stipulated channel convention is $-i(S^\dagger dS/dE)_{II}$. It measures an energy derivative of the full scattering matrix relative to the chosen channel phases. The full model's entrance delay is about $1551t_{Pl}$ at the reference dip and $1221t_{Pl}$ at the reference $B$ energy. These are derivatives checked by changing the finite-difference step. They do not measure a required duration of the elementary energy transfer. In particular changing a common free out-time reference changes reported phase delays without changing probabilities. A sharply resolved energy packet also needs a correspondingly broad preparation in time. That is a packet effect, with no invariant rule assigning the delay to one path or converting it into a power bound. [Time-delay references](REFERENCES.md#kinematics-and-continuum-scattering)

The model gives exact closure from phase-space support and a special amplitude zero from coherence. A cap on required power would have to distinguish an open channel by an independently specified resource and predict a zero beyond these mechanisms. This calculation supplies no such cap. It also shows why observing a small yield near a resonance does not establish a finite forbidden mass range.

## 4. Gravitational energy ledger for a massive spherical shell

To test the separate question of escape in actual spherical GR, take a timelike dust shell of rest mass $m_s>0$, with Schwarzschild mass $M_-$ inside and $M_+$ outside. Choose the ordinary positive square-root branches outside both horizons, and denote the shell radius by $r$. The Israel junction condition is
$$
\sqrt{\dot r^2+1-2M_-/r}
-\sqrt{\dot r^2+1-2M_+/r}=\frac{m_s}{r},
$$
where the derivative is in shell proper time. The conserved energy of the shell as measured by the mass difference is then
$$
\mathcal E = M_+-M_-
=m_s\sqrt{\dot r^2+1-2M_-/r}-\frac{m_s^2}{2r}.
$$
The last term is the shell's binding term. As $r\to\infty$ the condition for unbounded motion is $\mathcal E\ge m_s$, with zero asymptotic speed at equality. A shell may initially move outward with $\mathcal E<m_s$ and turn at finite radius. Its positive turning radius satisfies
$$
(1-e^2)r_t^2-(\mathcal E+2M_-)r_t-\frac{m_s^2}{4}=0,\qquad
e=\mathcal E/m_s<1,
$$
provided it lies on the stated exterior branch. The analysis is a classical dust-shell control. The dimensionless result can be obtained at arbitrarily large common mass and radius scale in classical GR. It does not identify a Planck-scale shell with the quantum precursor. [Junction-condition references](REFERENCES.md#spherical-gravity)

At the reference masses $m_s=m_B$, $M_-=0.1m_{Pl}$, $M_+=m_B$, and ordinary outward launch from $r=3\ell_{Pl}$, the shell's conserved mass contribution is $0.818934m_{Pl}$. The shell turns at $5.15023\ell_{Pl}$ after $13.2761t_{Pl}$. Increasing the total mass to $m_B+0.1m_{Pl}$ gives marginal escape. On the bound side the turning radius and travel time grow as the deficit shrinks. For $e\uparrow1$, integrating the outgoing radial equation gives travel time asymptotic to $\pi(m_s+2M_-)/(2(1-e^2)^{3/2})$, checked numerically. A long propagation time here comes from the approach to marginal gravitational escape, with no relation to the duration of a microscopic conversion.

This supplies a concrete version of the distinction in Phase 4. Local outward motion does not guarantee escape of a massive object. A positive residual mass prevents the whole on-shell precursor from escaping when the total mass equals exactly its rest mass. Internal conversion or bound transient occupation still needs its own dynamics. The phase threshold $E=2m_R$ in the quantum calculation belongs to the conserved total energy of a different modeled preparation. The GR result and the quantum spectra have no derived matching amplitude between them.

## 5. Scope and reproduction

Phase 5 demonstrates finite-energy overlap, coherent interference and a distinct gravitational escape condition. The remaining physical gap is a matched theory in which the initial state and localized configuration arise from the same gravitational dynamics. The value 20 μg in the examples comes from the Phase 3 benchmark. Our controls do not establish a physical upper mass for stable remnants, a universal power cap, or the formation rate from an actual Hawking endpoint.

From the repository's quantum-transition-exclusion directory, with Python 3.11 or later:

    python3 -m pip install -r phase5/requirements.txt
    python3 -W error -m phase5.experiments
    python3 -W error -m unittest phase5.test_endpoint -v
    python3 -W error -m phase5.plots
    python3 phase5/verify_lean.py

[Numerical record](results.txt) · [Plots](plots/finite-energy-endpoint.png) · [Lean statements](Phase5.lean) · [Verification record](verification.txt) · [Sources](REFERENCES.md). Lean checks the finite energy and parity inequalities and the integer identity behind the open-channel cancellation. The continuum, GR and numerical claims have separate derivations and tests.
