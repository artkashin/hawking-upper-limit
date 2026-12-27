# Phase 25 · Two tidal insertions and internal return

[Main assessment](69-graviton-threshold.md) · [Calculation](../models/graviton_threshold.py) · [Checks](../tests/test_graviton_threshold.py)

**Purpose.** Can a pair transition arise without inserting a two-graviton decay width by hand? In the following Hamiltonian the answer is yes. A virtual quadrupole excitation connects two singlet states even though no real intermediate state is energetically accessible. This tests a proposed mechanism of exclusion. The constituents have no horizons and the emitted waves propagate to infinity in a free radiation field.

## 1. Binding and coupling

Take two nonrelativistic spinless masses M/2, reduced mass μ=M/4, attractive Newtonian potential −α/r with α=GM²/4, and ℏ=c=1. The Bohr radius a=1/(μα) and energy E₀=μα²=G²M⁵/64 obey μa²=1/E₀. M denotes the sum of constituent rest masses, not the invariant energy of the bound state. The [61-point sweep](../results/phase25/bound.csv) spans 0.0001 to 0.5 Planck masses. At the upper end α=1/16, ΔE a=(3/8)α≈0.0234, and ΔE/M≈0.000366. Lowering the mass makes the object more diffuse. This is not a family of shrinking Schwarzschild holes.

Keep just the linear tidal interaction H_int=−Q_ij E_ij/2 with Q_ij=μ(r_i r_j−δ_ij r²/3) and E the electric part of the linear Weyl tensor. See [Goldberger and Ross](https://arxiv.org/abs/0912.4254), [Ross](https://arxiv.org/abs/1202.4750) and the [atomic graviton calculation](https://doi.org/10.1088/0264-9381/23/20/006). The two-insertion calculation here is specific to this model. It neglects center-of-mass recoil at leading nonrelativistic order, nonlinear gravity, further local two-field couplings, self-energy shifts, other decay channels and exterior trapping. It does not claim matching to a full quantum-gravity amplitude.

Choose the initial relative 2s state and final 1s state. Energies in units E₀ are −1/8 and −1/2, so Δ=3/8. A single rank-two tensor has zero matrix element between them. The 2s state has no lower d level. The lowest virtual d state is at −1/18, separated by 5/72, so the two-insertion transition is free of cascade poles.

## 2. Radial response and absolute convention

Let r now denote separation in Bohr radii. Use reduced radial functions normalized in dr. Define

    H₂ = −(1/2) d²/dr² + 3/r² − 1/r
    a₁ = r²u₁s = 2 r³ exp(−r)
    b₂ = r²u₂s = r³(2−r) exp(−r/2)/(2√2)
    R(z) = ⟨a₁ | (H₂+1/8+z)⁻¹ | b₂⟩
    B(x) = R(x) + R(Δ−x),       0≤x≤Δ.

The two time orderings add before taking an absolute square. The overall common sign drops out. With unit-norm transverse traceless polarizations and metric perturbation √(32πG)h, one vertex contributes √(32πG) ω² Q_ij e_ij/4. The polarization sum averaged over directions is 2/5 times the identity P on symmetric trace-free tensors (rank 5, two polarizations). The measure d³k/[2ω(2π)³] then gives G ω⁵ P dω/(5π) per squared vertex. The angular average of two trace-free unit-direction dyads between s states is (2/15)P. Contraction of the two projectors gives trace 5. Including the golden-rule 2π and identical-particle 1/2! gives

    Γ₂ = G² E₀⁵ C
    C = [4/(1125π)] ∫₀^Δ dx [x(Δ−x)]⁵ |B(x)|².

Here each quadrupole provides 1/E₀ and each intermediate denominator contributes another inverse energy in the amplitude. The remaining energy factors yield E₀⁵. This normalization applies to the specified leading Hamiltonian only.

## 3. Why the answer is strictly positive in this model

It is insufficient to obtain a tiny nonzero number on a finite grid. Two exact endpoint solutions obey regularity at zero and decay at infinity.

    (H₂+1/2)⁻¹ a₁ = (r³+2r⁴/3) exp(−r)
    (H₂+1/8)⁻¹ b₂ = −(16r³+8r⁴/3+2r⁵/3) exp(−r/2)/(2√2).

Applying the differential operators and integrating polynomial moments gives B(0)=−2375680√2/2187. Zero energy itself has zero phase-space weight. The nonzero endpoint response controls a positive interval. For z≥0 the spectral distance gives

    |R′(z)| ≤ ||a₁|| ||b₂||/(5/72)² = √[(45/2)·2880]/(5/72)² = L.

For a common nonnegative downward shift σ of the two s levels use B_σ(x)=R(x+σ)+R(Δ−x+σ). On 0≤x≤w≤Δ/2 the triangle inequality gives |B_σ(x)| ≥ |B(0)|−2L(σ+w). If both s levels have two-body probability p, multiply the amplitude by p. Integrating just the two endpoint intervals yields

    C ≥ [8/(1125π)] p² max(0, |B(0)|−2L(σ+w))² (Δ−w)⁵ w⁶/6.

For the pure bound pair, σ=0, p=1, w=0.01 gives C>5.64×10⁻¹³. This loose positive bound suffices. For the mixed lower states below, w=0.003 gives a positive bound at each sampled nonzero coupling. This is an analytical argument in the truncated model with symbolic checks of the endpoint identities. It is not a formal proof about gravitational remnants.

## 4. Independent numerical checks

At k=√(1/4+2z) use the functions S_n=(2kr)³ exp(−kr) L_n^5(2kr) √[n!/(n+5)!]. They are orthonormal in dr/r and obey

    (H₂+k²/2) S_n = [k(n+3)−1] S_n/r.

Thus R(z) is the sum of the two dr overlaps with S_n divided termwise by k(n+3)−1. This basis represents the resolvent, including virtual continuum contributions. Using only physical bound-state poles would omit part of it. Gauss–Laguerre quadrature computes polynomial overlaps and Gauss–Legendre integrates the frequency. An independent tridiagonal boundary problem uses centered differences and zero values at 0 and R_max.

| Calculation | C or relative change |
|---|---:|
| 48 Sturmians, 64 frequency nodes | 4.43532638934 × 10⁻⁶ |
| Grid step 0.025, R_max=80 | 4.43532162481 × 10⁻⁶ |
| Grid step 0.0125, R_max=80 | 4.43532519824 × 10⁻⁶ |
| Grid Richardson extrapolation at R_max=120 vs basis | 9.75 × 10⁻¹² relative or less |

See [convergence](../results/phase25/convergence.csv), [spectrum](../results/phase25/spectrum.csv) and [checks](../results/phase25/checks.json). The power Γ₂ ∝ M²⁵ follows analytically for these equal masses at fixed dimensionless parameters. The scan verifies its implementation. It is not an empirically measured evaporation law. Every positive mass in this model has positive width, however small. In particular halving M reduces the width by 33,554,432.

## 5. Fragmentation and return as an explicit internal model

For each of 2s and 1s, add one spin-zero compact configuration and a Hermitian conversion term. In units E₀, in the compact and two-body basis use

    H_n = e_n I + [[−d, g], [g, 0]],    D=√(d²+4g²),   d=0.004.

Only the two-body component has the specified quadrupole. With radiation disabled an initially compact state has two-body probability 4g² sin²(Dt/2)/D² and returns exactly after 2π/D in dimensionless time. This is coherent mixing, not classical splitting of a horizon. The coupling, detuning and absence of a direct tidal term on the compact state are hypotheses. The outgoing partial width is calculated rather than set as an input.

The lower and upper levels have downward shifts σ_±=(d±D)/2 respectively, and two-body probabilities p=(1−d/D)/2 and 1−p. For each excited level i and lower-manifold level j use Δ_ij=Δ+σ_j−σ_i, replace x by x+σ_i in the first resolvent and use Δ_ij−x+σ_i in the second. Multiply the squared amplitude by p_i p_j. All intermediate d levels stay above the initial states in these runs.

For g=0.001 the closed cycle reaches 20% pair probability. At g=0.004 it reaches 80%. The lower-to-lower coefficient is positive in [all eight nonzero mixing controls](../results/phase25/mixing.csv). At g=0 the compact state has no coupling by construction. At the reference g=0.001 the matrix of partial coefficients, lower then upper in both manifolds, is

| Initial and final | Lower 1s | Upper 1s |
|---|---:|---:|
| Lower 2s | 1.18974 × 10⁻⁸ | 1.90351 × 10⁻⁷ |
| Upper 2s | 2.48829 × 10⁻⁷ | 3.98797 × 10⁻⁶ |

For a further **weak-coupling secular control**, retain only these four irreversible transitions. Let γ_i be the row sums times G²E₀⁵. The final levels are orthogonal. Starting compact, the probability of at least one pair emission in this restricted Markov evolution is

    1−S(t) = (1−p)[1−exp(−γ_lower t)] + p[1−exp(−γ_upper t)].

Here t is physical time. At each integer return period t=2πN/(DE₀), the two surviving eigenstate amplitudes have equal oscillatory phases but generally different attenuation. The [return table](../results/phase25/return.csv) also gives the residual internal pair probability conditioned on survival, using those attenuated amplitudes. At M=0.1 m_P and g=0.001 the first-period leakage proxy is 3.48×10⁻³¹. Halving M suppresses small per-period leakage by 2²⁰ because the period scales as M⁻⁵. Rare probabilities use expm1. Values printed as 1 at late times are rounded. The secular law is an approximation, especially at very short or very long times. It does not model exact revivals, emission followed by reabsorption, or the causal boundary of a black hole.

**What transfers.** A rotationally invariant initial and final state can radiate via a time-ordered quadrupole correlation even when its mean quadrupole vanishes. The observable that would settle the black-hole question is the transition response matched to asymptotic radiation, including any direct terms, constraints and possible cancellations. Replacing it by the mean spherical profile loses precisely this test.
