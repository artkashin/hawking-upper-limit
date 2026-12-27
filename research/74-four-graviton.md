# Phase 27 · A hidden two-point response and a visible four-graviton channel

[Exterior criteria](73-quantum-birkhoff.md) · [Phase 26 doublet](72-graviton-interference.md) · [Implementation](../models/quantum_birkhoff.py) · [Tests](../tests/test_quantum_birkhoff.py)

**Scope.** This is a finite quantum source with a rotationally invariant interaction with free linearized gravitons in 3+1 dimensions. The vertices are specified, not derived from a microscopic horizon. The calculation resolves the difference between equality of lower-order response and exact isolation. Units use ℏ=c=1.

![Four virtual insertions, width scaling and phase readout](../results/phase27/birkhoff.png)

## 1. Two scalar configurations and all five quadrupole components

In the absence of radiation, let two orthogonal spin-zero states |+⟩ and |−⟩ have energies Δ and 0 after subtracting a common rest energy. Prepare C=(|+⟩+|−⟩)/√2. D=(|+⟩−|−⟩)/√2 represents the two-component configuration. Its probability is sin²(Δt/2). C and D have identical probabilities for every mass measurement. The labels of the configurations are assigned. Their equal energy distributions do not imply sharp mass.

The source contains 13 states. From the upper to lower endpoint the successive multiplets are

| State | Angular momentum | Energy | Multiplicity |
|---|---:|---:|---:|
| + | 0 | Δ | 1 |
| U | 2 | Δ+h | 5 |
| X | 0 | Δ+k | 1 |
| V | 2 | h | 5 |
| − | 0 | 0 | 1 |

Take h>Δ>0 and k>0. All intermediates are above the initial energy. Use real orthonormal symmetric trace-free tensors labelled by A=1,...,5. The dimensionless Hermitian Q_A connects adjacent scalar and tensor multiplets with unit matrix element to tensor component A only. The physical quadrupole is Q₀ Q_A. The interaction −Q₀ Σ_A Q_A E_A/2 is a scalar, with E_A the electric tidal curvature. The tests rotate the full 13-state Hamiltonian and all five tensors. See [Ross on multipole couplings](https://arxiv.org/abs/1202.4750) and the [Phase 25 conventions](70-bound-pair.md).

For P projecting onto the two endpoints, P Q_A P=0. In the interaction picture

    P Q_A(t₂) Q_B(t₁) P = δ_AB exp[−ih(t₂−t₁)] P.

Each endpoint sees the same energy cost h. They have no common one-step intermediate. All odd products vanish between endpoints because each vertex switches between scalar and tensor. At equal times P Q_A⁴ P has diagonal entries 2 and off-diagonal entries 1 for any fixed A. Its expectation is 3 in C and 1 in D. These are source moments, not direct observations at infinity. The next calculation connects a fourth-order element to propagating radiation.

## 2. A positive four-graviton partial width

Use the long-wavelength, fixed-center approximation. All four emitted energies ω_i are positive and sum to Δ. Only the shortest sequence + → U → X → V → − contributes with four vertices. For emission order (i,j,l,m), dropping a common sign, the three inverse virtual denominators multiply to

    1 / [(h+ω_i)(k+ω_i+ω_j)(h−ω_m)].

The last factor follows from h−Δ+ω_i+ω_j+ω_l=h−ω_m. All factors are positive and nonsingular. The first two and last two tensor indices are contracted separately. Sum **amplitudes** over all 24 permutations. For each of the three partitions ij|lm the coefficient is

    A_ij|lm = [1/(h+ω_i)+1/(h+ω_j)] [1/(h−ω_l)+1/(h−ω_m)] /(k+ω_i+ω_j)
              + the same term with ij and lm interchanged.

Each coefficient contains eight terms. The tensor basis consists of the three products of Kronecker deltas. Summing the square over five values per tensor index gives Gram diagonal 25, off-diagonal 5. Thus the squared norm is

    S = 20 Σ_a A_a² + 5 (Σ_a A_a)².

The angular and polarization integral at each external leg, in the unit-norm tensor convention, gives G_N Q₀² ω⁵ dω/(5π) times the identity on the five components. The golden-rule factor and identical-particle divisor give

    Γ₄/(G_N⁴ Q₀⁸) = 2π / [4! (5π)⁴] ∫ δ(Δ−Σω_i) Π_i(ω_i⁵ dω_i) S.

This is a partial rate at leading order for **four real outgoing quanta**. It is not a prediction that there are no other final states. Virtual contractions at higher insertion order can also generate a corrected two-graviton amplitude. The claim that the pair channel vanishes refers specifically to the two-insertion amplitude. Nonlinear gravity, contact vertices, dressing, propagation barriers, horizon boundary conditions and recoil are not part of this model. The fixed-center approximation is motivated for release small relative to a heavy source and wavelengths long compared with its extent. The overall scale of G_N Q₀² is unspecified.

### Strict lower bound independent of quadrature

Set D₀=(5!)⁴/23! and L=2π D₀ Δ²³/[4!(5π)⁴]. Removing S from the integral gives the Dirichlet volume D₀ Δ²³. Each coefficient contains eight terms of the same sign. Bounding the denominators at their endpoints yields

    L × 105 × [8/((h+Δ)(k+Δ)h)]² ≤ Γ₄/(G_N⁴ Q₀⁸)
                                  ≤ L × 105 × [8/(hk(h−Δ))]².

Both bounds are positive for every permitted gap. At fixed h and k the bounds converge in ratio as Δ→0. The width scales as Δ²³ in that limit. This concerns the energy difference between levels, not the total gravitational mass. The spectrum is suppressed at soft endpoints, while an open set of energy partitions has positive weight.

### Numerical checks

For Δ=0.7, h=1.5, k=1.9 the reduced width in the chosen energy units is **2.5771625034 × 10⁻²¹**, bracketed by **8.61726 × 10⁻²²** and **1.22033 × 10⁻²⁰**. The reduced width has dimension energy to the seventeenth power. It is neither a dimensionless probability nor an estimate of a black-hole lifetime.

- [Quadrature](../results/phase27/quadrature.csv) uses independent beta variables with parameters (6,18), (6,12), (6,6) to generate Dirichlet shares. Gauss–Jacobi orders range from 2 to 24. Across four gaps the order-12 relative change from order 24 is below 10⁻¹².
- A separate 24-permutation sum over all 625 tensor components at each of 64 nodes agrees within 10⁻¹⁴ relative. Selected terms are checked directly using intermediate-state resolvents on the full source Hamiltonian.
- [Gap sweep](../results/phase27/widths.csv) tests 58 values. The slope over the ten smallest is 22.9990. The analytical bounds control the sign.

**Stability.** An extra rotationally allowed vertex εQ₀ between U and the lower endpoint restores the pair amplitude at two insertions. The new width is G_N² Q₀⁴ ε² times the integral of [x(Δ−x)]⁵ [1/(h+x)+1/(h+Δ−x)]² with factor (2π/2!)·5/(5π)². Its coefficient is 5.337 × 10⁻⁷ at the reference parameters. For small ε, comparing to the unperturbed four-graviton width gives a crossover |ε|≈6.949 × 10⁻⁸ times G_N Q₀² expressed in the model's energy units (multiply by the fourth power of the energy unit). This is an illustration of sensitivity, not a universal critical coupling. Even without the bridge the four-graviton contribution is positive.

## 3. Why no fixed number of matching responses suffices across this family

For even N=2m take N edges connecting alternating scalar and spin-2 multiplets. The endpoint energies differ by Δ. Give the left and right internal levels, up to but excluding the middle, identical offsets h relative to the respective endpoints. The unique middle level is at Δ+k. Vertices are the same adjacent reduced matrix elements as before.

A word of length less than N cannot connect endpoints. A closed walk of that length cannot reach the middle and return. Every left closed walk therefore has a right partner with identical matrix elements and relative phases at all insertion times. The compressed response is scalar for all such words. At N insertions an off-diagonal walk exists. For a fixed tensor index at equal times its matrix element is 1. For N real gravitons every shortest-path ordering again has denominators of the same sign. With adjacent tensor indices paired, the tensor with all indices equal is nonzero and the angle-integrated norm is positive. This last assertion is for the prescribed linear tidal Hamiltonians and allowed positive releases only.

The [hierarchy scan](../results/phase27/hierarchy.csv) checks N=2,4,...,20 using exact integer span arithmetic. Only N=4 has a numerically integrated four-graviton rate. Each N is a different Hamiltonian. This construction demonstrates the absence of a common finite certificate over these models, not that any particular physical system emits at arbitrarily high orders.

## 4. An all-orders positive control

Split each interaction-picture operator into frequency components using exact integer energy differences in tenths of a model unit. Start with the two columns embedding P and form their common images under successive left multiplication by each component. Breadth-first elimination keeps a basis of this span, using integer row operations and removal of common divisors. Test each candidate's compression before reduction. If the span closes, all longer products stay in it by linearity. There can be at most twice the source dimension independent columns viewed as column pairs. A nonscalar word detects a response difference, which still needs an on-shell calculation to establish emission.

For an exactly factorized source take an internal label and an identical auxiliary spin-zero ground state plus a spin-2 excited multiplet for each label. The Hamiltonian is H_label ⊗ I + I ⊗ H_aux and each tidal operator is I ⊗ Q_aux. The [span closes at six](../results/phase27/checks.json) with no nonscalar compressed product of any length. This is equivalent to identical tidal responses in the chosen algebra, and internal energy cannot feed radiation via these operators. Prepare the auxiliary field sector stationary to avoid common transients. An explicit assumption of identical coupling supplies the result. Perturbing one copy's offsets or permitting a common intermediate can break it.

This protection is limited to the specified tidal probes. Including exact ADM energy makes the whole nondegenerate doublet distinguishable as a subspace, even though its two cycle phases have identical energy probabilities. A genuinely complete criterion must name the physical exterior algebra, resolve the time variable and account for all radiative and massive channels. See [report 73](73-quantum-birkhoff.md).
