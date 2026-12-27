# Phase 27 · What can a quantum exterior learn about an internal cycle?

**Result.** Spherical symmetry by itself is insufficient. A spherically reduced vacuum theory omits the external tensor modes needed to test the claim. In a rotationally invariant source coupled to those modes, the two states of a cycle can have identical mass distributions and identical quadrupole response through three insertions, yet a four-graviton transition can carry energy away. The model is a counterexample to an inference from symmetry. It has no event horizon.

[Four-graviton calculation](74-four-graviton.md) · [Code](../models/quantum_birkhoff.py) · [Experiment](../experiments/quantum_birkhoff.py) · [Checks](../results/phase27/checks.json) · [Verification](../results/phase27/verification.txt)

## 1. Four different requirements

| Question | Appropriate test | What passing it leaves open |
|---|---|---|
| Is the classical vacuum metric the same? | Equal Schwarzschild mass on a common spherical vacuum domain | Quantum correlations, boundary response and changes to the field equations |
| Does any energy escape spontaneously? | Inclusive positive-energy asymptotic outcomes with no incident radiation, after possible returns | Elastic probes can still distinguish states |
| Can an observer distinguish two specified preparations? | Equality of their restrictions to all allowed exterior observables including histories | Other superpositions might be distinguishable |
| Is the entire internal subspace invisible? | For every allowed exterior effect A pulled back to preparation time, P A P = c(A) P | Common state-independent radiation can still carry energy |

P projects onto the candidate subspace. The last equivalence follows by polarization of expectation values. It includes off-diagonal elements. Equality of diagonal matrix elements in one basis is insufficient. In the presence of probes, include their possible inputs, reference systems and output correlations when specifying the effects. One can state the test on physical observables without assuming an exact spatial tensor factorization of gravitational Hilbert space. Compare [complementary channels](https://arxiv.org/abs/0711.3438) and [perturbative gravitational splitting](https://arxiv.org/abs/1903.06160). Asymptotic dressing can change what a given set of measurements reveals. Neither paper proves a protected neutral black-hole cycle.

For the original stability hypothesis require zero spontaneous loss separately, including radiation, massive fragments and all lower localized daughters with outgoing excitations. A stationary external signal identical for two states need not be zero. Conversely, observing different deflections of an incident photon does not show spontaneous decay.

## 2. Scope of Birkhoff's theorem

In four-dimensional vacuum general relativity with zero cosmological constant, spherical symmetry gives a locally Schwarzschild geometry. In the exterior static domain this identifies the metric for fixed mass. It is a statement on a vacuum region, independent of the interior radial history. See [Birkhoff's theorem, §1](https://arxiv.org/abs/1304.3253). A pulse of outgoing stress in that region violates the vacuum hypothesis. Demanding vacuum throughout the experiment would already exclude part of what is to be tested.

In [Kuchař's spherically reduced Schwarzschild quantization](https://doi.org/10.1103/PhysRevD.50.3961) the wave function depends on the mass, with a conjugate variable related to boundary times. [Cavaglià, de Alfaro and Filippov](https://arxiv.org/abs/hep-th/9704164) obtain a quantum Birkhoff statement in a pure two-dimensional dilaton model. Reducing the field content before quantization removes propagating four-dimensional tensor multipoles. It cannot determine the amplitudes of those removed modes.

In a four-dimensional quantum theory the condition of total J=0 still allows intermediate J=2 and products of outgoing spin-2 modes coupled to total zero. One-point tensor expectation values can vanish when products of the tensors are nonzero. Even the bare source operator can obey P Q_A P=0 but P Q_A Q_B P≠0, due to intermediate states outside P. See [the explicit response hierarchy](74-four-graviton.md).

## 3. An independent weak-field test with a physical probe

We reproduce the shape of the leading exterior light-bending correction in [Calmet and Sebastianutti, Eqs. (3.6)–(3.8), (4.4)–(4.5) and (4.20)](https://doi.org/10.1140/epjc/s10052-026-15691-3). Consider two static spherical stars of radius R and mass M with densities proportional to (1−r²/R²)^λ inside R, normalized to the same M. Use λ=4,8 for smooth surfaces. Let C=2GM/R in units c=1 and b>R be the impact parameter. Keeping the indicated term at first order in small compactness gives

    δφ = 2CR/b + 128π β̄ R ℓ_P² C b⁻³ F_λ(b/R) + higher orders,
    F_λ(y) = ₂F₁(1,2;5/2+λ;y⁻²).

Here β̄ is the nonlocal coefficient in the paper. We divide out the common coefficient. The result is a dimensionless shape comparison conditional on that term being present. It does not estimate an absolute measurable angle. Nonlocal terms in the effective equations can source an exterior correction despite vanishing local matter density. The classical vacuum theorem is unaffected.

As an independent integral check, the β̄ part of the linear metric changes g_tt. Differentiate its radial function along the unperturbed ray and integrate the transverse gradient. With y=b/R the shape becomes

    (3/2) ∫₀^{π/2} cos³θ ₂F₁(1,5/2;5/2+λ;cos²θ/y²) dθ.

Termwise integration multiplies the nth coefficient by (2)_n/(5/2)_n, giving the same hypergeometric function. This checks the β̄ term alone. The code does not derive the effective action or recompute all the metric terms.

| b/R | F₄ | F₈ | (F₄−F₈)/(b/R)³ |
|---:|---:|---:|---:|
| 2 | 1.085660 | 1.050999 | 0.004333 |
| 5 | 1.012508 | 1.007700 | 0.00003847 |
| 10 | 1.003089 | 1.001910 | 0.000001180 |

The [11-ray calculation](../results/phase27/lensing.csv) agrees to within 5×10⁻¹⁵ in shape. The leading difference falls as b⁻⁵ since the constant terms agree. The fitted slope on the four farthest rays is −5.00066. This is a perturbative static stellar result. It gives no prescription for information crossing an event horizon, nor for the geometry of an object near the Planck mass.

## 4. A constraint from the clock

Assume an asymptotically flat isolated system whose physical time translations at infinity are generated by the ADM Hamiltonian H. See [Hawking and Horowitz on the boundary Hamiltonian](https://arxiv.org/abs/gr-qc/9501014). Suppose the full candidate sector P is invariant under that evolution and the exterior can measure the exact spectral projections of H. If every state in P must look identical for those measurements, the restriction of each spectral projection to P must be scalar. Invariance under the whole unitary group makes these restrictions projections, hence each is zero or identity. The spectral measure has one energy. Equivalently in the finite doublet H|P=E I. Every time-independent observable has constant one-time statistics in asymptotic time. Thus full subspace invisibility including precise total energy is incompatible with a nontrivial autonomous cycle in that time under the stated assumptions.

Two qualifications matter.

- For the two particular phases C=(|+⟩+|−⟩)/√2 and D=(|+⟩−|−⟩)/√2, the entire distribution of H is the same. Their span contains the distinguishable levels |+⟩ and |−⟩. The argument about a whole subspace does not prove that ADM energy distinguishes C from D.
- Evolution relative to an internal clock can give nonconstant conditional probabilities at fixed total energy. Take clock and system levels separated by Δ and a joint state (|+,0⟩±|−,1⟩)/√2, with system energies Δ,0 and clock energies 0,Δ. Projection on (|0⟩+exp(−iθ)|1⟩)/√2 gives a conditional compact probability (1±cos θ)/2. The [clock control](../results/phase27/clock.csv) gives a constant unconditional compact probability 1/2. This is a two-level illustration of [Page and Wootters](https://doi.org/10.1103/PhysRevD.27.2885). It only addresses the energy obstruction. It supplies neither an isolated clock inside a black hole nor a mechanism closing radiation channels.

## 5. Identical counts can conceal a readable phase

Consider one energy-conserving readout model for the four-graviton channel in the next report. Denote by |F⟩ a normalized resolved four-particle packet of total release energy in a fixed-energy idealization. A finite packet width requires a matched energy spread. In the reduced channel use

    |+⟩ → √(1−p)|+,vac⟩ + √p |−,F⟩,
    |−⟩ → |−,vac⟩.

Here p is the conditional probability of decay given the upper level, an input independent of the width units in the other calculation. For C and D the packet probability is p/2 in both cases. In the basis (vac,F) their exterior density matrices have diagonal entries (1−p/2,p/2) and off-diagonal entries ±v√p/2. Visibility v accounts for phase averaging or extra records. Thus the trace distance is v√p and the optimal equal-prior decision probability is (1+v√p)/2 by diagonalizing their difference. Number measurements alone give success 1/2. With p=0.01 and full visibility the optimal value is 0.55. A phase-sensitive measurement spanning different energies needs a time or phase reference. If that is unavailable, the off-diagonal witness disappears. Both states can still lose energy. See [readout sweep](../results/phase27/readout.csv).

## Decision for the original hypothesis

Neither a common exterior metric nor any finite list of matching response functions certifies complete protection over unrestricted models. A stronger physical principle could still constrain the allowed responses. The next discriminating input would be a matched calculation of the connected four-tidal transition response of the same two candidate configurations, with energy carried by the clock accounted for, all lower states included and a precise choice of asymptotic observables. The results here imply no critical mass and make no claim of actual black-hole fission.
