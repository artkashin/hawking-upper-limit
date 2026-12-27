# Phase 26 · Does the cycle remain dark to two gravitons?

[Exact cyclic model](71-cyclic-interference.md) · [Phase 25 radial calculation](70-bound-pair.md) · [Numerical results](../results/phase26/)

**Main obstruction.** Symmetry under interchange of fragmentation paths can eliminate every transition to even daughters and still allow the upper oscillation level to decay to the lower one. Both levels in the protected doublet are odd under this interchange. If the gravitational field is even under that internal operation, emitting an even radiation state while leaving an odd daughter conserves the symmetry. This is a question about the whole final state.

## 1. A direct test inside the doublet

Use the C,D block of report 71. Its eigenstates are |+⟩ and |−⟩ at separation Ω=√(d²+4g²). In that subspace let P_D=|D⟩⟨D| be the fragmentation projector. The maximum fragmentation probability starting in C is A=4g²/Ω². Diagonalization gives

    |⟨−|P_D|+⟩|² = g²/Ω² = A/4.

Thus on resonance the matrix element has magnitude 1/2, even though no amplitude reaches the original lead. Any independent radiation operator diagonal in C,D with responses f_C and f_D has transition strength (A/4)|f_D−f_C|². If the corresponding spectral density is positive at the gap, the leading decay rate is positive. Equality of responses must hold mode by mode for this probe at nonzero contrast. The observation does not require that gravity measures this projector. That coupling needs an independent derivation.

A scalar to scalar single-graviton decay would violate angular momentum conservation. To test a permitted exit, couple C and D to separate virtual spin-2 multiplets above the upper level. Let h_C,h_D>0 be their offsets, with reduced quadrupole matrix elements q_C Q₀ and q_D Q₀. Take only the two linear tidal insertions of [Phase 25](70-bound-pair.md), the same angular normalization, no cross vertices, equal center position and no exterior barrier. The two orderings for each path give

    f_a(x) = |q_a|² [1/(h_a+x)+1/(h_a+Ω−x)],    0<x<Ω,
    Γ_pair/(G_N² Q₀⁴) = [4/(1125π)] (A/4) ∫₀^Ω [x(Ω−x)]⁵ |f_D(x)−f_C(x)|² dx.

The minus sign comes from orthogonality of the two eigenstates. A sign reversal of a single vertex is squared away. For nonzero vertices the functions can agree throughout the open interval only if their negative poles coincide and their residues agree. Therefore h_C=h_D and |q_C|=|q_D| are necessary and sufficient for this amplitude to vanish at nonzero g. Both vertices zero is the trivial alternative. This is an exact statement about the specified second-order amplitude. Higher orders, direct curvature terms and other daughters are not included.

For g=0.35, d=0 and h_C=|q_C|=1, the [normalized widths](../results/phase26/doublet.csv) are in powers of the hopping energy, with that energy set to one.

| Change to the D path | Γ_pair/(G_N² Q₀⁴) |
|---|---:|
| Identical virtual levels and vertices | 0 analytically |
| h_D=1.001, q_D=1 | 2.506 × 10⁻¹⁵ |
| h_D=1, q_D=1.001 | 1.792 × 10⁻¹⁴ |
| h_D=1, q_D=1.01 | 1.809 × 10⁻¹² |

These changes preserve the original internal exchange parity. That parity alone cannot equate the C and D polarizabilities. The listed rate is for the upper level. In an isolated doublet with this one additional exit a jump leaves the lower level, which is stationary. One should not infer repeated equal losses after every jump. Even a single such jump violates exact protection and can destroy the cycle.

## 2. When can two alternative paths cancel over an entire spectrum?

Reuse the bound-state radial resolvent R of Phase 25. For common energy release Δ=3/8 and common final state, take the dimensionless response of one path to be

    F_σ(x)=√(4/(1125π)) [x(Δ−x)]^(5/2) [R(x+σ)+R(Δ−x+σ)].

Here σ shifts the virtual d levels uniformly relative to the common initial and final levels. It is an input to a sensitivity test. In the numerical integration the columns include square roots of the quadrature weights. The smallest singular value squared of the two-column amplitude matrix gives the lowest rate obtainable with any fixed normalized complex coefficients. This is already a favorable optimization. The actual Hamiltonian must maintain that combination for cancellation to persist.

**Independence argument.** Strip the common positive phase-space factor on the interior. R(z) has a pole at z=−5/72 from the lowest d state. Its residue is nonzero. The reduced radial 3d function is proportional to r³ exp(−r/3). The 1s overlap is positive, while the 2s overlap is proportional to ∫ r⁶(2−r) exp(−5r/6) dr, which is nonzero because the mean r under the r⁶ weight is 42/5. For a finite set of distinct nonnegative shifts the smallest shift has the nearest negative pole. All other terms are regular there. Analytic continuation from the physical interval to that first pole forces its coefficient to vanish in any identically zero sum. Repeat after removing it. Coincident shifts can be grouped first. This excludes cancellation by constant coefficients among distinct shifts in this family. It does not cover arbitrary frequency-dependent couplings.

[Optimized residuals](../results/phase26/virtual.csv) relative to the first path alone are 1.93×10⁻¹³ at shift 10⁻⁶, 1.89×10⁻⁷ at 0.001 and 1.59×10⁻⁵ at 0.01. The 64- and 96-node integrations use the Coulomb Sturmian basis. A separate radial grid with step 0.025 checks the small singular values. At identical shifts the columns coincide algebraically. The code returns the known zero for identical nonzero arrays rather than interpreting SVD roundoff as leakage.

## 3. Positions, records and phase

Assume two identical localized emission regions separated by L, the same residual source state, and free plane waves with negligible recoil. Only a translation phase exp[i(k₁+k₂)·L] differs. This is a spatial resolution test in the source frame, not a derivation of the separation of actual fragments. Source translations that leave distinct recoils or environments require an additional overlap. The full Phase 25 radial shape sets the share y=x/Δ and the total released energy is ΔE. Write z=L ΔE/(ℏc).

Choose the first wave along the third axis and rotate the second by an angle whose cosine is u. For the scalar contraction of two transverse traceless tensors the summed squared overlap of the two unit polarization bases is

    W(u)=[(1+u²)/2]²+u²=(1+6u²+u⁴)/4.

The two terms are the squared plus and cross contractions in aligned bases. Tests reconstruct this from explicit tensors. Averaging the overall orientation of the pair at fixed relative angle gives sinc of the total momentum times separation. The normalized antisymmetric state has width relative to one path

    η(z)=⟨1−sinc(z√[(2y−1)²+2y(1−y)(1+u)])⟩.

The expectation uses normalized W(u) and the Phase 25 spectrum. At any positive separation the integrand is positive except at exactly opposite equal-energy momenta, a set of zero measure. More generally the two phase functions are not proportional, so even retuning a constant phase cannot remove the whole continuum. For small z,

    η(z)=z² ⟨y²+(1−y)²⟩/6 + O(z⁴) ≈ 0.0908913 z².

[Spatial scan](../results/phase26/spatial.csv) uses 60 points, 64×96 nodes and a 96×160 check. For z=0.01 the residual is about 9.09×10⁻⁶. A series for 1−sinc avoids loss of precision near zero. Distinct internal arrangements can still have identical exterior amplitudes if the simple translation model does not apply.

With a real residual-record overlap r between 0 and 1 and a constant relative phase φ, the normalized fixed dark combination has width 1−r cos φ. Phase retuning can reduce it only to 1−r. Orthogonal records give one full single-path width even without an actual measurement. See [record scan](../results/phase26/records.csv). [Danielson, Satishchandran and Wald](https://arxiv.org/abs/2205.06279) give a separate example of information about superposed bodies entering a horizon. Their decoherence rate is not used here.

## 4. Decision for the neutral black-hole hypothesis

1. **What works.** A multidimensional invariant space can cancel all included exits and support nonstationary internal observables. A sufficient condition for robust isolation is a symmetry or exact operator identity forcing all loss maps to vanish there, preserving the subspace and preventing the environment from distinguishing its logical states. This must extend to final daughters inside the symmetry sector. For a dressed model the analogous requirement is a localized spectral subspace with no outgoing asymptotic component.
2. **What breaks.** Conversion and return alone do not equate outgoing spectra. A full cycle can be invisible in one channel and radiate in another. In the diagonal-response test, a large conversion contrast increases sensitivity to differences between configurations. The appearance of a pair amplitude with positive phase-space support already defeats exact protection in that model.
3. **What remains open.** No such symmetry or microscopic response was derived for a neutral black hole. No sharp mass scale follows from equal links. An isolated tuned equality at one mass is insufficient for a stable mass interval. A decisive test needs a gravitational calculation of the transition polarizability between two accessible localized levels, including direct two-field vertices, intermediate states, exterior transmission, quantum dressing and all allowed lower states. A zero there would still require testing other multiplicities and massive exits.

All claims concern the specified channels and approximations. The construction provides no literal division of a classical event horizon, no new theory of quantum gravity and no evidence that a collapse prepares the protected sector.
