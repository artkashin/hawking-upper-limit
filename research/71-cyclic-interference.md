# Phase 26 · Exact cancellation during a fragmentation and return cycle

**Model answer.** Yes. Two degenerate fragmentation paths can have nonzero amplitudes into a common radiation continuum while the combination populated by internal dynamics remains completely decoupled. Two distinct localized energy eigenstates inside the radiation band then support a cycle. The construction survives a class of symmetry-preserving perturbations. It does not repair symmetry breaking, and a transition **between** the protected levels can still radiate when more channels are included.

[Two-graviton tests](72-graviton-interference.md) · [Code](../models/cyclic_interference.py) · [Run](../experiments/cyclic_interference.py) · [Checks](../results/phase26/checks.json) · [Tests](../tests/test_cyclic_interference.py)

![Four checks of cancellation and leakage](../results/phase26/interference.png)

The three calculations in the figure are separate. The top panels use a Hamiltonian with a propagating lead. The lower left uses a Markov reservoir. The lower right integrates free transverse gravitational modes with two alternative source positions. No rate is inferred for an actual black hole.

## What must cancel?

Fix the initial state, including all preparation phases. Add amplitudes only for alternatives reaching the same final state. Sum probabilities over orthogonal outcomes. Write the amplitude vector for each internal alternative a as F_a(f), where f includes the daughter, all outgoing energies, directions, polarizations and any unobserved record. A normalized combination c has squared outgoing norm

    R(c) = ∫ |Σ_a F_a(f)c_a|² dμ(f) = c† K c,    K_ab = ⟨F_a,F_b⟩.

R is zero exactly when the amplitude vanishes almost everywhere on every included channel, including discrete atoms. For two nonzero paths this requires proportional vectors, with the appropriate relative complex coefficient. A null at one angle or an average signed field of zero is insufficient. New orthogonal exits add positive semidefinite terms, so their kernels must intersect. Use infrared-inclusive resolutions for gravity, and include massive fragments separately for the stronger claim of complete localization. The tests below use specified reduced models.

There is also a time requirement. For a finite local Hamiltonian H with linear coupling W to initially empty exterior sites, the largest local subspace that never excites any of them is

    D = intersection of ker(W H^n) for n = 0,...,dim(H)−1.

The necessity follows by differentiating W exp(−iHt)c at zero. Cayley–Hamilton gives sufficiency. With exit-only Markov jumps use their stacked rows for W. This test concerns strict decoupling. More general dressed bound states can include a localized field tail and zero far flux without satisfying it in a bare local basis. A single stationary state has constant expectation values. Oscillation of a time-independent fragmentation projector requires coherence between two different energies and a nonzero off-diagonal matrix element of that projector. This extends the single embedded state in [Phase 19](57-open-recurrence.md).

## Exact example in open space

Let C stand for one compact configuration, P₁ and P₂ for two orthogonal internal arrangements of the same two constituents, D=(P₁−P₂)/√2 and B=(P₁+P₂)/√2. D is the dark combination, B the bright one. Specify the measured two-component projector as |D⟩⟨D|+|B⟩⟨B|. These labels and this observable are model inputs. In the C,D,B basis, with the common energy 3 subtracted, use

    H = [[d/2, g, 0], [g, −d/2, ε], [0, ε, b]],     W = (0,0,v).

The exterior is the semi-infinite chain with site energy 0 and hopping −1, with W coupling to site 1. Its unshifted band is [1,5]. The numerical example uses g=0.35, b=0.12, v=0.55 and d=0 unless varied. All quantities use hopping units and ℏ=1. In the P basis the populated paths have opposite internal couplings ±g/√2 to C and identical couplings v/√2 to the lead. Relative signs matter. Merely relabeling the paths cannot produce protection.

At ε=0, C and D span an invariant subspace. Exchange P₁↔P₂ with C odd and the lead even is a sufficient symmetry. The two energies 3±√(d²+4g²)/2 are embedded for the parameters tested. Since W annihilates both, all exterior amplitudes remain identically zero at every time. For initial C,

    Ω = √(d²+4g²),   P_two(t) = (4g²/Ω²) sin²(Ωt/2),    T = 2π/Ω.

At d=0 the system reaches the two-component state with probability one and returns at T=π/g≈8.976. The full state returns up to a global phase. Changing the common detuning to d=0.7 lowers the maximum conversion to 1/2 without opening the channel. The [contrast table](../results/phase26/contrast.csv) separates recurrence from complete conversion.

This symmetry requires every accessible final sector in the lead to be even. In particular a pair of distinguishable arrangements left behind as orthogonal daughters cannot be silently identified as one exit. The two alternatives here are internal configurations, not an actual classical event horizon bifurcation.

## Three different stability tests

**Changing the preparation.** A state supported in the invariant subspace stays there. With initial amplitude 0.1 in B, the asymptotic lead probability is 0.01 and the remaining 0.99 stays protected. Unitary dynamics keeps distances between full states constant. After conditioning on survival, a dark component can dominate, but escaping energy is not thereby recovered. This is a family of neutral orbits, not an attracting limit cycle.

**Changing the Hamiltonian.** The exchange-breaking perturbation ε mixes D and B and corresponds to half the difference of the two diagonal path energies. The determinant of the three rows W, WH, WH² is exactly −v³gε². For ε≠0 and gv≠0 there is no nonzero invariant local dark vector, even though WC=WD=0 instantaneously. Adding an independent row (0,h,0) with h≠0 has the same effect at ε=0 because C is coupled to D.

Here even a dressed eigenstate cannot rescue the split case. For |z|≤2 the homogeneous lead recurrence has no nonzero square-summable tail, including the edges. Outside the band the surface Green function w solves w=1/(z−w) with |w|≤1. A pole would require z to be an eigenvalue of H+v²w|B⟩⟨B|. For d=0 and |ε|≤0.1, the norm is bounded by 0.674<2 using convexity and the endpoint norms. This excludes outside atoms in this range. The finite-site resolvent is rational in z and the square root with no real poles for nonzero splitting. The continuous local spectral density is integrable, so local amplitudes vanish at late times. For ε=0 only the bright component disperses.

**Changing observation time.** On the outgoing sheet w(z)=(z−i√(4−z²))/2 near the band center. At d=0 solve

    (z²−g²)[z−b−v² w(z)]−ε² z = 0.

The two poles near e=±g obey −2 Im z = −ε² Im[1/(e−b−v²w(e))]+O(ε⁴). The [21-point scan](../results/phase26/resonance.csv) gives leading coefficients 1.134 and 2.481. Reducing the mismatch tenfold increases the corresponding resonance times by roughly 100. Pole lifetimes describe intermediate behavior. They do not replace the spectral proof or predict exact exponential decay forever. At fixed small nonzero ε the eventual local survival here is zero, while setting ε to zero first gives one for initial C.

For [finite-time checks](../results/phase26/lead.csv) the chain lengths 192 and 384 agree in population within 6×10⁻¹⁵ through 8 periods. At ε=0.01 about 1.29% of the probability is in the lead at 8T. This is neither an energy fraction nor a claim that every finite-radius crossing is irreversible.

## Noise, independent channels and delayed emissions

[Markov control](../results/phase26/survival.csv). Use loss matrix A=diag(0,h,γ), γ=0.6, and a random phase flip U that interchanges B and D while fixing C. Evolve the unnormalized local density by

    ρ̇ = −i[H,ρ] − {A,ρ}/2 + κ(UρU†−ρ),      Ṗ_escape=Tr(Aρ).

The flip exchanges bright and dark with rate κ. It is an imposed noise source. The direct rate h denotes a distinct exit from D. P_escape is integrated as a separate variable. Raw roundoff in the table is retained. The exactly protected preparation stays dark by the invariant-subspace argument.

| Independent change | Escape after 1 T | After 100 T | After 1000 T |
|---|---:|---:|---:|
| None | 0 | 0 | 0 |
| ε=0.01 | 0.1495% | 12.75% | 71.38% |
| κ=0.001 | 0.3995% | 36.08% | 98.87% |
| h=0.0001 | 0.04487% | 4.389% | 36.16% |

The rates are illustrative and differ between rows. Pure dephasing inside the protected doublet would have another effect. For resonant conversion and an energy-basis coherence factor exp(−ζt), P_two=(1−exp(−ζt)cos(2gt))/2. Population need never escape even though full rhythmic return disappears. Preserving localization alone is weaker than preserving a coherent cycle.

[Delayed alternatives](../results/phase26/delay.csv). Two equal bursts with relative delay τ and a freely adjustable phase have minimum normalized residual 1−|⟨exp(iωτ)⟩|. For a gamma-distributed frequency of mean ω₀ and shape k this is 1−[1+(ω₀τ/k)²]^(−k/2). At k=8 and ω₀τ=2π the residual is 0.854. Even a perfectly phased central frequency cannot cancel a continuous bandwidth in this two-burst model. This does not exclude cancellation on discrete spectral lines. It also does not describe reabsorption of an outgoing packet before it reaches infinity.

## Relation to existing results

- [Friedrich and Wintgen](https://doi.org/10.1103/PhysRevA.32.3231) and [Hsu et al.](https://doi.org/10.1038/natrevmats.2016.48) give the interference and symmetry mechanisms for embedded bound states.
- [Guo et al.](https://arxiv.org/abs/1911.13028) exhibit persistent oscillations with localized field participation in a delayed waveguide. Our exact construction instead has zero lead population.
- [Lidar, Chuang and Whaley](https://arxiv.org/abs/quant-ph/9807004) describe decoherence-free subspaces. Here exit jumps must vanish on the subspace and the Hamiltonian must preserve it. Noise within the subspace must also preserve the relevant coherence.
