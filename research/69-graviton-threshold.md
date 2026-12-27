# Phase 25 · Can every graviton channel close below one mass?

**No such mass follows from the tested restrictions.** In an isolated neutral spin-zero source, a single graviton cannot connect two spin-zero states. A pair can. Exact recoil leaves positive phase space for any positive release below the parent mass. A separate [dynamical calculation](70-bound-pair.md) obtains a strictly positive two-graviton partial width within a specified weak-binding Hamiltonian, even with coherent return of its constituents. The missing input for a microscopic black hole is the spectrum and inclusive exterior coupling of the actual gravitational states. No experiment here simulates fission of an event horizon.

[Code](../models/graviton_threshold.py) · [Run](../experiments/graviton_threshold.py) · [Checks](../results/phase25/checks.json) · [Test record](../results/phase25/verification.txt)

![Bound-pair spectrum, mass scaling and reversible return](../results/phase25/pairs.png)

## Test and domain

Use ℏ=c=1 and the unreduced Planck mass m_P=1/√G. The target is a positive upper edge M_c such that every allowed preparation in the putative stable sector at M ≤ M_c has zero probability to lose energy to escaping gravitons. For a finite release Δ>0, lower the energy resolution and check whether any resolved radiation is possible. A single resolution with positive escaping weight defeats exact protection of that preparation. Infrared dressing means exclusive Fock counts alone need not define an observable. See [Phase 17](49-gravitons-and-relativistic-binding.md).

Two conditions are easily confused. Returning to the **same invariant mass** in an isolated spontaneous event with no other incident energy forbids positive radiation by conservation. Returning to the **same type of object** in a lighter state can radiate. The latter is the nontrivial case. A trapped internal conversion need not emit anything. An escaping massive fragment is a separate failure of localization even without gravitational radiation. This extends [Phase 24](68-external-escape.md).

## One graviton

For an initial spin-zero state at rest the two-body final helicities must have equal projections in their respective flight directions. One graviton has helicity ±2, so the recoiling daughter must have spin at least two. Relative orbital motion cannot repair this mismatch along the decay axis. The result is independent of mass. It applies to definite quantum spin and a single daughter. It does not exclude other particles or internal angular momentum in a multiparticle final state.

A useful conditional threshold follows by imposing the classical Kerr bound on a quantum daughter of spin j. In Planck units, take J=√[j(j+1)] and M_f² ≥ J. Exact two-body recoil gives

    ω = (M²−M_f²)/(2M) ≤ (M²−√[j(j+1)])/(2M).

For j=2 this requires M > 6^(1/4) m_P ≈ 1.565 m_P. The [control](../results/phase25/angular.csv) only tests the proposed extension of Kerr. Using the spin projection j instead changes the number to √2. Neither extrapolation is reliable near this scale. The statement says nothing about a scalar daughter accompanied by two gravitons.

## Two gravitons with exact recoil

Two quadrupoles can couple to J=0. The Clebsch–Gordan coefficients for m and −m are (−1)^(2−m)/√5, symmetric under exchange. For two opposite momenta the scalar helicity amplitude uses equal helicities. This is compatible with Bose symmetry. A single back-to-back configuration has zero phase-space measure, so an amplitude test is needed.

For a **conditional local field theory** take two massive scalar species coupled off diagonally through a product of two linearized Weyl tensors. Absorb normalization into κ and define the helicity-summed squared amplitude as |κ|² s⁴, s=(k₁+k₂)². The same-helicity amplitude scales as a fourth power of the spinor bracket, whose modulus squared is s. This interaction is allowed by rotations and linear gauge symmetry. Universal coupling of gravity does not require the off-diagonal coefficient to be nonzero. This is an example of a channel and is independent of the bound-state model.

With f=1−M_f/M and 0<f<1, the integrated three-body phase space including 1/2! gives

    Γ = |κ|²/(512π³ M³) ∫₀^{(fM)²} ds s⁴ √[((M−M_f)²−s)((M+M_f)²−s)].

The integrand is strictly positive in the interior for κ≠0. At fixed release fraction Γ scales as M⁹. At fixed M and f→0 it scales as f¹¹. These are scalings for a fixed dimensionful κ within its effective theory. [Numerical values](../results/phase25/contact.csv) use unit κ. The massless-daughter limit and an independent Dalitz integral are checked.

Put a lower energy ε on each graviton in the parent rest frame as an explicit control. At fixed s the two energies are (E_pair ± |p_pair| cos θ)/2. The accepted fraction of the isotropic pair angle is the number (E_pair−2ε)/|p_pair| clipped to [0,1]. For f=0.1, the [retained fractions](../results/phase25/cutoff.csv) at ε/Δ=0.45, 0.49 and 0.499 are 0.2563, 0.03435 and 0.000541. At 0.5 the integrated width is exactly zero. Equality gives a measure-zero endpoint for the smooth amplitude.

If every graviton must cost at least b m_P²/M, then two or more cannot fit at M < √(2b/f) m_P for that daughter. To exclude every multiparticle release with f≤1, M < √(2b) m_P suffices under this **added** premise. A one-graviton channel in combination with other particles needs its own test. No such lower energy follows from the ringdown peak. The [4D scattering test](68-external-escape.md) shows strong long-wave attenuation without a classical hard floor.

## Many arbitrarily soft gravitons

For fixed Δ=M−M_f>0 choose even N and a regular polygon of N outgoing directions in a plane. Each energy Δ/N is positive, total spatial momentum vanishes and the daughter can stay at rest. N can exceed Δ divided by any desired individual energy ceiling. With a strict ceiling there is room for small deformations allowing daughter recoil. Pairwise spin singlets can be combined to a scalar. A symmetric example at each even N is a local scalar transition times (C²)^(N/2), with C the linearized Weyl tensor. In an all-equal helicity component the symmetrized products of fourth powers of spinor brackets do not cancel on a plane chosen so the two-component spinors are real. Non-collinear pairs contribute. Existence of allowed tensors does not establish a sequence of nonzero microscopic couplings.

[Momentum checks](../results/phase25/multiplicity.csv) cover 11 multiplicities up to 1024. The construction extends to arbitrary finite even N. The numerical tests above N=2 cover kinematics only. An arbitrarily soft **pair** alone cannot carry a fixed nonzero mass gap. One needs a smaller gap or more quanta. No infinite soft cloud is assumed to carry finite energy. Nor does a universal soft theorem manufacture a missing hard transition.

## Comparison with a charged black hole

[Brown et al., JHEP 01 (2026) 109, §3.5](https://doi.org/10.1007/JHEP01%282026%29109) give an instructive example in a different regime. The variable E is excess energy above extremality at fixed large charge. Their spin-zero single spin-2 channel closes at small E, while they estimate pair radiation via virtual states. The charged background mixes gravitational and electromagnetic perturbations.

We reproduce only the low-energy outer integrals in Eqs. (3.76)–(3.79), with smooth intermediate sums treated as constant and common normalizations stripped off. At fixed breaking scale,

    I_p(E) = ∫₀ᴱ dx √x (E−x) ∫₀^{E−x} dω [ω(E−x−ω)]^p
           = B(p+1,p+1) B(3/2,2p+3) E^(2p+7/2).

The [quadrature](../results/phase25/charged.csv) yields slopes 19/2 and 27/2 for p=3 and 5. Their difference is 4. With the printed powers of the breaking scale in Eqs. (3.77) and (3.79), the ratio scales as (E/E_break)^4. Eq. (3.80) prints power 5 in the [published PDF](https://inspirehep.net/files/e8d6d105c4c63cd71049a640cab98dd5#page=42). This is an internal discrepancy between the displayed formulas. The calculation does not settle any omitted dependence in the full matrix elements. Both exponents describe relative suppression. The shape ratio column is not an absolute flux ratio. No extension from a charged near-extremal throat to a neutral Planckian hole is justified.

## Sources and decision

- [Helicity selection rules](https://doi.org/10.1103/PhysRevD.103.096013) and [Kerr extremality](https://arxiv.org/abs/0809.4266) supply separate inputs. Only the latter control invokes a classical black-hole spin bound.
- [PDG kinematics, §49](https://pdg.lbl.gov/2025/reviews/rpp2024-rev-kinematics.pdf) supplies the invariant phase-space convention. [Scalar couplings to quadratic curvature](https://arxiv.org/abs/2112.12774) motivate the two-graviton tensor. The two-species transition is our conditional choice.
- [Analyticity and thresholds in Phase 14](37-transition-analyticity-and-thresholds.md) spells out why a connected analytic continuation across an endpoint cannot be assumed.

To establish a true protected interval, determine the localized daughter spectrum and the exterior transition matrix elements in the same microscopic theory. A positive contribution from any open set of final states would suffice to disprove exact protection there. A vanishing one-graviton amplitude, a closed classical cycle and a small integrated luminosity are all weaker tests.
