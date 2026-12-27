# Phase 24 · Internal conversion, fragments and gravitational waves

[Mirror results](67-mirror-shutdown.md) · [Wave calculation](../models/micro_waves.py) · [Tables](../results/phase24/)

## What is the daughter-state problem?

For an initially isolated system in its rest frame, define survival by retention of the entire energy in a localized bound sector after all possible returns. Internal evolution can be large. A component having smaller rest mass does not measure loss of the complete system. Energy can reside in relative motion, fields and binding. There are three separate asymptotic questions.

1. Does radiation reach future null infinity? For gravitational radiation the integrated Bondi news squared contributes to mass loss. Include matter flux there too.
2. Do massive fragments escape toward timelike infinity? This can destroy localization even with zero massless radiation. A flux test at null infinity alone misses these fragments.
3. Does one localized system remain after all returns? A finite-radius outward crossing can be followed by an inward crossing. For recoil use four-momentum conservation, not a scalar sum of rest masses.

At the level of scattering states a sharp criterion for one prepared state is zero norm of the projection of the final state onto *all* escape channels. A protected sector requires this for every allowed preparation in it. The existence of lighter daughters means there are candidate final states to examine. It does not imply a nonzero matrix element, an unbound orbit, or radiation. A single daughter plus massless radiation is a different channel from two bound constituents.

The classical event horizon cannot split to the future under the usual predictability hypotheses [Hawking 1972](https://doi.org/10.1007/BF01877517). Multiple marginal surfaces on a slice are not two independent escaping black holes. A signal confined strictly inside a common event horizon cannot reach the exterior. Exterior distortions present during infall or merger can radiate, as [head-on collision calculations](https://arxiv.org/abs/gr-qc/9408041) illustrate. Two black holes interact gravitationally. Their coalescence is not evidence that a single hole can fission. A quantum fragmentation law would have to be supplied separately.

## Test of the logic, not a black-hole rate

For coherent conversion between localized configurations A and B use ℏ=1, g=1 and evolve the no-escape amplitudes by a matrix exponential.

    Ȧ=−igB,   Ḃ=−igA−(γ_r+γ_f)B/2,       A(0)=1, B(0)=0
    dP_r/dt=γ_r |B|²,       dP_f/dt=γ_f |B|².

The Markov exits represent radiation and permanent fragment escape. They are exclusive first exits. Their widths are inputs. A reversible recapture is part of A↔B, not an exit. At zero widths the entire population moves to B at π/2 and returns at π. With γ_r=0.001 and γ_f=0 the illustrative probability of radiative escape is 0.001570 after one unperturbed period and 0.7921 after 1000. Interchanging the widths gives the same survival with no radiation. These are probabilities, not energy fractions. The [table](../results/phase24/conversion.csv) uses small widths, while the plot uses 0.1 for visibility. For any positive total width and nonzero g, both modes decay in this model. An exactly closed cycle requires an independent physical reason for zero coupling or an invariant subspace.

## How long is a wave from a microscopic source?

A spherically symmetric classical source has no gravitational quadrupole wave. For a distorted, approximately stationary Schwarzschild exterior, [Kokkotas and Schmidt, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5253841/) give GMω/c³ ≃ 0.37367−0.08896i for the fundamental quadrupole. At infinity in the source rest frame, with α=0.37367,

    f = α c³/(2πGM),     λ = c/f = (π/α) r_s ≈ 8.4074 r_s,
    ℏω_R/(Mc²) = α (m_P/M)²,      m_P = sqrt(ℏc/G).

This is a damped resonance with a width, not a monochromatic level or a minimum wavelength. It is also distinct from spontaneous Hawking emission. See [primordial merger and evaporation backgrounds](https://arxiv.org/abs/1903.05053). An isolated quantum of this frequency would cost about 1.77e−16 of a kilogram source's rest energy and 1.77e−4 of a milligram source's rest energy. A fixed energy budget E in an individual event cannot pay for a graviton with λ<hc/E. For a single massless quantum recoiling against a daughter of mass M' the precise energy is (M²−M'²)c²/(2M). This bound is source dependent. A mean energy below ℏω allows rare emissions. Angular momentum and matrix elements require separate checks.

The [scale table](../results/phase24/waves.csv) includes formal extrapolations down to one Planck mass only to diagnose failure of the approximation. Neither a minimum gravitational wavelength nor a reliable near-Planck spectrum follows. A short-distance cutoff would be new physics [review](https://arxiv.org/abs/1203.6191).

## Does the classical exterior block long waves?

We solve the axial Schwarzschild Regge–Wheeler equation for l=2 in four dimensions [review of the potential](https://doi.org/10.12942/lrr-1999-2). Set x=ωr_s/c, R=r/r_s and y=R+log(R−1). The field satisfies

    ψ''(y) + [x²−(1−1/R)(6/R²−3/R³)] ψ(y)=0.

We start a unit ingoing wave deep on the horizon side and extract its incoming amplitude at large positive y. Transmission T=1/|A_in|² is reciprocal for this real stationary potential. This tests transfer between the two exterior scattering regions. It cannot transmit a signal from inside an event horizon. Computing T as 1−reflection would lose the tiny values to roundoff.

| λ/r_s | T, energy transmission |
|---:|---:|
| 8.407 | 0.4686 |
| 62.83 | 2.687e−8 |
| 628.3 | 1.837e−14 |
| 6283 | 1.783e−20 |

The [14 sampled frequencies](../results/phase24/barrier.csv) cover 0.001 ≤ x ≤ 1.2. The low-x log slope is 6.0046 between the two smallest points. This agrees with the expected x⁶ quadrupole power from the ω⁴ low-frequency absorption cross section [Page](https://thesis.library.caltech.edu/7179/1/Page_dn_1976.pdf). Changing the far endpoint from 240/x to 480/x and tightening relative tolerance from 2e−10 to 2e−11 changes T by at most 4.72e−5 relative over the sample. This is a refinement check, not a certified error bound.

A positive transmission coefficient alone gives no emission probability. The unknown is the overlap of a physically allowed transition with exterior modes. To test confinement one needs a dynamical source, its exterior multipoles, the joint state after possible recapture and the inclusive outgoing energy. Neither the illustrative internal widths nor a scattering coefficient supplies these data.
