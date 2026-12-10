# Phase 1 scientific report

## 1. Postulates and scope

The Quantum Transition Power Exclusion Principle (QTPEP) is an independent hypothesis. For a specified elementary transition $e:i\to f$, it proposes $P_{\rm req}(e)>P_{\max}\Rightarrow\mathcal A(e)=0$. The power is for the entire elementary event, irrespective of how many products it creates. The same strict inequality defines the forbidden side of every candidate below. Equality passes the gate. Passing leaves the amplitude undetermined. Normal conservation laws, quantum numbers and selection rules still constrain it. A zero amplitude is an exact prediction for the specified channel. This proposal supplies no exchange symmetry or spin-statistics principle.

| Variant | Proposed resource for a resolved elementary channel | Cap | Resource missing from established physics |
|---|---|---|---|
| A | $\max_q E_q$ for newly emitted quanta, evaluated in a prescribed physical frame | $\alpha_A E_{\rm Pl}$ | Universal source frame and particle bookkeeping across processes |
| B | $\max_q E_q/\tau_q$ | $\alpha_B P_{\rm Pl}$ | Meaning of an individual quantum's independent creation interval |
| C | $E_{\rm event}/\tau_{\rm event}$, or its necessary floor if the same channel admits several realizations | $\alpha_C P_{\rm Pl}$ | Representation-independent event identification and a pre-gate time constraint |
| D | $E_{\rm event}/(V_{\rm event}\tau_{\rm event})$ | $\alpha_D Q_{\rm Pl}$ | Physical event region, energy assignment and, in curved spacetime, transport prescription |

The maxima for A and B have no required resource when there are no specified outgoing quanta. The $\alpha$'s are independent positive dimensionless parameters. B and C can be tested at the same numerical cap as a controlled comparison. Section 7 examines relations between variants after independent tests. Section 8 of the brief supplies scales, while the [assumption inventory](ASSUMPTIONS.md) states the additional premises needed to use them.

## 2. What counts as one transition?

A workable **operational candidate** starts with a preparation, physical subsystem boundaries, conserved quantities, and a final outcome, specified before analysis. The experimental protocol also specifies which intermediate states qualify as distinct steps. A qualifying intermediate state carries its own physical state and provides an independently identifiable cut on the energy-transfer history. An actual record in the system or environment provides one such cut. A well-isolated near-on-shell pole with factorizing production and decay, independent lifetime or control data, and controlled interference gives an approximate cut. A freely repositionable time boundary in a coherent evolution provides no such identification. Classify the event as unresolved if histories with different physical cuts interfere and the data or theory cannot distinguish them. “Elementary relative to the specification” means that no qualifying internal cut splits that event. This definition can compare controlled experiments. A universal postulate would need the microscopic physical rule that supplies the cuts even in a closed unobserved system, and an account of when coarse-grained classifications converge.

| Case | Classification and implication |
|---|---|
| Direct transition | One transfer under the specified cuts. A direct matrix element in a physically fixed basis can model it. |
| Sequential transition | Two or more transfers linked by a separately identified physical state. The final state alone may not reveal the sequence. |
| Cascade decay | Sequential if independently resolved intermediate populations, delayed coincidences or a controlled resonance factorization support it. |
| Simultaneous multiparticle production | One transfer can have a many-particle final state. Simultaneous detector clicks can also arise from a cascade at inadequate time resolution. |
| Physical intermediate state | Admissibility is established by prepared or recorded occupation, or by controlled evidence for physical propagation. Conservation laws apply at resolved stages as well as overall. |
| Virtual intermediate contribution | Internal diagram term. Its off-shell momentum, time and occupancy generally lack an independent observable. |
| Resonant intermediate | A pole in a physical amplitude is representation-independent under ordinary field equivalence. Treating it as a stage is approximate when the resonance is narrow and sufficiently isolated. Broad and overlapping resonances admit interference with background. |
| Coherent evolution | An amplitude can sum alternate paths without a unique transfer history. Inserting a projective check at an arbitrary time may alter the process. |
| Measurement-induced jump | A conditional update in an instrument or a monitored dynamics model. Distinct ways of monitoring can induce different jump records for the same unconditioned evolution. |
| Perturbative vertex | An expansion element. Choices of fields, terms split into free and interaction parts, and regrouping of diagrams can change it. |
| Complete scattering process | Asymptotic specifications give physically comparable amplitudes. A complete process can contain disconnected events or resolved sequential stages. |

A measurement basis fixed by a physical apparatus is part of the protocol. A change of basis representing the same apparatus and states must carry the event rule with it. Unitary rotation of a degenerate internal subspace changes the individual terms of a fixed amplitude contraction in E04. A local auxiliary-field example makes the same problem concrete. Completing the square in $-m^2\chi^2/2+g\chi\phi^2$ gives a shifted auxiliary field and the interaction $g^2\phi^4/(2m^2)$. An exchange-style auxiliary description and the resulting contact description represent the same interaction after elimination. Counting internal lines or applying a cap to individual terms is therefore representation-dependent. Physical pole signatures and outgoing momenta after a full calculation are candidates for the requisite invariant data. [Field equivalence, resonances and trajectories](REFERENCES.md#quantum-events-and-equivalent-descriptions)

Indivisibility is partly a claim about physically available intermediate states and their occupancies. A Hamiltonian matrix can specify an elementary generator in a fixed physical model, with predictions that differ from those of the full unitary propagator. Operational classification depends on resolution and physical conditioning. No representation-independent universal elementary event ontology follows from these examples. Physical independence also constrains aggregation. If two distant independent 2/3-cap events are each admitted, grouping them under one shared clock would incorrectly exclude their joint product and violate cluster factorization in the decoupled model. A rule for joint production within one interaction must preserve independent products.

## 3. Time and transferred energy

| Time | What it measures | Status as a universal duration |
|---|---|---|
| Mean lifetime | Ensemble survival scale, approximately $\hbar/\Gamma$ for an isolated narrow resonance | Inferred from channel dynamics and distinct from a resolved transfer interval |
| Waiting time | Random delay from preparation to a recorded decay | Includes time before transfer |
| Interaction duration | Spacetime overlap or interval in which the source couples to a receiver or control | Can be specified in a controlled model, often preparation-dependent |
| Formation time | Length of coherent buildup, for example time over which a radiation amplitude develops relative phase | Depends on process, kinematics and frame prescription |
| Coherence time | Decay of a specified correlation, packet or phase reference | Observable for a specified correlation |
| Wave-packet duration | Envelope width in a chosen worldline or mode | Packet and preparation dependent |
| Inverse transition frequency | $\hbar/\Delta E$ or $2\pi\hbar/\Delta E$ depending on the convention | Phase scale fixed by a gap, with no universal equality to transfer time |
| Quantum speed limit | A lower bound for a prescribed evolution and state distinguishability, e.g. $t_\perp\ge\pi\hbar/(2\Delta H)$ for a fixed Hamiltonian | Constrains how quickly an evolution can finish within its assumptions |
| Detector response | Delay, bandwidth or integration of the instrument used to register products | Independent apparatus property |

E03 uses a resonant two-state interaction $H_I=g\sigma_x$, with a fixed energy gap in the bare system. The first complete transfer occurs at $\pi\hbar/(2|g|)$. Coupling changes permit the same final probability and gap with arbitrarily long durations in the ideal isolated model. In an energy-conserving description the receiver that supplies or accepts the gap is included, for example a resonant mode and atom in one excitation sector. This gives a counterexample to identifying the inverse gap with the necessary interaction duration. It does not show that an already fixed uncontrolled channel has an adjustable coupling. Using a decay's observed width as the only clock makes the power prediction implicit in the amplitude to be predicted. In the zero-width limit the inferred ratio tends to zero, so this prescription cannot independently establish that the gate caused the zero. General energy–time relations give no universal creation interval. [Time and quantum speed limits](REFERENCES.md#time-and-quantum-speed-limits)

For an event with independently established transfer $E>0$, a power bound is equivalent to requiring $\tau\ge E/P_{\max}$. A lower bound on $\tau$ is therefore insufficient for forced exclusion. If the admissible durations are unbounded at fixed $E$, the necessary power has infimum zero. A finite upper bound $T$ can force exclusion when $E/P_{\max}>T$. A dynamically fixed $\tau$ can play the same role. The bound must follow from prepared states and dynamics independently of the gate. Without these data, there is no general minimum or maximum duration across all transitions with the same transferred energy.

For ordinary flat-space decays choose the prepared massive parent momentum $P_i$ and its rest four-direction $u=P_i/\sqrt{P_i^2}$ in units $c=1$ and signature $+---$. For a specified outgoing radiation subsystem of total momentum $K$, define
$$
E_q=u\cdot k_q,\qquad E_R=u\cdot K,\qquad E_R+u\cdot P_{\rm remaining}=\sqrt{P_i^2}.
$$
These quantities are scalars under simultaneous Lorentz transformations of all inputs. For a physically specified collision the total momentum of the interacting prepared participants can give the clock direction if it is timelike. Changing laboratory observers leaves the relational prediction unchanged. Changing the actual preparation can change it. Unrelated spectators cannot define a different event rest frame. There is no rest direction for an isolated null object. Its invariant mass vanishes even at arbitrarily large observer energy. In that case the rule needs an independently specified timelike receiver, an appropriate covariant resource, or a restricted domain. An arbitrary observer-frame cap fails by a boost (E08).

| Candidate energy | Operational content and limit |
|---|---|
| Individual outgoing energy | $u\cdot k_q$ when particle channels and a physical $u$ are defined |
| Total outgoing radiation energy | $u\cdot K$ with a specified subsystem and inclusive treatment of unresolved radiation |
| Rest-energy difference | Scalar defined by the parent and daughter masses. Recoil makes the radiation energy different in partial loss. |
| Subsystem transfer | Change of a receiver or source observable with a specified interaction ledger. The conserved total energy of a closed system has zero change. |
| Local interaction energy | Requires a physical region, observer or relational frame, and treatment of boundary contributions. |
| Maximum intermediate energy | Suitable for explicitly occupied measured states with a ledger. Virtual propagator momenta provide no independently measured consumption. |
| Integrated energy flux | Use a specified current and directed boundary; signed net transfer and positive-outgoing transfer differ. At infinity one may specify an asymptotic frame and flux. |
| New quantum resource | Requires its own operator or measurement/dynamical protocol and predictions linking it to known energy. |

In curved spacetime one can specify a timelike source line and endpoints, or use an asymptotic flux definition when the geometry supplies that structure. Local conservation of stress energy does not provide generic observer-independent gravitational energy density. For a conserved matter stress tensor, a current built by contraction with a vector field is conserved if that field is Killing, while a generic evolving background supplies no corresponding conserved timelike current. A local flux formulation must state the energy accounting, reference field and world tube. A candidate for D is $E_R/(\Omega_4/c)$, where $\Omega_4$ is the geometric volume of a specified causal diamond. This is equivalent to using the time-averaged slice volume over the corresponding proper-time interval. A flat diamond between endpoints on an inertial line has $\Omega_4=\pi(c\tau)^4/24$. The endpoints and energy assignment are physical inputs. Choice of a different window can change the gate result even when the measure of each chosen region is invariant. For quantum matter with signed flux, define the measurement and positive-outgoing convention explicitly. [Energy accounting and scales](REFERENCES.md#relativistic-kinematics-energy-and-scales)

## 4. Necessary resources and exact exclusion

Let $\mathcal H_{if}$ be the physically admissible *pre-gate* realizations of one elementary channel when the theory has such a notion. Their ratios define $R_{\rm req}=\inf_{h\in\mathcal H_{if}} R(h)$. A certified sound floor $L\le R(h)$ for all $h$ can give a sufficient exclusion test if $L>R_{\max}$. One low-resource history rules out such an above-cap floor. It does not guarantee a nonzero amplitude, as other constraints and interference can still give zero. When the infimum equals the cap, the infimum rule does not exclude. A history-by-history rule would exclude every history if that same infimum were never attained and each individual value were greater. These are distinct models. If alternative histories are coherent, only a physical selection rule on whole amplitudes or a consistent modified dynamics can specify how to treat them. An infimum over diagrams, classical paths with no admissible quantum interpretation, or windows chosen after observing outcomes has no predictive content.

For arbitrarily soft total energy $E\to0^+$, E05 gives three explicit families. At fixed duration $E/\tau\to0$. At $\tau\propto E$ there is a positive constant floor. At $\tau\propto E^2$, the ratio diverges along that family. The last two examples exclude an inference from kinematics alone. A finite positive lower bound on the time along a soft sequence suffices for zero C infimum. For D the same is true with a lower bound on $V\tau$. A soft spectator added to a hard fixed-energy event has little effect on its total energy. Dividing a fixed total among more products can lower A and sometimes B, while C continues to see the total. QED and gravitational soft limits and unresolved radiation require infrared-safe inclusive observables or appropriate dressed channels. The soft factors at fixed hard process do not establish that the underlying mass-changing hard amplitude is nonzero. [Soft radiation](REFERENCES.md#soft-processes-and-hawking-radiation)

One finite-dimensional consistency construction modifies an explicitly selected Hermitian interaction generator by setting both entries of each forbidden edge to zero. The resulting generator still yields unitary evolution. The construction uses a symmetric edge rule and a physical basis. If the direct edge $i\leftrightarrow f$ is zero but there are edges $i\leftrightarrow j\leftrightarrow f$, then $\langle f|e^{-iHt/\hbar}|i\rangle$ can be nonzero at order $t^2$. E03 gives the explicit value. This separates exact direct-generator exclusion from exclusion of a complete measurable transition. Free source energy bookkeeping or energy conservation with respect to the full generator must be checked in each model. Multiplying an already unitary scattering matrix entrywise by a step mask generally breaks its column norms or orthogonality. An exactly excluded continuum window of a common analytic amplitude requires a change in at least one analyticity or channel-support premise. Section 6 discusses this test and microcausality. A consistent exact gate in a toy model does not provide a local relativistic completion.

## 5. Isolated gravitational applications

### Exact kinematics

Complete conversion of a parent with timelike momentum to one massless free particle is forbidden by four-momentum conservation. The outgoing total must have invariant mass $M$. Two photons of energy $Mc^2/2$ directed oppositely in the parent rest frame meet that condition. Neither four-momentum conservation nor multiplicity fixes whether this was one event. E02 includes an additional three-body momentum-balanced configuration. If all the daughter rest masses sum to at most $M$, fragmentation has a kinematic opening when the quantum numbers and momentum budget permit it. At equality the usual phase space may vanish. Localized fragments still count as energy carriers and must be included in an all-exit stability test. The complete event with no localized daughter can also involve several emissions over resolvable stages. A transition directly to a single lighter isolated object with no other outgoing products cannot conserve the full momentum.

For photon emission and a positive-mass localized daughter $m<M$,
$$
E_\gamma=\frac{M^2-m^2}{2M}c^2=(M-m)c^2\left(1-\frac{M-m}{2M}\right).
$$
As $m\uparrow M$, the available energy tends to zero while recoil remains exactly accounted for (E07). If the dynamics supplies adjoining masses and a nonzero soft channel with an event clock bounded away from zero, a positive C cap cannot by itself cut every downward edge. The analogous D statement needs a bound on $V\tau$ away from zero. The existence of kinematically open states does not establish nonzero amplitudes. A lower gap in accessible mass changes, a suitably shrinking time/volume, superselection, or a structural dynamical obstruction may remove edges, each requiring an independent premise. A, and sometimes B, can pass a hard complete conversion through arbitrarily many balanced soft quanta if all those channels are actually available. C is insensitive to that repartition at fixed duration. Sequential partial transitions remain an escape route.

### Scales and exact crossing-time result

$$
\begin{aligned}
m_{\rm Pl}&=\sqrt{\hbar c/G},& E_{\rm Pl}&=m_{\rm Pl}c^2,\\
t_{\rm Pl}&=\sqrt{\hbar G/c^5},& P_{\rm Pl}&=E_{\rm Pl}/t_{\rm Pl}=c^5/G,\\
Q_{\rm Pl}&=P_{\rm Pl}/(ct_{\rm Pl})^3=c^{19/2}/(\hbar^{3/2}G^{5/2}).
\end{aligned}
$$
These are units with dimensions J, W and $\mathrm{J\,m^{-3}\,s^{-1}}$ where applicable. Classical maximum-tension and luminosity proposals use related scales under particular definitions and hypotheses. Their existence, and published disputes about their domains, supply no amplitude-level power postulate for microscopic transitions. [Gravitational scales](REFERENCES.md#relativistic-kinematics-energy-and-scales)

With total radiation energy $Mc^2$ and exactly the brief's $\tau=2GM/c^3=r_s/c$,
$$
P=\frac{Mc^2}{2GM/c^3}=\frac{c^5}{2G}=\tfrac12 P_{\rm Pl}\qquad(M>0).
$$
For $P_{\max}=\alpha_C P_{\rm Pl}$, this model excludes the full-conversion channel at every mass when $\alpha_C<1/2$, and at no mass when $\alpha_C\ge1/2$. With two equal-energy products and their durations set equal to the event duration, B gives $P_{\rm Pl}/4$ each. A gives $Mc^2/2$ per quantum. A fixed layout of equal-energy pairs produces a high-mass exclusion for A. D with a horizon-scale volume proportional to $M^3$ gives $Q\propto M^{-3}$ and a possible low-mass veto for the selected channel. The clock formula is an ansatz extrapolated from Schwarzschild geometry. In particular it is not an independently measured proper duration near the Planck regime.

The 20 μg example gives $M/m_{\rm Pl}=0.91893422$ and $Mc^2=1.79751\times10^9$ J. Here are model comparisons for two equal photons. Each column gives the proposed resource divided by its own Planck unit. B assumes a shared time. The ball uses $V=(4\pi/3)r_s^3$ as a Euclidean proxy, while the diamond uses the flat-spacetime formula above. Both are stipulated comparison volumes in E06.

| Time ansatz at 20 μg | A | B | C | D with ball | D with diamond |
|---|---:|---:|---:|---:|---:|
| Schwarzschild crossing | 0.459 | 0.250 | 0.500 | 0.0192 | 0.615 |
| Inverse total release $\hbar/(Mc^2)$ | 0.459 | 0.422 | 0.844 | 0.0325 | 5.01 |
| Inverse thermal scale $\hbar/(k_B T_H)$, extrapolated | 0.459 | 0.0199 | 0.0398 | 0.00153 | 0.0000247 |
| Fixed $t_{\rm Pl}$ | 0.459 | 0.459 | 0.919 | 0.0353 | 7.02 |

The inverse thermal clock gives $8\pi GM/c^3$ for Schwarzschild $T_H$, so full release divided by this clock is also mass independent. Different individually assigned $\tau_q=\hbar/E_q$ gives B $0.211 P_{\rm Pl}$ for each photon at 20 μg. At coefficients of one, D with the diamond excludes the second and fourth sample rows, while D with the ball passes all four. This disagreement measures dependence on the definition. The simulation includes $0.5,1,2$ Planck masses. No parameter was fitted, and the 20 μg example carries no predicted endpoint.

### Orientation and all-channel stability

Let $x=M/M_0>0$, $E=E_0x^a$, $\tau=\tau_0x^b$, and $V=V_0x^d$ for a family of physically comparable channels on a common mass domain. C has $R_0=E_0/\tau_0$ and exponent $s=a-b$, while D has $R_0=E_0/(V_0\tau_0)$ and $s=a-b-d$. For both,
$$
M_*=M_0\left(\frac{R_{\max}}{R_0}\right)^{1/s}\quad(s\ne0).
$$
This is a finite positive channel threshold if the coefficients are positive and the solution lies in the applicable domain. For $s<0$ the gate excludes $M<M_*$, for $s>0$ it excludes $M>M_*$, and for $s=0$ the decision is constant. Equality passes. The formula requires the claimed scaling to describe the necessary resource throughout the domain. With the crossing clock and full conversion, write $x=M/m_{\rm Pl}$. The stipulated ball and diamond give $Q/Q_{\rm Pl}=3/(64\pi x^3)$ and $3/(2\pi x^3)$ respectively. Their lower-mass D thresholds are $x_*=(3/(64\pi\alpha_D))^{1/3}$ and $x_*=(3/(2\pi\alpha_D))^{1/3}$. Both are single-channel results. For fixed-fraction release $E=fMc^2$ and $\tau=\kappa\hbar/E$, C gives $R/P_{\rm Pl}=f^2x^2/\kappa$ with $x=M/m_{\rm Pl}$. Its threshold $m_{\rm Pl}\sqrt{\kappa\alpha_C}/f$ excludes from above. Inversion requires a time shrinking faster than the release as mass decreases, or a time–volume product doing so for D. An extrapolated fixed-fraction full-conversion calculation cannot address arbitrary partial channels.

A sufficient stability claim needs a well-defined set of physical states and an exact gate covering every elementary exit. In a purely spontaneous, isolated model, all mass-reducing possibilities must be covered, including emissions into different localized configurations, fragmentation and any nonradiative channel. If non-mass-reducing processes can also leave the proposed sector, they must be accounted for separately. Closure then propagates along sequences of allowed edges. E09 explicitly realizes both outcomes. With time 1, every small loss in the toy model can pass and reach zero in steps. With $\tau=(\Delta E)^2$ in the model's normalized units and loss at most 1, every downward power is at least 1, greater than the chosen 3/4 cap. The same assumption imposed on a continuum of labels gives a conditional invariant set in an abstract transition relation. A label continuum supplies neither physical normalizable localized configurations nor actual maps between them in quantum gravity. A finite **upper stable mass** requires stability for *all* exits below the boundary, and evidence of an actual nonzero exit outside it if the boundary is meant to be exact. One channel veto proves neither claim.

## 6. Relativistic dynamics and semiclassical range

A sharp transfer-frequency multiplier $1_{|\omega|\le\Omega}$ used as a convolution on time histories has kernel $\sin(\Omega t)/(\pi t)$ on both sides of zero. It gives a specific counterexample to treating a symmetric spectral veto as an instantaneous or retarded dynamics rule. A covariantly expressed cutoff can still introduce nonlocal coupling and must be checked for spacelike commutators and cluster decomposition. This example does not settle whether some local microscopic theory can kinematically enforce an invariant support edge.

If a fixed channel amplitude has one connected analytic continuation across an open interval where the gate would set it to zero and another interval where it is observed to be nonzero, the identity theorem contradicts that implementation. The domain, continuation and channel labels must refer to the same amplitude. Physical cuts, changing support, and a different prepared state or species can invalidate the comparison. A new endpoint prescription needs a dynamical origin for the changed support or an explicit account of its analyticity. Unitarity, covariance, optical-theorem relations, crossing when applicable, and infrared safety constrain the same dynamics. In particular, a cap based solely on a sign of energy flow is sensitive to reversal. A time-reversal-symmetric model would need compatible inverse processes with a specified, process-covariant quantity. The conditional analytic discussion in the prior research is useful historical background. [Historical Phase 14](../research/37-transition-analyticity-and-thresholds.md)

Controlled semiclassical Hawking radiation predicts outgoing spectra with greybody factors for slowly evolving large black holes. Average luminosity and occupation-number expectations in this domain do not select a single event time. The thermal calculation on a fixed background has a nonzero high-frequency tail with no imposed hard cap; claiming exact conflict with a finite proposed cap requires an energy range where that tail is physically controlled on an energy-conserving background. Low-energy, open soft channels have a positive rate in the relevant semiclassical domain. A viable candidate must recover these rates within their regime, including resolved and inclusive measurements. With inverse-gap and crossing ansätze, representative quanta at $M\gg m_{\rm Pl}$ probe very different scales from a hypothetical all-mass final jump. At $M\sim m_{\rm Pl}$ the semiclassical spectrum, clock and state family cannot establish either an exact exclusion or an allowed endpoint. [Semiclassical calculation and emission rates](REFERENCES.md#soft-processes-and-hawking-radiation)

## 7. Comparative assessment

A is operational for specified outgoing channels in a timelike source frame. Its arbitrary-observer version is incompatible with ordinary special relativity and observed emissions. A relational finite cap is a falsifiable additional kinematic claim with no inferred universal value. Multiparticle production defeats its attempt to constrain total release if arbitrarily large multiplicities can occur.

B has a well-defined energy with that same frame and a model-dependent time. Equating creation time to inverse particle energy simply makes an energy bound in that frame. Controlled coherent transfers falsify the proposed identification of the inverse gap as the unique physical duration. Their existence does not rule out a large independent cap equipped with another operational clock.

C is the only one of A–C that addresses total release in one specified event regardless of particle count and without assuming a fixed relation between per-particle and total resources. It is an applicable conditional rule in controlled models. A fundamental definition still lacks both a universal event rule and an independent time or sound lower bound on required power. D has the same unresolved energy and segmentation problems, plus the choice of physical spacetime region. A causal diamond makes the volume calculation covariant once its endpoints are fixed. The opposite E06 decisions illustrate the missing physical specification.

With a common positive duration for all products, each individual energy bounded by the positive event energy, and the same cap, C's admissibility implies B's. E02 gives an exact counterexample to the converse. With a fixed independently defined volume and $P_{\max}=Q_{\max}V$, D and C give identical decisions. With varying volume, D can change the threshold orientation even for mass-independent C. There is no evidence in Phase 1 for combining the independent caps into a more restrictive universal theory.

See the [consistency and falsification matrix](CONSISTENCY.md), [experiment record](results.txt), and [acceptance answers](README.md#acceptance-answers) for the corresponding checks and their scopes.
