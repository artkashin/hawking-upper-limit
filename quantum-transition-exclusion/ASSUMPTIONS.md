# Phase 1 assumptions and proof obligations

| ID | Status | Statement and its use |
|---|---|---|
| K1 | Input from established kinematics | Special-relativistic four-momentum conservation in isolated, asymptotically flat channels with well-defined momenta. It gives the one-null-product obstruction, pair budgets, and recoil kinematics. |
| K2 | Input from ordinary quantum dynamics | Finite-dimensional evolution from a Hermitian Hamiltonian and closed-system probability conservation. This supplies E03 and the unitary toy gate. |
| K3 | Regime-limited background | Semiclassical Hawking predictions for slowly evolving large holes on a controlled background. E06 uses selected extrapolated clocks as models. |
| H-A | Unverified fundamental postulate | In the specified domain every elementary transition with an individual outgoing quantum above the A cap has zero amplitude. |
| H-B | Unverified fundamental postulate | The same rule with the individual ratio $E_q/\tau_q$. |
| H-C | Unverified fundamental postulate | The same rule with entire-event required power $E_{\rm event}/\tau_{\rm event}$, regardless of multiplicity. |
| H-D | Unverified fundamental postulate | The same rule with event transfer density $E_{\rm event}/(V_{\rm event}\tau_{\rm event})$. |
| H-FRAME | Additional physical input | Specify a physical source four-direction or clock and the radiation/receiver subsystem before classifying events. Relational covariance follows in the flat-space examples once this input is given. |
| H-EVENT | Additional physical input | A physical rule determines elementary events, is invariant under equivalent representations, separates distant factorizing processes and deals consistently with unresolved coherent histories. Phase 1 gives an operational approximation with records or controlled poles. |
| H-CLOCK | Additional physical input | Assign an independently measurable clock, or prove that every admissible realization of the channel has a sufficiently high necessary power. A fixed-lifetime fit to the channel being predicted is circular as an exclusion criterion. |
| H-REGION | Additional physical input | Give a physical region and energy-transfer prescription for D. A causal diamond requires physical endpoints and, for flux, a specified current and boundary. |
| H-INF | Modeling convention | Use the infimum over pre-gate, physically permissible realizations with a specified definition of equality. Applying a gate to every coherent alternative is a different dynamical rule and needs an amplitude-level prescription. |
| H-END | Additional gravitational hypothesis | An isolated neutral configuration enters a stipulated complete-conversion channel consisting of one elementary event. Kinematics admits several radiation products. It supplies neither the amplitude nor H-EVENT. |
| H-STATE | Open gravitational premise | A family of physical localized positive-mass states and all competing daughter, fragmentation, and inclusive outgoing channels exist or are identified independently. Continuously labeled normalizable states or wave packets in an actual theory require a separate construction. |
| H-POWERLAW | Model assumption | The positive energy, duration and volume follow the stated power laws on a common mass domain. A threshold requires a nonzero exponent and a solution inside that domain. |
| H-CROSS | Comparison ansatz | $E=Mc^2$, $\tau=2GM/c^3$, $M>0$. For this channel C gives $P=P_{\rm Pl}/2$; no mass threshold. An approximately Schwarzschild crossing time is used as a clock by assumption. |
| H-INVERSE | Comparison ansatz | $E=fMc^2$ at fixed $f>0$, and $\tau=\kappa\hbar/E$ with $\kappa>0$. The C cap vetoes that channel above $m_{\rm Pl}\sqrt{\kappa\alpha_C}/f$ where the assumptions hold. |
| H-EXIT | Additional all-channel premise | Every elementary exit from the proposed sector exceeds the cap, or has amplitude zero by independent physics. To claim an upper edge for stability, identify a physical nonzero exit outside the sector as well. |
| H-ANALYTIC | Conditional consistency test | The same amplitude is analytic on one connected domain containing the open forbidden and observed-active intervals. Under this hypothesis the identity theorem prohibits both intervals. A change of domain or support needs independent justification. |
| H-LOCAL | Open theory obligation | Supply relativistic dynamics implementing the gate, with a conserved ledger, unitarity, cluster factorization, spacelike commutation or an explicit replacement, and an infrared-safe observable formulation. |
| H-SCALES | Reference convention | The Planck quantities fix units from $G,c,\hbar$. Each positive dimensionless cap coefficient is independent. Unity is used in selected comparisons only, with no calibration to an endpoint mass. |

## Verified mathematical scope

The Lean file uses integer resources and products with positive denominators for its elementary gate tests. Its Dynamics structure supplies the elementary relation, resource, amplitude and designated zero. ExactMaximum and ExactGate are explicit assumptions.

| Lean result | Verified claim | Open physical obligation |
|---|---|---|
| Exact maximum and exact gate | Strict resource violation implies exact amplitude zero under the postulate. A nonzero elementary edge must be within the cap. | Select actual elementary edges and demonstrate H-A, H-B, H-C or H-D against observations. |
| Necessary floor | A pre-gate history at or below the cap defeats any above-cap universal floor for those histories. | Establish the actual history space, ledger, and relation to coherent amplitudes. |
| Representation independence | If representatives map onto the other description and preserve the resource, both descriptions admit a representative at or below the cap under the same conditions. | Prove these hypotheses for physical changes of variables and admissible histories. |
| Multiparticle and common duration | One two-product event passes both per-quantum gates while its total transfer fails C and D. If times agree and each energy is at most the total, C implies B for the same cap. A signed one-dimensional null pair budget is verified separately. | Construct or observe an elementary multiparticle channel and its clock. |
| Duration and thresholds | Selectable integral durations allow any finite energy under a positive cap. Proportional release and duration cancel at positive mass. With fixed release, duration proportional to mass, positive cap and duration scale, and a representable crossing scale, the discrete violation is exactly below the critical mass. Antitone resources propagate a violation to lower masses. | The clock laws come from H-CLOCK and H-POWERLAW. The real-valued powers, support, and Planck substitutions are derived in the report. |
| Sequences and stability | If every elementary exit is above cap, reachable states stay in the sector. A toy model satisfies the cap and still reaches a lower state by a cascade with its direct edge excluded. | Establish H-EXIT for all physical channels and verify that the elementary relation describes the true dynamics. |

Counterexamples and numerical models supply witness processes and parameter choices. They demonstrate failures of particular definitions or implications. A physical completion would need to make definite predictions before the experiment is run.
