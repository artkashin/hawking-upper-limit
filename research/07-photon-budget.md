# Phase 4: photon counts, finite energy, and formal endpoints

## Schwarzschild baseline

Use mu=M/m_P, e=E_gamma/E_P, s=t/t_P, m_P=sqrt(hbar*c/G), t_P=sqrt(hbar*G/c^5), E_P=m_P*c^2, P_P=E_P/t_P. All dimensionless rates below refer to photons per t_P and powers to P_P. The baseline uses time at infinity and direct photons only. Other particle species can contribute to physical mass loss. No additional species are used to establish an endpoint.

The infinity-normalized Hawking temperature is k_B T_H/E_P=1/(8 pi mu). Integrating the outward hemispheric Planck spectrum for two photon polarizations over area 4 pi r_s² gives P=4 pi r_s² sigma T_H^4 with sigma=pi² k_B^4/(60 hbar³ c²). The dimensionless number kernel is 4 mu² e²/[pi(expm1(8 pi mu e))]. The Bose integrals are I_j=Gamma(j+1) zeta(j+1). Their ratio I_3/I_2=pi^4/(30 zeta(3))=2.7011780329. The test suite also evaluates the integrals numerically without reusing the analytic constants.

| Quantity | Ideal photon blackbody in Planck units |
|---|---:|
| Remaining rest energy | mu |
| Mean photon energy | a_E/mu, a_E=0.1074764590 |
| Number per Planck time | a_N/mu, a_N=1.928171068e-4 |
| Power | a_P/mu², a_P=2.072329988e-5 |
| Mean interval | mu/a_N |
| Number per light crossing, r_s/c | 2 a_N=0.0003856342 |
| Number per peeling time, 1/kappa | 4 a_N=0.0007712684 |
| Formal integrated remaining lifetime | mu³/(3 a_P) |
| Formal integrated remaining count | mu²/(2 a_E) |
| Present rate times formal lifetime | mu²/(3 a_E) |

For a count per second divide the Planck-time rate by t_P=5.39124645e-44 s. Multiply mass by m_P=2.17643434e-8 kg, energy by E_P=1.95608164e9 J, and power by P_P=3.62825490e52 W. The SI columns give per-second rates and all corresponding converted quantities. Numbers per light-crossing or peeling time use the local rate over a characteristic interval as a quasi-static diagnostic. If the mass changes appreciably over the interval, integrate the varying rate instead. The expected count over the remaining lifetime is a history integral, not present rate times remaining time. For mu near zero these formulas are uncontrolled and eventually inconsistent with event-by-event energy conservation.

The spin-one calculation replaces x² in the blackbody kernel by G_1(x)=sum_(ell>=1)(2 ell+1) Gamma_ell(x), with x=omega*r_s/c=2 mu e. One helicity per parity and the two polarizations give dN/(ds de)=G_1(x)/[pi expm1(4 pi x)]. We solve psi_qq+[x²-V]psi=0 in tortoise radius q=r/r_s+ln(r/r_s-1), V=(1-r_s/r)ell(ell+1)/(r/r_s)². Initialize the unit ingoing wave at small r-r_s and match asymptotic ingoing/outgoing amplitudes at large r. Gamma=1/|A_in|². The dominant low-x mode satisfies Gamma_1~4x⁴/9 (the horizon-normalized static regular solution is (r/r_s)² and matches the regular flat-space dipole solution). Thus G_1~4x⁴/3. The high-frequency geometric capture limit is G_1~27x²/4, with oscillatory corrections outside these asymptotes. The generated numerical table sums ell=1 through 9 and uses interpolation plus matched low/high asymptotes.

The canonical Schwarzschild calculation gives a_N=1.47971e-4, a_P=3.36395e-5, a_E=0.227338 (rounded), agreeing with Page's photon channel. Hence approximately 0.000592 photons per peeling time and 0.000296 per crossing. The constants differ from a perfect horizon-area emitter, while all mass exponents agree. Sampled scattering changes by at most 0.158% with a more distant boundary and tighter solver tolerance. The large-x integral is cut at x=7 for numerical quadrature only, where even the slowest model's population weight is exponentially small. The table therefore provides a numerical regime benchmark, not a Planck-scale prediction.

## Mean intervals and quantum limits

Since tau_gamma=1/Ndot and P=Ndot*mean(E_gamma), the identities mean(E_gamma)*tau_gamma=P*tau_gamma² hold for any spectrum defined by those moments. The ideal Schwarzschild scaling makes both mass independent. For the ideal blackbody they equal 557.401 hbar. Also Ndot*tau_H is mass independent, whereas mean(E_gamma)/(Mc²)=a_E/mu² grows. The two constant products are measures of sparsity, rather than a quantum action needed to form a photon. A small average count per characteristic time permits clustered or correlated emission and does not resolve an individual production duration.

Margolus–Levitin bounds the minimum unitary time to a state orthogonal to the initial state by pi*hbar/[2(<H>-E_ground)] under its assumptions. The comparison R_Q=2 mu/pi per t_P sets excitation energy equal to Mc² by assumption and identifies one orthogonal transition with one sequential photon by another assumption. It gives the plotted proxy only. Actual emitted photon number, the overlap of whole source-field states, and a source-frame emission hazard have no demonstrated equivalence. Small finite transition amplitudes can occur before an orthogonalization time. Outgoing photons can be correlated within one change of the joint state, so independent Hilbert-space transitions cannot be counted from photon energy-time uncertainty.

## Finite-budget spectra

Even at high mass the uncapped canonical spectrum has an exponentially small unphysical tail beyond a strictly finite reservoir's energy. The equality mean(E_gamma)=Mc² flags that typical energies have become inconsistent, not the earliest existence of the tail.

| Implemented kernel | Rule and scope |
|---|---|
| Unrestricted thermal | Planck weight with effective horizon-area emitter; no energy restriction. |
| Canonical Schwarzschild | Planck weight times spin-one transmission sum; no energy restriction. |
| Energy-truncated thermal | Restrict 0<e<mu; keep the unnormalized ideal thermal kernel within support. |
| Energy-truncated greybody | Same support with the Schwarzschild transmission sum. |
| Microcanonical | Entropy S/k_B=4 pi mu² and occupation weight sum_(n<=1/f) exp[S(mu-n e)-S(mu)], f=e/mu, times transmission. Evaluates the first 256 terms by exchanging sum and frequency integration; small-shell high-n tail is suppressed by the spin-one factor. Mode occupancy weight is a spectral model, not an event-level declaration that n particles are emitted together. |
| Energy-conserving tunneling weight | Single exp[S(mu-e)-S(mu)] within 0<e<mu times the same transmission. This is a reduced spherical-shell weight, without a calculated prefactor, and approaches a Boltzmann form rather than an exact Bose factor. |
| Recoil-aware | Truncated greybody with e<=mu/2 for one photon plus daughter. Four-momentum gives M_f/M=sqrt(1-2f). Recoil changes the invariant mass drift as well as the support. |

All variants recalculate the first two spectral moments without renormalizing the total intensity. This choice matters. For example, truncating then renormalizing to maintain a divergent rate would represent different dynamics. The nominal support e<=mu fits a zero-net-momentum shell or collective channel. A lone photon with a massive daughter must use the narrower exact recoil support. Pure radiation with zero net momentum can exhaust the total budget kinematically, but this requires a separate transition matrix element. None of the model kernels assigns a delta-function probability to that boundary.

Energy-conserving tunneling and microcanonical kernels are motivated by work listed in the references. Their entropy formula, wave barrier and intensity normalization are uncontrolled when extrapolated to small mu. The calculations use these models to compare mathematical consequences, not to infer the physical last photon.
