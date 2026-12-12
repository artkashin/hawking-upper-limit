# Phase 4 · Gravitational preparation of a remnant precursor

## Result

A prescribed curved spacetime can populate the precursor $B$ of Phase 3 from an in-vacuum. In a fast expanding FLRW model, its later decays can supply more remnants than direct gravitational particle production. This comparison uses controllably small curvature and an exact particle-production solution. The external source drives the metric and supplies the energy.

For a large, slowly evaporating Schwarzschild hole, the Phase 3 near-Planck-mass $B$ instead lies deep in the thermal tail. At a cutoff of $10m_{Pl}$ and the stated evaporation-rate coefficient, the entire higher-mass history contributes at most $10^{-93.879}$ primary $B$ quanta in modes $0\le\ell\le30$ per hole. A separate ray estimate for the angular sum is $10^{-93.720}$. Numerical wave transmission persists beyond the ray cutoff. An upper bound over all physical wave modes therefore needs an independent estimate on the high-angular-momentum sum.

Together these calculations distinguish a working curved-background preparation from the unresolved near-Planck endpoint. Neither computes the transition of an evaporating black hole into the Phase 3 particle sector.

## 1. Carrying the Phase 3 sector into curved spacetime

The Phase 3 model has an even precursor $B$ of mass $m_B=0.918934m_{Pl}$, an odd remnant $R$ of mass $m_R=0.35m_{Pl}$, and an even radiative scalar $\chi$. With exact parity and $R$ the lightest odd state, the decay $B\to RR+X$ is possible without enabling decay of an isolated $R$. The benchmark branching fraction is $B_R=0.535266$ within the retained channels. This phase keeps the mass ratios, the leading decay amplitudes and the conditional stability argument. It compares two gravitational environments as sources for $B$. [Phase 3 report](../phase3/PHASE3.md)

The FLRW comparison rescales all masses to $E_0=10^{-3}E_{Pl}$ at the same dimensionless ratios, with $\hbar=c=1$. The physical precursor in that calculation is therefore a low-energy analog of the endpoint candidate. The operators $\xi\mathcal R B^2$ and $\xi\mathcal R R^2$ for the scalar curvature $\mathcal R$ are parity preserving. All three scalars have $\xi=1/6$ in the free preparation calculation. The couplings of the later decays are scaled down by $10^{-3}$ in $E_0$ units, which leaves branching fractions unchanged at the retained order while separating preparation and decay time scales. The analog has no parity-breaking mixing.

In a finite comoving box the free vacuum of a real scalar evolves into out-mode pairs at opposite momenta. The zero-momentum oscillator can also only create even quanta. For $R$ this keeps global odd-particle parity even. The thermodynamic limit is taken for number and energy densities. Later even $B$ decays supply two odd particles per remnant event, so they preserve the same global ledger. The lightest odd assumption concerns subsequent isolated decay. It does not prevent gravitational pair production or pair annihilation in a populated phase.

## 2. A nonstationary metric which produces the precursor

Consider a spatially flat, prescribed metric $ds^2=a^2(\eta)(-d\eta^2+d\mathbf{x}^2)$ with
$$
a^2(\eta)=\frac{a_i^2+a_f^2}{2}
+\frac{a_f^2-a_i^2}{2}\tanh(\eta/\tau),\quad a_i=1,\quad a_f=2 .
$$
The geometry tends to static flat regions at both ends. The rescaled modes of a conformally coupled scalar obey
$$
u_k''+[k^2+a^2(\eta)m^2]u_k=0,\qquad
\omega_{i,f}=\sqrt{k^2+a_{i,f}^2m^2}.
$$
Positive in-frequency modes evolve into out-frequency mixtures with mean out occupation
$$
n_k=\lvert\beta_k\rvert^2
=\frac{\sinh^2[\pi\tau(\omega_f-\omega_i)/2]}
{\sinh(\pi\tau\omega_i)\sinh(\pi\tau\omega_f)}.
$$
This is the solvable tanh-frequency oscillator result. It follows by transforming the mode equation to the variable $(1+\tanh(\eta/\tau))/2$, applying the hypergeometric connection formula, and taking the modulus of the gamma-function coefficients. In the sudden limit it tends to $(\omega_f-\omega_i)^2/(4\omega_i\omega_f)$. A fixed scale factor and a massless conformal scalar give zero particle production. For fixed $k,m>0$ in a nontrivial expansion the adiabatic tail has leading exponential $e^{-2\pi\tau\omega_i}$. It remains positive for a finite nonzero timescale. These are preparation effects from the changing metric. There is no finite-mass selection rule. [Curved preparation references](REFERENCES.md#quantum-fields-on-a-time-dependent-background)

Out physical number density and mean out energy are computed using
$$
n=\frac{1}{2\pi^2a_f^3}\int_0^\infty dk\, k^2n_k,
\qquad
\langle E\rangle=\frac{\int dk\, k^2 n_k\,\omega_f/a_f}{\int dk\,k^2n_k}.
$$
The code checks $n_k$ through independent integration of the complex mode equation. It matches the analytic occupations with relative differences below $4\times10^{-10}$ at the six test points and checks the Wronskian. Momentum integration is repeated at tighter tolerance. The occupations are evaluated in logarithms, so small positive densities in slow preparations are not counted as exact zeros.

At late times in the weakly interacting comparison, $n_{R,\mathrm{secondary}}=2B_R n_B$ if all produced precursors decay and there are no subsequent losses. The expected secondary out energy of one $R$ is its mean parent-rest-frame value times $\langle E_B\rangle/m_B$. This follows from the vanishing mean of the directional boost term for isotropic scalar decay. The parent-rest-frame mean includes the tiny four-body contribution from Phase 3. It is an energy-moment check, with no full cosmological recoil evolution. In the FLRW results below all number densities use $E_0^3$.

| Pulse duration $\tau E_0$ | $\log_{10}n_B$ | $\log_{10}n_{R,\mathrm{direct}}$ | Secondary/direct remnant yield |
|---:|---:|---:|---:|
| 0.4 | -3.96003 | -4.49809 | 3.6954 |
| 1 | -5.80588 | -5.15999 | 0.24194 |
| 3 | -11.54556 | -7.49727 | $9.579\times10^{-5}$ |
| 10 | -29.91416 | -14.99598 | $1.293\times10^{-15}$ |
| 40 | -106.05404 | -44.57795 | $3.577\times10^{-62}$ |

In the fast pulse, the precursor route is competitive even though $B$ is heavier. At large $\tau E_0$, the mass-linked adiabatic suppression makes it far less efficient than direct production in this model. The sampled maximum $K^{1/4}/E_{Pl}$ is $0.00205$ at $\tau E_0=0.4$, where $K$ is the Kretschmann scalar in natural units. The late-width times the conservative proper-time span of the numerical pulse remains below $10^{-5}$ for all tabulated cases. This supports separating the free preparation and late-decay calculations as a weak-coupling limit. In the extremely slow cases, small interaction corrections could still be large relative to the exponentially small free-field counts. The leading calculation holds the finite pulse fixed before turning off the production-era interactions.

This background is driven, spatially homogeneous, and not a self-consistent solution with the produced scalars as its only source. In ordinary spatially flat Einstein gravity, the portion where the Hubble parameter increases from zero would require a source violating the null energy condition or a modified description. The metric supplies the energy in the preparation stage. The final decay is energy and momentum conserving in the flat out region. The controlled result is gravitational preparation in a specified external geometry, not a local isolated black-hole formation rate.

## 3. Thermal population of outgoing precursors in the Hawking regime

Set $G=c=\hbar=1$ in this section and use the original Phase 3 masses in units of $m_{Pl}$. Let $M$ denote a distinct quantity, the mass of the emitting Schwarzschild hole. In the quasi-stationary Hawking approximation for a real scalar of mass $m$ and escaping frequency $\omega\ge m$,
$$
T_H=\frac{1}{8\pi M},\qquad
\frac{d^2N}{dt\,d\omega}=\frac{1}{2\pi}
\sum_{\ell\ge0}(2\ell+1)\frac{\Gamma_\ell(M,\omega)}
{e^{\omega/T_H}-1}.
$$
This comparison treats $B$ as a narrow on-shell spectator for the primary spectrum. It assumes the massive species are described by the scalar equation in the relevant regime. It excludes off-shell precursors and genuinely coupled gravitational endpoint channels from the primary count. The exterior number alone does not establish a global discrete charge ledger, since it is defined by tracing over other degrees of freedom. A charged black-hole calculation would have to keep the corresponding hole and partners in the full accounting. [Hawking and scalar scattering references](REFERENCES.md#semiclassical-hawking-radiation-and-scalar-transmission)

### Finite-sector upper bound

For modes $0\le\ell\le L$, the weighted count is $(L+1)^2$. Using the exact Schwarzschild transmission constraint $0\le\Gamma_\ell\le1$ bounds the integrated instantaneous rate by
$$
\frac{(L+1)^2}{16\pi^2 M}\big[-\log(1-e^{-8\pi Mm})\big].
$$
Assume a monotonically falling mass with $-dM/dt\ge A/M^2$ above a cutoff $M_0$. Here $A>0$ accounts for an independently present luminosity. Define $a=8\pi m$, $x_0=a M_0$. Extending the same assumption to an infinite initial mass can only increase the cumulative bound:
$$
N_{\ell\le L}(M\ge M_0)\le
\frac{(L+1)^2}{16\pi^2 A a^2}
\frac{(x_0+1)e^{-x_0}}{1-e^{-x_0}} .
$$
This follows by integrating the instantaneous envelope times $M^2/A$ and using $-\log(1-z)\le z/(1-z)$ for $0<z<1$. The benchmark $A=10^{-6}$ is an input to the bound. Results scale as $1/A$. Page's calculation motivates a nonzero massless luminosity in the relevant approximation. It does not derive all the quantitative hypotheses for this benchmark's matter content or its endpoint.

### Angular estimate and its limits

For timelike rays of specific energy $e=\omega/m\ge1$, the Schwarzschild critical circular orbit has radius $3<r_c/M\le4$. Its dimensionless angular momentum is $j=L_{\mathrm{orbit}}/(Mm)$ and $j/e=(r_c/M)^{3/2}/(r_c/M-2)$, from 4 at marginal energy to $3\sqrt3$ at high energy. The ray estimate replaces the wave sum by $(Mmj)^2$. It compares the full angular area without treating ray capture as a rigorous cutoff on waves. If an independent bound of the form
$$
\sum_\ell (2\ell+1)\Gamma_\ell\le C[1+(M\omega)^2]
$$
is available, the conditional all-mode upper bound is
$$
N\le\frac{C}{16\pi^2 A a^2}\frac{e^{-x_0}}{1-e^{-x_0}}
\left[x_0+1+\frac{x_0^3+5x_0^2+12x_0+12}{(8\pi)^2}\right].
$$
The classical continuous capture model satisfies this inequality for $C=27$ by its circular-orbit relation. The same coefficient has not been proved for the exact wave sum. Refining the ray quadrature leaves the reported benchmark exponents stable. A finite-sector bound of one precursor above $M_0=10m_{Pl}$ would require angular weight of order $10^{96.86}$ at the saturated finite-sector envelope even with this slow evaporation coefficient. This is a scale comparison, not a bound when infinitely many channels are allowed.

| Species and cutoff | Finite $L=30$ upper bound, $\log_{10}N$ | Ray estimate, $\log_{10}N$ | Conditional angular upper bound, $\log_{10}N$ |
|---|---:|---:|---:|
| $R$, $M_0=10m_{Pl}$ | -31.35763 | -32.01916 | -31.76849 |
| $B$, $M_0=10m_{Pl}$ | -93.87911 | -93.71997 | -93.49136 |
| $B$, $M_0=30m_{Pl}$ | -294.00678 | -292.90083 | -292.67426 |
| $B$, $M_0=100m_{Pl}$ | -995.59673 | -993.44764 | -993.22072 |

The bounds above $10m_{Pl}$ assume the quasi-stationary and spectator descriptions extend to that cutoff. The larger cutoffs show how the tail behaves farther into the semiclassical regime. A multiply-by-$2B_R$ late-decay yield applies only when real primaries escape and then decay without retention or further scattering. It cannot remove the large-$M$ thermal suppression. The exponential in the ratio of estimates for the two species contains $-8\pi M_0(m_B-m_R)$. A rescaled light precursor is a different physical hypothesis and can be quite accessible. For example, at $m_B$ scaled down by $10^{-3}$ the s-wave cap at $M_0=10m_{Pl}$ is no longer small. A large upper bound supplies no positive lower bound.

### Direct numerical wave check

For selected $M,\omega$ the scalar radial equation, in the tortoise coordinate $r_*$, uses
$$
V_\ell(r)=\left(1-\frac{2M}{r}\right)
\left[m^2+\frac{\ell(\ell+1)}{r^2}+\frac{2M}{r^3}\right].
$$
The solver integrates from an ingoing horizon condition and decomposes the solution into flux-normalized local WKB waves at a large radius, with the envelope derivative retained in matching. A second solve reduces the horizon offset and ODE tolerance and increases the matching radius. The matched flux balance is also checked. These are real-frequency point samples. Their agreement tests the wave estimate around the cutoff but does not cover the whole angular and frequency sum.

At $M=10m_{Pl}$ and $\omega=m+T_H$, $R$ transmits with $\Gamma_{14}\simeq0.163$ where $14+1/2$ lies beyond the ray boundary $14.3133$. For $B$ the first corresponding sample is $\Gamma_{37}\simeq0.0228$ beyond the ray boundary $37.0737$. Transmission falls rapidly in the further tested modes. Small numerical overshoots above one in nearly transparent modes are below the matching tolerance. These checks show why a ray cutoff cannot establish an exact absence of outgoing waves. [Numerical record](results.txt)

## 4. What is still needed at the actual endpoint

The black-hole mass and the precursor mass must be accounted for separately. If a parent with invariant mass exactly $m_B$ produces one on-shell $B$ with the same mass, positive energy for an outgoing companion or an independent positive-mass residual hole is unavailable in the parent rest frame. This follows from four-momentum conservation. A proposed microscopic conversion between same-mass sectors is a different process from ordinary emission of a heavy particle while leaving a residual hole. For an ordinary positive-energy companion the parent mass must exceed $m_B$ and, for a massive companion, at least include its rest mass. Lean checks the corresponding discrete energy lemmas.

The behavior of the late black hole below the table cutoff is the decisive uncomputed part. The FLRW result offers a working preparation mechanism in a nonstationary external metric. Using it for a quantum endpoint would require a justified local geometry or effective mode equation and a finite source energy ledger. The Hawking result gives suppression for real heavy primaries from larger masses, where the model remains applicable. It supplies neither an exact extinction threshold nor an exclusion of late formation. QTPEP still has no independently derived on-shell transfer time here. The time $\tau$ specifies the background variation, rather than a necessary duration of an individual particle-production event.

The most direct next calculation would be a **finite-energy, spherically symmetric endpoint model** that maps a specified collapsing or evaporating state into an out-channel spectrum while conserving the total energy and all exact charges. It should include both direct $R$ production and precursor conversion at matched total invariant mass. To distinguish an actual endpoint effect from prescribed external driving, the source of the time dependence must participate in the conserved ledger. A genuine failure would be that no overlap or support feeds the precursor after these constraints are enforced. The [recollapse work on main](https://github.com/artkashin/hawking-upper-limit/issues/4) remains a separate question about energy that returns to a localized state.

## Reproduce

From the repository's `quantum-transition-exclusion` directory, with Python 3.11 or later:

```bash
python3 -m pip install -r phase4/requirements.txt
python3 -W error -m phase4.experiments
python3 -W error -m unittest phase4.test_formation -v
python3 -W error -m phase4.plots
python3 phase4/verify_lean.py
```

[Preparation and Hawking figure](plots/preparation-and-hawking.png) · [Experiment output](results.txt) · [Lean statements](Phase4.lean) · [Verification record](verification.txt) · [Sources](REFERENCES.md). Lean checks parity, the invariant rest-energy ledger, and the finite angular count. The continuum mode solutions, numerical wave matching and Hawking integrals are separate derivations and tests.
