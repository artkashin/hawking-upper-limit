# Phase 3 · Remnant production and survival in one effective model

## Result

A single scalar effective field theory can give a nonzero production rate and an exactly stable isolated remnant under an explicit charge and spectrum assumption. The same theory with a small parity-breaking mass mixing gives nonzero production and a nonzero isolated decay rate. Production stays almost unchanged across the range in which the lifetime changes from cosmological to short. This resolves the compatibility question within the model and leaves the gravitational endpoint question open.

| Question | Result |
|---|---|
| Can an even parent produce a protected remnant? | It can produce an even number of odd particles. In the model with one lightest odd species, the lowest threshold is $M=2m_R$. A neutral parent of 20 μg can produce a pair with nonzero recoil only if $m_R<10$ μg. |
| Can production and exact stability use the same interactions? | Yes. The parity-even vertex $BR^2$ produces a pair. With exact parity, an isolated lightest odd $R$ has no lower accessible state carrying its charge. |
| Can an open decay channel destroy stability while leaving production viable? | Yes. Parity-breaking $B$–$R$ mixing transfers the bright $B\chi^2$ coupling into an isolated light-pair decay. Adding a lighter odd particle also opens a decay while preserving parity. |
| Does this test QTPEP independently? | No necessary duration is available from the computed decay amplitudes. Assigning two different clocks switches the gate decision with the same positive rate. |
| Does this derive a black-hole endpoint or dark matter abundance? | The parent and remnant spectrum are inputs. Hawking-to-endpoint matching, the microscopic parity or alternative protection, cosmological production and retention remain open. |

## 1. One model with a protected case and controls

Use natural units $\hbar=c=1$. The model has a heavier real scalar of pole mass $M$, a lighter one of mass $m>0$, and a massless scalar $\chi$ representing an even radiation channel. Gravitational interactions are outside the rate calculation. In the field basis $B,R,\chi$, choose canonical kinetic terms and
$$
\mathcal L_{\rm int}
=-\frac{g}{2}BR^2-\frac{y}{2}B\chi^2
-\frac{\kappa}{2!2!}BR^2\chi^2-\mu^2BR .
$$
Here $g,y$ have dimensions of energy, $\kappa$ of inverse energy, and $\mu^2$ of energy squared. The interaction expansion assumes a stable vacuum around the chosen renormalized fields and an EFT cutoff above the comparison range. Stabilizing operators can be chosen consistent with the reference symmetry. Pole masses and the displayed couplings are renormalized input parameters. The small set of vertices defines the rate comparison at leading order. $\chi$ has no assumed Standard Model identity or observational coupling.

At $\mu^2=0$, the model has exact $R\mapsto-R$ symmetry with $B$ and $\chi$ even. The parent is prepared at rest. The model admits $B\to RR$, $B\to RR\chi\chi$, and the competing $B\to\chi\chi$ when phase space and the associated couplings permit them. A single odd $R$ and any all-even companions cannot be produced from this parent. For fixed $m$, the lightest admissible odd companion must have mass at least $m$ if the stated spectrum is complete. An initially odd parent could produce one odd remnant plus even radiation, with a different formation history. These are selection rules of the specified model. An application to gravitational remnants would need an independently established physical sector, such as a realizable discrete gauge charge, with the appropriate production-side charge ledger. [Symmetry and gravity](REFERENCES.md#symmetry-and-gravity)

The reference $R$ is the lightest odd excitation. Parity and energy–momentum conservation then protect it from any isolated decay that would destroy or degrade it. Adding outgoing radiation to an on-shell $R$ of the same mass cannot carry positive energy while conserving its original four-momentum. This proof assumes the spectrum, including absence of a lighter odd bound state, and covers the isolated state. A pair of odd remnants is even and can annihilate if they later meet. Isolated stability is therefore distinct from population retention under collisions.

The mixing control explicitly breaks the **global** parity of the comparison EFT. It supplies no scheme for breaking an exact gauge constraint. In the broken model,
$$
B=\cos\theta H-\sin\theta L,\qquad R=\sin\theta H+\cos\theta L,
\qquad \mu^2=(M^2-m^2)\sin\theta\cos\theta .
$$
The diagonal entries of the mass matrix are chosen so the physical masses remain $M$ and $m$ as the breaking parameter is varied. This compares a family of fixed models. It is not a time-dependent change of the Hamiltonian during a decay. Both the pair vertex and the four-body contact coefficient for the heavy eigenstate acquire the factor $\cos\theta(1-3\sin^2\theta)$. The light-field coupling $yB\chi^2/2$ gives $y\cos\theta$ for $H$ and $-y\sin\theta$ for $L$. Thus the remnant width is inherited from the same bright-channel coupling competing with production. No independent light-state decay amplitude is assigned at this order. A parity-violating direct $L\chi^2$ counterterm or other UV couplings could change the relation, so it is a specified leading matching choice. Exact symmetry in the reference theory protects the zero at higher orders if the full regulated theory and spectrum respect it.

### Model controls and verdicts

| Control | Production at retained order | Isolation verdict |
|---|---|---|
| $M\le2m$, nonzero couplings | Pair phase space is closed or has zero measure at equality. | The candidate can remain exactly protected under the reference symmetry and spectrum. |
| $M>2m$, both production vertices removed | Zero in the retained nongravitating EFT even though kinematics allows a pair. | Protection alone supplies no formation amplitude. |
| $M>2m$, pair vertex present, exact parity and lightest odd $R$ | Positive production. | Exactly protected under the stated assumptions. |
| Same model parameters with nonzero weak mixing | Positive production, almost unchanged for tiny $\theta$. | Metastable if the inclusive width is sufficiently small. Larger mixing in the benchmark gives short survival. |
| Add one odd field $Q$ and the even trilinear $hRQ\chi$ | Ordinary pair production remains a possible source. | If $m_Q<m_R$, the isolated $R$ can decay to $Q\chi$ despite exact parity. The actual surviving odd species would have to be identified. |

The auxiliary $Q$ control deliberately changes the spectrum. In that case the tree width to distinct particles is $h^2(1-m_Q^2/m_R^2)/(16\pi m_R)$ above threshold. It is $6.0321\times10^{-6}E_{Pl}$ for $(m_R,m_Q,h)=(0.35,0.30,0.02)$ in Planck units, and zero for $m_Q=0.40$ at the same coupling. It tests the necessity of the **lightest** assumption without breaking the symmetry.

## 2. Capture rates and energy spectra

Phase 2 used prescribed open-channel widths for a unitary scattering comparison. Phase 3 computes production and competing partial rates directly from the displayed interactions. With $f=\cos\theta(1-3\sin^2\theta)$, the leading two-body results are
$$
\Gamma_{H\to LL}
=\frac{g^2f^2}{32\pi M}\sqrt{1-\frac{4m^2}{M^2}},\quad M>2m,
\qquad
\Gamma_{H\to\chi\chi}=\frac{y^2\cos^2\theta}{32\pi M}.
$$
The first rate is exactly zero at and below its ordinary phase-space threshold in this approximation. The four-body contact rate is
$$
\Gamma_{H\to LL\chi\chi}
=\frac{\kappa^2 f^2}{2M\,2!\,2!}\Phi_4(M;m,m,0,0).
$$
The measure $\Phi_4$ is for labeled momenta before identical-particle factors. For $s=(p_{L_1}+p_{L_2})^2$ and $t=(p_{\chi_1}+p_{\chi_2})^2$, factorization gives
$$
\Phi_4=\frac{1}{(2\pi)^2}\int_{4m^2}^{M^2}ds
\int_0^{(M-\sqrt s)^2}dt\,
\Phi_2(M;\sqrt s,\sqrt t)
\Phi_2(\sqrt s;m,m)\Phi_2(\sqrt t;0,0),
$$
with $\Phi_2(M;a,b)=\sqrt{[M^2-(a+b)^2][M^2-(a-b)^2]}/(8\pi M^2)$ on the open domain. Both $L$ particles must be present in either production channel. The reported branching ratio at production is
$$
B_R=\frac{\Gamma_{LL}+\Gamma_{LL\chi\chi}}
{\Gamma_{LL}+\Gamma_{LL\chi\chi}+\Gamma_{\chi\chi}} .
$$

This ratio is inclusive in $X=\varnothing,\chi\chi$ at the specified Born order, which keeps amplitudes with one production or decay vertex. It is not an all-orders inclusive QFT calculation. Exchange diagrams, multi-vertex corrections, real and virtual gravitational effects, other species, and extra cuts would have to be included in a matched theory. In the mixing control $L$ is a resonance. Production and subsequent isolated decay are separated in a narrow-width approximation. The model's $B$ is a stipulated endpoint precursor. The rate is conditional on preparing it and does not compute how Hawking evolution populates it. [Decay normalization and invariant phase space](REFERENCES.md#decay-kinematics-and-normalization)

At $M=20$ μg, $m=0.35m_{Pl}=7.61752$ μg, $g/E_{Pl}=0.16$, $y/E_{Pl}=0.12$, and $\kappa E_{Pl}=0.50$, the exact-parity benchmark gives:

| Observable | Computed value |
|---|---:|
| $\Gamma_{B\to RR}/E_{Pl}$ | $1.79532\times10^{-4}$ |
| $\Gamma_{B\to RR\chi\chi}/E_{Pl}$ | $1.89434\times10^{-11}$ |
| $\Gamma_{B\to\chi\chi}/E_{Pl}$ | $1.55876\times10^{-4}$ |
| $B_R$ per prepared parent at the retained order | 0.535266 |
| Two-body recoil of one remnant | $p/(m_Rc)=0.850498$ |
| Mean individual energy in the contact channel | $0.384873E_{Pl}$ |

The reference masses and Wilson coefficients are exploratory values. They were not chosen by fitting a threshold, remnant abundance or observation. The contact channel is small in this benchmark, so the two-body mode dominates the recoil population. A different hierarchy of Wilson coefficients changes that conclusion. In the two-body channel each remnant energy is $M/2$. For the four-body decay the two pair invariant masses fix $E_{LL}=(M^2+s-t)/(2M)$ and $p_{LL}=\sqrt{[M^2-(\sqrt s+\sqrt t)^2][M^2-(\sqrt s-\sqrt t)^2]}/(2M)$. The energy of either remnant is uniformly distributed at fixed $(s,t)$ between $E_{LL}/2\pm p_{LL}\sqrt{1-4m^2/s}/2$ for the scalar contact amplitude. Quadrature integrates those angular bin weights. Four-momentum is conserved in every bin's underlying phase space. A dimensionless recoil of 0.85 at formation by itself supplies no cold-dark-matter verdict. That requires cosmological redshifting and a production distribution.

The quadrature recovers the massless analytic result $\Phi_4(M;0,0,0,0)=M^4/[24(4\pi)^5]$ and is stable under refinement. Near the $2m$ threshold with $m>0$, the two-body rate scales with the square root of the excess energy for fixed $g$. For the contact channel the available excess $\delta=M-2m$ gives $ds\sim\delta$, $dt\sim\delta^2$, the heavy-pair velocity contributes $\delta^{1/2}$ and the outer pair momentum gives $\delta$. Therefore $\Phi_4\sim\delta^{9/2}$, in agreement with numerical slope 4.49993. This is continuous suppression on the open side of a kinematic threshold. [Numerical results](results.txt)

## 3. Lifetime from the shared radiative vertex

In the broken model the leading positive light-pair width of an isolated remnant is
$$
\Gamma_{L\to\chi\chi}=\frac{y^2\sin^2\theta}{32\pi m},
\qquad
\frac{\Gamma_{L\to\chi\chi}}{\Gamma_{H\to\chi\chi}}=\frac{M}{m}\tan^2\theta .
$$
Larger $y$ both increases competition against remnant production and increases the isolated inherited width at fixed mixing. At $\theta=0$ and the benchmark pair coupling, keeping $B_R\ge 0.5$ would require $|y|\le0.128784E_{Pl}$ in the retained model. Suppression via small mixing can leave substantial production because the pair vertex remains finite as $\theta\to0$. This is a joint production-and-lifetime control, with the cause of the small breaking parameter left unspecified.

For a narrow state evolving in its own proper time, the 90% survival target at 13.8 Gyr is $\Gamma\le1.59243\times10^{-34}$ eV under the exponential approximation. With the benchmark $y,m$ this means $|\theta|\lesssim5.64540\times10^{-30}$ and $|\mu^2|\lesssim4.07564\times10^{-30}E_{Pl}^2$ if the inherited light-pair width is the entire width. An additional positive-rate channel can tighten the target and matching corrections can change the partial rate. The tiny mixing is a conditional number for the chosen $y,m$, rather than a universal requirement. At ten times this mixing, the expected survivors per prepared parent fall from $0.96348$ to $2.84\times10^{-5}$ with the production branching ratio essentially unchanged. The numbers neglect redshift, time dilation along a cosmological trajectory, remnant annihilation and all other population effects. [Lifetime reference](REFERENCES.md#decay-kinematics-and-normalization)

## 4. What QTPEP would have to add

The model already exhibits three distinguishable mechanisms: a symmetry zero, a two-body phase-space edge, and an isolated small but nonzero width. These outcomes can be explained by the explicitly specified spectrum and couplings. An independent quantum transition power exclusion would need an on-shell kinematically open channel of the same physical theory, an independently justified bound on its necessary transfer power, and a distinct prediction that its inclusive amplitude vanishes. An experimentally observed positive rate for an event whose independently verified required power exceeds an assigned cap would refute that cap. Lean proves the corresponding implication for the abstract ExactMaximum predicate. [Phase 1 cap definitions](../PHASE1.md)

The explicit bright channel supplies a diagnostic. At the reference $M$, the assigned whole-event power changes from $0.918934P_{Pl}$ to $0.0918934P_{Pl}$ when the same decay is assigned $t_{Pl}$ or $10t_{Pl}$. A cap at $0.1P_{Pl}$ switches its verdict while the amplitude calculated from $y$ is unchanged. For remnant-pair production, the excess energy over the pairs' rest energies is only $0.218934E_{Pl}$, a different ledger from the whole release. A cap on this quantity would need its own event and resource definition. Neither assigned clock is a necessary duration in this EFT, and a lifetime inferred from the same width would be circular as a proposed independent cutoff. Two channels assigned the same full energy and duration necessarily get the same C-gate verdict even if their parity quantum numbers differ.

**Open physics.** The next discriminating calculation would supply a gravitational preparation or controlled analog that actually populates the precursor sector, and establish the protective spectrum in the same theory. A proposed single neutral remnant near the 20 μg parent mass needs a production and protection mechanism beyond this even-parent, lightest-odd pair model. The Planck regime, quantum gravity matching and the potential formation mass distribution all remain undetermined. The independent [Hawking recollapse investigation on main](https://github.com/artkashin/hawking-upper-limit/issues/4) addresses energy returning to a localized state, with different hypotheses from the charge-protected benchmark.

## Reproduce

From the repository's `quantum-transition-exclusion` directory, with Python 3.11 or later:

```bash
python3 -m pip install -r phase3/requirements.txt
python3 -W error -m phase3.experiments
python3 -W error -m unittest phase3.test_model -v
python3 -W error -m phase3.plots
python3 phase3/verify_lean.py
```

[Production and survival figure](plots/production-and-survival.png) · [Experiment output](results.txt) · [Lean statements](Phase3.lean) · [Verification record](verification.txt) · [Sources](REFERENCES.md). Lean checks exact parity, symbolic energy inequalities, stability under the Phase 2 transition hypotheses and the abstract gate. The continuum integral, analytic widths and cosmological comparison are separate derivations and numerical results.
