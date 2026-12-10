# Phase 17 numerical results

The experiments use natural/Planck units for relativistic kinematics and the corpuscular bookkeeping. The dimer and lead use hopping energy $J$ as their reference. All computed systems are specified comparison models. See the [physical assessment](../../research/52-collective-gravity-assessment.md) for what they establish.

```sh
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python -m experiments.collective_gravity
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
cd formal
python3 scripts/verify.py
```

[Diagnostics JSON](diagnostics.json) · [Verification record](verification.txt)

![Finite-size gaps and escape-channel diagnostics](collective-gravity.png)

| Experiment | Observable | Result |
|---|---|---|
| E01 | Massless pair with $E=1$ | Squared masses 0, 2 and 4 for angles 0, 90 and 180 degrees. The continuous-pair mass density integrates to 1. |
| E02 | Coulomb and radius controls | The sharp Coulomb coefficient is $4/\pi$ while the Gaussian estimate changes sign at 2. The heuristic gravitational radius extremum is a maximum. |
| E03 | Coefficient sensitivity | The sample assumptions give $N\alpha=0.25,0.5,3$ with all powers of $M$ unchanged. |
| E04 | Finite-count energy gaps and mode statistics | Compares exact tridiagonal levels, variance, depletion and two-mode entropy against the leading harmonic gaps. |
| E05 | Depletion, escape and current | Closed dimer maximum fractional depletion 0.14089. The inside-band source puts probability 0.99906 past the lead cut by $tJ=40$. A below-band real eigenstate has lead occupation 0.05681 and zero current. |
| E06 | Finite-size and tilt scans | At critical coupling the first gap decreases from 0.7908 to 0.2623 in units of $J$, over 16 to 512 particles. A tilted finite system retains an avoided-crossing gap. |
| E07 | Count and invariant mass | Two free quanta admit continuous invariant-mass support. A fixed-count interacting system changes the occupation of a selected mode. |
| E08 | Fragmentation | A bound parent relative to individual free particles still has a two-plus-two channel with excess 1.0; a decoupled comparator has the kinematically open channel and exact source survival. |
| E09 | Matched large-count amplitudes | Their squared coupling differs by $0.25/N^2$. The final $N=1$ source has zero versus full spectral overlap with the escape continuum in the two comparators. |

The lead calculation uses open-end lengths of 120 and 240 sites, evaluates
up to time 40 in 401 steps, and computes the exact infinite-lead source
amplitude by independent quadrature of the spectral measure. It checks
normalization, the time derivative of cumulative outside probability,
and the bond current. The maximum length discrepancy is about
$4.3\times10^{-15}$ in source amplitude, and the maximum error relative
to the infinite spectral result is about $2.4\times10^{-13}$. No fine
numerical gap or amplitude below a tolerance is classified as an exact
zero. Exact exclusions used in the controls come from the specified
coupling algebra or the spectral equations.
