# Phase 24 — kickoff: nonlinear 4D backreaction and re-trapping

Status: preliminary analytical control only. [Issue #5](https://github.com/artkashin/hawking-upper-limit/issues/5).

Primary source: Lowe & Thorlacius, [arXiv:2612.39598v1](https://arxiv.org/html/2612.39598v1), Eqs. 11, 43, 53, 54 and Table 7. Earlier 4D work [arXiv:2605.00780](https://arxiv.org/abs/2605.00780).

## Local sign lemma (conditional, not a quantum-particle result)

In a regular double-null patch with positive areal radius, take an outer future marginal curve u=h(v), where r_v=0, r_u<0 and r_uv<0. Assume the latter two signs throughout a neighborhood of the curve. Integration in u yields r_v(u,v)>0 when u<h(v) and r_v(u,v)<0 when u>h(v). If h has a strict local maximum at v*, choose u below that maximum but above h at two nearby points on opposite sides of v*. Along the outgoing ray at this u, the sign of r_v at those three sample points is -, +, -. By continuity there are at least two sign-changing transitions; in a neighborhood with strictly monotone flanks there is exactly one crossing on each. The ingoing derivative is negative, so the final local region is future trapped. The argument does not imply a globally new trapped region, stability, a quantum particle trajectory, an event horizon, or escape to infinity.

For the prescribed local metric ds²=-du dv+r² dΩ², r=20−2u−uv−v³/3, the horizon h(v)=−v² and ray u=−1/4 have exact crossings v=±1/2. All conditions hold on the tested patch, not globally. This metric is NOT asserted to solve the source's effective field equations. The same sign control distinguishes a monotone marginal curve, which has no second crossing in the tested direction.

## First check (25 December 2026)

Run from repository root:

    python -m experiments.phase24_local_control --self-test
    python -m experiments.phase24_local_control

Observed with Python 3.12.16: five unit tests passed (exact double crossing, horizon turnaround, monotone control, ray above maximum, source arithmetic). For the selected ray the outgoing signs at v=-1,0,1 are -, +, - while the ingoing signs are -, -, -.

Using only the published D0=-60 and p_c≈0.87616 gives Mcrit≈6.786706 and critical radius≈13.573412 (Planck conventions of the source). Eq. 54 gives leading minimum radius≈14.075412. Table 7's reported fitted minima vary by about 0.01558% across its three runs. These are arithmetic cross-checks, not an independent replication of the field equations.

## Next gate

- Reconstruct the higher derivative equations, characteristic constraints and initial data, and seek original code/data.
- Run a convergent independent nonlinear double-null calculation, track rays and energy accounting through the first horizon minimum, then compare the reported asymptotic luminosity and continued branch.
- Record validity of truncation and the extra higher-derivative mode before interpreting any threshold.
- Prove the elementary conditional sign lemma in Lean; no Lean verification has been performed yet.
- Keep the distinction between local recapture, eternal localization, and exact absence of all mass-reducing transition amplitudes. Nothing here establishes a subcritical stable mass interval.
