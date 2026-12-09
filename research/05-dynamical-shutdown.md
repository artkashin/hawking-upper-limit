# Dynamical evolution and endpoint tests

## Prescribed ray maps

All six comparisons cover a finite active interval, with affine asymptotes. We vary the peeling history directly, integrate log p'=-integral kappa du, then integrate p'. The dimensionless amplitude and duration are illustrative. No mass scale or discrete physics is selected. An exactly affine late branch in these examples is a property of the specified profile, not a consequence of evaporation equations.

| Scenario | Geometry encoded by the ray map | Result |
|---|---|---|
| Increasing peeling | Smooth ramp followed by switch-off to define an out basis | Positive derivative during rise reinforces thermal-sign flux; nonzero full spectrum |
| Saturating peeling | Rise and finite constant plateau, then switch-off | Constant plateau flux, nonthermal full spectrum including both edges. An infinite plateau would give flux indefinitely and require a rate or wave packets, not a finite total spectrum. |
| Rapidly decreasing peeling | Fall over 0.3 time units after a plateau | Strong negative pulse and positive total energy. Nonzero soft and finite-frequency spectrum |
| Finite-duration evaporation | Two stages of rise and a final return to kappa=0 | Exactly affine late ray map by construction; full history emits particles |
| Transition to stationary remnant proxy | Smooth approach to a constant positive p' and preserved redshift | Late local vacuum flux; full history emits. The model describes a stationary ray map with finite redshift, not a static mass or trapped region. An ordinary stationary horizon with regular collapse-state boundary conditions can continue to radiate. |
| Transition to horizonless geometry | Positive and negative peeling make the final slope equal the initial slope | No permanent acceleration horizon; leading 1/omega coefficient vanishes, and softer-mode and finite-frequency counts are nonzero. All six finite numerical maps actually have affine, horizonless asymptotes. The distinguishing condition here is return to the original slope. |

The additional Möbius-segment map is exactly flux-free on 1<=u<=3 despite kappa>0 and epsilon=1/2 there. It has nonzero in/out spectrum from the complete history. The normalized, rectangular out-band packets are projected from the complex beta coefficients before squaring. A packet centered inside the zero-flux interval can have positive occupation, because its temporal support extends beyond the interval. This is not evidence that a hypothetical local particle counter clicks there or that the interval itself creates the particles.

## Reduced self-consistency

Let C=hbar/(48 pi), E(u) be the reduced energy and impose E'=-F with F=C(kappa²+2 kappa'). This enforces energy balance without a horizon equation. It can be rewritten as

    (E+2 C kappa)' = -C kappa².

Any admissible prescribed ray history defines an E by quadrature (up to an integration constant). Consequently the balance law alone cannot select shutdown. To demonstrate dynamics rather than prescribe kappa, solve the energy-balance closure E=E(kappa) and recover p jointly via (log p')'=-kappa. This yields

    [E_kappa + 2 C] kappa' = -C kappa²,
    F = C kappa² E_kappa/(E_kappa+2 C).

These are reduced model closures, not a derivation of the state law or semiclassical Einstein/dilaton field equations.

- **Linear positive closure** E=a*kappa with a>0. Then kappa(u)=kappa0/[1+C*kappa0*u/(a+2 C)], and the flux remains positive at every finite u. It decays to zero asymptotically. Adding an arbitrary constant to E leaves the dynamics unchanged, so energy balance predicts no selected positive remnant mass.
- **Inverse closure** E=lambda/kappa, chosen as a toy analogy with an adiabatic inverse-mass relation. On the branch E_kappa+2 C<0 the peeling rate increases and flux stays positive. The denominator vanishes at kappa=sqrt(lambda/(2 C)), making the reduced law singular, not flux-free. Indeed E+2 C kappa has a minimum there and the decreasing effective energy law cannot continue smoothly through that minimum at nonzero kappa. Numerics stop 2% short of the magnitude of the 2 C term in the denominator criterion. This stopping event is a diagnostic near failure, not a physical endpoint rule.
- **Flat-energy closure** E=constant. The solution with positive initial kappa is exactly the Möbius branch kappa'=-kappa²/2, and flux is exactly zero for the modeled interval. That outcome follows from the additional assumption that the only retained energy coordinate is constant for all kappa. A global continuation into the past has a pole for this solution. The calculation does not derive matching from a radiating phase or forbid every global particle amplitude.

For a regular closure with E_kappa+2 C finite and bounded away from zero near kappa=0, the right-hand side is locally Lipschitz and vanishes quadratically near zero. Uniqueness prevents an initially positive kappa from reaching the zero equilibrium at finite u on that regular branch. There can be isolated F=0 at nonzero kappa where E_kappa=0. Persistent flux-free evolution at nonzero kappa requires a flat-energy interval along the trajectory or different dynamical variables/assumptions. This is a reduced-model statement, not a theorem about full backreaction.

## Physical interpretation

The chiral stress tensor is exact for the specified conformal model and state. A self-consistent four-dimensional calculation needs a renormalized state-dependent stress tensor with angular propagation and a causal geometry determined by field equations; stress fluctuations and near-endpoint control must also be assessed. The reduced closures and prescribed mirror histories fulfill balance and ray transport, but they supply none of that geometric dynamics. A two-dimensional dynamical model with an independently defined boundary action can realize a specific zero-flux endpoint [P7], and other actions yield different evolution [P8,R15]. These are physically meaningful model results. Transferring one to Schwarzschild evaporation requires demonstrating its boundary dynamics and completeness in the physical problem.
