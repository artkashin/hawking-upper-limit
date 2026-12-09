# Theorem and assumption dependencies

An arrow runs from an input to a consequence. The group diagram uses
model labels. The per-theorem list shows direct references to named
project theorems in the checked Lean type or proof term.

```mermaid
flowchart TD
    gap["Conditional geometric gap"] --> support["Geometric support"]
    support --> over["Overshoot"]
    gate["All-channel gate"] --> stable["Stable interval and reactivation"]
    floor["Uniform necessary resource floor"] --> exclusion["All-history exclusion"]
    kernel["Specified uniform kernel"] --> entry["Terminal CDFs"]
    marks["Mass support"] --> moments["Moment bounds"]
```

The axiom audit is separate from the model assumptions. Theorem binders
and all direct project definitions are in [theorem-inventory.json](theorem-inventory.json).
The inventory retains the standard Lean foundational dependencies for each theorem.

## Foundations

- `photonEnergy_pos` ← no named project theorem · Model labels `SI_DEFINITIONS`
- `restEnergy_pos` ← no named project theorem · Model labels `SI_DEFINITIONS`
- `schwarzschildRadius_pos` ← no named project theorem · Model labels `SI_DEFINITIONS`

## Recoil

- `balanced_beats_single_cap` ← no named project theorem · Model labels `RELATIVISTIC_CONSERVATION`, `SI_DEFINITIONS`
- `balanced_energy` ← no named project theorem · Model labels `RELATIVISTIC_CONSERVATION`, `SI_DEFINITIONS`
- `conservation_allows_soft_photon` ← `restEnergy_pos` · Model labels `RELATIVISTIC_CONSERVATION`, `SI_DEFINITIONS`
- `photon_recoil` ← no named project theorem · Model labels `RELATIVISTIC_CONSERVATION`, `SI_DEFINITIONS`
- `recoil_bounds` ← `photon_recoil` · Model labels `RELATIVISTIC_CONSERVATION`, `SI_DEFINITIONS`
- `recoil_zero_daughter` ← `photon_recoil` · Model labels `RELATIVISTIC_CONSERVATION`, `SI_DEFINITIONS`

## Geometry

- `balanced_boundary_requires_zero` ← no named project theorem · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `balanced_support_iff` ← no named project theorem · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `geometric_balanced_critical` ← no named project theorem · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `geometric_balanced_supported` ← `balanced_support_iff`, `geometric_balanced_critical`, `square_threshold` · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `geometric_gap_units` ← no named project theorem · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `geometric_minimum` ← `schwarzschildRadius_pos` · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `geometric_single_critical` ← no named project theorem · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `geometric_single_supported` ← `geometric_single_critical`, `single_support_iff`, `square_threshold` · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `single_boundary_requires_zero` ← no named project theorem · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `single_support_iff` ← no named project theorem · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `square_threshold` ← no named project theorem · Model labels `SI_DEFINITIONS`, `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`

## Overshoot

- `arbitrary_positive_subcritical_daughter` ← `square_threshold` · Model labels `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `gap_daughter_bound` ← no named project theorem · Model labels `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `no_positive_daughter_floor` ← `arbitrary_positive_subcritical_daughter` · Model labels `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`
- `overshoot_below_gate` ← `gap_daughter_bound` · Model labels `GEOMETRIC_GAP`, `RELATIVISTIC_CONSERVATION`

## Gate

- `arbitrarily_small_positive_suppression` ← no named project theorem · Model labels none
- `electromagnetic_silence_not_stable` ← no named project theorem · Model labels none
- `exponential_survival_is_positive` ← no named project theorem · Model labels none
- `finite_time_channel_closure` ← no named project theorem · Model labels none
- `hard_gate_model` ← no named project theorem · Model labels none
- `maximal_stable_mass` ← `stable_iff_subcritical` · Model labels `ALL_CHANNEL_GATE`
- `positive_rate_not_stable` ← no named project theorem · Model labels none
- `stable_iff_subcritical` ← no named project theorem · Model labels `ALL_CHANNEL_GATE`

## Resources

- `high_typical_resource_allows_low_history` ← no named project theorem · Model labels none
- `positive_average_does_not_exclude_small_transition` ← no named project theorem · Model labels none
- `resource_floor_excludes` ← no named project theorem · Model labels `RESOURCE_FLOOR`

## Projected

- `commuting_projection_iterate` ← no named project theorem · Model labels `PROJECTED_DYNAMICS`
- `outside_projection_unreachable` ← `commuting_projection_iterate` · Model labels `PROJECTED_DYNAMICS`

## Probability

- `collective_quantile` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `crossing_factorization` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `eventual_crossing` ← `geometric_survival_bound` · Model labels `UNIFORM_KERNEL`
- `first_entry_cdf_limit` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `fixed_fraction_has_distinct_endings` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `geometric_survival_bound` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `integrated_parent_independence` ← `crossing_factorization` · Model labels `UNIFORM_KERNEL`
- `mass_weighted_density` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `probability_integral` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `recoil_quantile` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `terminal_density_nonnegative` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `terminal_density_normalized` ← `probability_integral` · Model labels `UNIFORM_KERNEL`
- `terminal_mean` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `terminal_measure_total` ← `terminal_density_nonnegative`, `terminal_density_normalized` · Model labels `UNIFORM_KERNEL`
- `terminal_measure_zero_atom` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `terminal_zero_cdf` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `uniform_crossing_chance_bounded` ← no named project theorem · Model labels `UNIFORM_KERNEL`
- `uniform_first_hit_law` ← `eventual_crossing`, `first_entry_cdf_limit` · Model labels `UNIFORM_KERNEL`

## Population

- `balanced_mergers_can_straddle` ← no named project theorem · Model labels `RELATIVISTIC_CONSERVATION`
- `cm_remnant_invariant` ← no named project theorem · Model labels `RELATIVISTIC_CONSERVATION`
- `merger_strict_count_loss` ← no named project theorem · Model labels `POPULATION_UPDATE`
- `no_merging_fixed_population` ← `merger_strict_count_loss` · Model labels `POPULATION_UPDATE`

## Moments

- `effective_mass_bounds` ← `root_moment_cauchy`, `root_moment_nonneg` · Model labels `MARK_SUPPORT`
- `integral_product_cauchy` ← no named project theorem · Model labels none
- `measure_effective_lower` ← `integral_product_cauchy` · Model labels none
- `measure_effective_middle` ← `integral_product_cauchy` · Model labels none
- `measure_power_effective_le` ← no named project theorem · Model labels `MARK_SUPPORT`
- `measure_stronger_support_bound` ← no named project theorem · Model labels `MARK_SUPPORT`
- `root_moment_cauchy` ← no named project theorem · Model labels none
- `root_moment_nonneg` ← no named project theorem · Model labels none
- `stronger_support_bound` ← `root_moment_nonneg` · Model labels `MARK_SUPPORT`

## Gravity

- `holtsmark_rescale` ← no named project theorem · Model labels `GRAVITY_SCALE_FORMULA`
- `linear_tidal_density` ← no named project theorem · Model labels `GRAVITY_SCALE_FORMULA`
- `poisson_zero_mass` ← no named project theorem · Model labels none
- `quadratic_gravity_covariance` ← no named project theorem · Model labels `GRAVITY_SCALE_FORMULA`

## Inference

- `exact_different_maxima` ← no named project theorem · Model labels none
- `exact_matching_moments` ← no named project theorem · Model labels none
- `moments_do_not_determine_maximum` ← `exact_different_maxima`, `exact_matching_moments` · Model labels none
- `same_snapshot_distinct_gates` ← `hard_gate_model`, `stable_iff_subcritical` · Model labels none

## Consistency

- `absorbed_energy_can_reactivate` ← no named project theorem · Model labels `ALL_CHANNEL_GATE`, `COUPLINGS`, `RELATIVISTIC_CONSERVATION`
- `consistent_activation_with_positive_terminal` ← `arbitrary_positive_subcritical_daughter`, `inverse_gap_history_gate`, `stable_iff_subcritical` · Model labels `GEOMETRIC_GAP`, `DYNAMICAL_REALIZATION`
- `gate_allows_nongravitating_model` ← `hard_gate_model`, `stable_iff_subcritical` · Model labels none
- `inverse_gap_consistent_gate` ← `single_support_iff` · Model labels `GEOMETRIC_GAP`
- `inverse_gap_history_gate` ← `single_support_iff` · Model labels `GEOMETRIC_GAP`, `DYNAMICAL_REALIZATION`
