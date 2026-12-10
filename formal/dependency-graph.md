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

## Creation_Budget

- `creation_energy_boundary` ← no named project theorem · Model labels `POWER_CREATION_RESOURCE`, `SI_DEFINITIONS`
- `creation_energy_budget_iff` ← no named project theorem · Model labels `POWER_CREATION_RESOURCE`, `SI_DEFINITIONS`
- `power_activation_constant` ← `power_budget_iff` · Model labels `POWER_CREATION_RESOURCE`
- `power_activation_decreasing` ← `power_boundary_value`, `power_budget_iff` · Model labels `POWER_CREATION_RESOURCE`
- `power_activation_increasing` ← `power_boundary_value`, `power_budget_iff` · Model labels `POWER_CREATION_RESOURCE`
- `power_boundary_unique` ← `power_boundary_value` · Model labels `POWER_CREATION_RESOURCE`
- `power_boundary_value` ← no named project theorem · Model labels `POWER_CREATION_RESOURCE`
- `power_budget_iff` ← no named project theorem · Model labels `POWER_CREATION_RESOURCE`
- `power_gate_absorption_reactivation` ← `absorbed_energy_can_reactivate`, `power_gate_model` · Model labels `POWER_CREATION_RESOURCE`, `STRICT_BUDGET`, `DYNAMICAL_REALIZATION`, `RELATIVISTIC_CONSERVATION`, `COUPLINGS`
- `power_gate_model` ← `power_activation_increasing` · Model labels `POWER_CREATION_RESOURCE`, `STRICT_BUDGET`, `DYNAMICAL_REALIZATION`

## History_Resources

- `candidate_cost_glb` ← no named project theorem · Model labels `UNIVERSAL_HISTORY_FLOOR`, `NEAR_INFIMUM`
- `necessary_floor_limits_all_channels` ← `universal_floor_strict_exclusion` · Model labels `UNIVERSAL_HISTORY_FLOOR`, `STRICT_BUDGET`
- `nonstrict_budget_requires_boundary_analysis` ← no named project theorem · Model labels `UNIVERSAL_HISTORY_FLOOR`
- `off_resonant_effective_coupling_nonzero` ← no named project theorem · Model labels none
- `recoil_output_cost_approaches_zero` ← `conservation_allows_soft_photon`, `photon_recoil` · Model labels `RELATIVISTIC_CONSERVATION`
- `same_soft_history_space_distinct_floors` ← `recoil_output_cost_approaches_zero` · Model labels `RELATIVISTIC_CONSERVATION`
- `shifted_cost_has_positive_infimum` ← no named project theorem · Model labels none
- `soft_cost_does_not_determine_rate` ← no named project theorem · Model labels none
- `strict_budget_iff_floor` ← no named project theorem · Model labels `UNIVERSAL_HISTORY_FLOOR`, `STRICT_BUDGET`, `NEAR_INFIMUM`
- `support_exact_gate_needs_boundary_rule` ← `universal_floor_strict_exclusion` · Model labels none
- `universal_floor_strict_exclusion` ← no named project theorem · Model labels `UNIVERSAL_HISTORY_FLOOR`, `STRICT_BUDGET`

## Creation_Action

- `action_floor_with_deadline` ← no named project theorem · Model labels `PEELING_DEADLINE`
- `arbitrarily_small_rotation_action` ← no named project theorem · Model labels `ROTATION_MODEL`
- `dimensionless_action_budget_iff` ← no named project theorem · Model labels `PEELING_DEADLINE`, `STRICT_BUDGET`
- `duration_can_trade_for_energy` ← no named project theorem · Model labels none
- `hawking_action_identity` ← no named project theorem · Model labels `SI_DEFINITIONS`
- `hawking_action_planck_units` ← `hawking_action_identity` · Model labels `SI_DEFINITIONS`

## Creation_Invariance

- `bounded_power_can_stay_positive` ← no named project theorem · Model labels none
- `curvature_boundary_iff` ← no named project theorem · Model labels none
- `finite_quantum_cap_allows_collective_budget` ← no named project theorem · Model labels none
- `no_observer_energy_ceiling` ← no named project theorem · Model labels `LORENTZ_KINEMATICS`
- `opposite_photon_invariant_unbounded` ← no named project theorem · Model labels `LORENTZ_KINEMATICS`
- `opposite_photon_invariant_under_boost` ← no named project theorem · Model labels `LORENTZ_KINEMATICS`

## Configuration_Accessibility

- `admissibility_does_not_imply_accessibility` ← `reach_preserves_sector` · Model labels `CONFIGURATION_REACHABILITY`
- `classical_disconnection_does_not_fix_quantum_coupling` ← `reach_preserves_sector` · Model labels `CONFIGURATION_CLASSICAL_QUANTUM_MODELS`
- `configuration_path_can_leave_and_return` ← no named project theorem · Model labels `CONFIGURATION_REACHABILITY`
- `conserved_label_sector` ← no named project theorem · Model labels `CONFIGURATION_REACHABILITY`, `CONFIGURATION_CONSERVED_SECTOR`
- `external_step_can_break_spontaneous_protection` ← `reach_preserves_sector` · Model labels `CONFIGURATION_REACHABILITY`
- `invariant_sector_excludes_radiation` ← `reach_preserves_sector` · Model labels `CONFIGURATION_REACHABILITY`, `CONFIGURATION_CONSERVED_SECTOR`
- `lower_mass_can_exist_in_another_sector` ← `invariant_sector_excludes_radiation` · Model labels `CONFIGURATION_REACHABILITY`
- `physical_reach_admissible` ← `reach_preserves_sector` · Model labels `CONFIGURATION_REACHABILITY`
- `reach_preserves_sector` ← no named project theorem · Model labels `CONFIGURATION_REACHABILITY`
- `same_charge_can_reach_radiation` ← no named project theorem · Model labels `CONFIGURATION_REACHABILITY`
- `strict_budget_excludes_reachable_radiation` ← `universal_floor_strict_exclusion` · Model labels `CONFIGURATION_REACHABILITY`, `UNIVERSAL_HISTORY_FLOOR`, `STRICT_BUDGET`
- `strict_local_minimum_can_have_lower_state` ← no named project theorem · Model labels none

## Configuration_Spectra

- `cavity_channel_iff_ground_mode_fits` ← `cavity_lowest_mode` · Model labels `CAVITY_DIRICHLET_MODELS`
- `cavity_length_crossing` ← `cavity_channel_iff_ground_mode_fits` · Model labels `CAVITY_DIRICHLET_MODELS`
- `cavity_lowest_mode` ← no named project theorem · Model labels `CAVITY_DIRICHLET_MODELS`
- `dispersion_propagating_iff` ← no named project theorem · Model labels `GUIDE_HARMONIC_MODE`
- `driven_flux_continuous` ← no named project theorem · Model labels `GUIDE_HARMONIC_MODE`
- `driven_flux_positive_iff` ← `dispersion_propagating_iff`, `driven_flux_zero_below` · Model labels `GUIDE_HARMONIC_MODE`
- `driven_flux_zero_below` ← no named project theorem · Model labels `GUIDE_HARMONIC_MODE`
- `no_flux_mode_at_massive_threshold` ← `dispersion_propagating_iff` · Model labels `GUIDE_HARMONIC_MODE`
- `opening_after_frequency_change` ← `waveguide_reachability_crossing` · Model labels `GUIDE_HARMONIC_MODE`
- `positive_frequency_massless_bypass` ← `dispersion_propagating_iff` · Model labels `GUIDE_HARMONIC_MODE`
- `positive_mode_without_coupling_gives_zero` ← no named project theorem · Model labels `CAVITY_DIRICHLET_MODELS`
- `positive_spectral_gap_still_allows_channel` ← `cavity_lowest_mode` · Model labels `CAVITY_DIRICHLET_MODELS`
- `robin_bound_mode_iff` ← no named project theorem · Model labels `ROBIN_HALF_LINE`
- `robin_no_normalizable_exponential_at_edge` ← no named project theorem · Model labels `ROBIN_HALF_LINE`
- `waveguide_reachability_crossing` ← `dispersion_propagating_iff`, `reach_preserves_sector` · Model labels `GUIDE_HARMONIC_MODE`

## Configuration_Scaling

- `horizon_sign_on_radial_null_equation` ← no named project theorem · Model labels `SCHWARZSCHILD_CLASSICAL_RADIAL`
- `scaled_frequency_realizable_at_every_radius` ← no named project theorem · Model labels `SCHWARZSCHILD_CLASSICAL_RADIAL`
- `schwarzschild_lapse_rescaling` ← no named project theorem · Model labels `SCHWARZSCHILD_CLASSICAL_RADIAL`
- `schwarzschild_maxwell_rescaling` ← `schwarzschild_lapse_rescaling` · Model labels `SCHWARZSCHILD_CLASSICAL_RADIAL`

## Configuration_Binding

- `gaussian_binding_energy_square` ← no named project theorem · Model labels `NEWTONIAN_VARIATIONAL_BINDING`
- `gaussian_binding_minimum` ← `gaussian_binding_energy_square` · Model labels `NEWTONIAN_VARIATIONAL_BINDING`
- `nonzero_equilibrium_iff_square` ← no named project theorem · Model labels `CONFIGURATION_GRADIENT_FLOW`
- `pitchfork_broken_branch_lowers_energy` ← no named project theorem · Model labels `CONFIGURATION_GRADIENT_FLOW`
- `pitchfork_nonzero_equilibria` ← `nonzero_equilibrium_iff_square` · Model labels `CONFIGURATION_GRADIENT_FLOW`
- `pitchfork_origin_linearization` ← no named project theorem · Model labels `CONFIGURATION_GRADIENT_FLOW`
- `pitchfork_origin_stable_energy` ← no named project theorem · Model labels `CONFIGURATION_GRADIENT_FLOW`
- `self_gravity_dilation_virial` ← no named project theorem · Model labels `NEWTONIAN_VARIATIONAL_BINDING`
