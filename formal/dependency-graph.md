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

## Friedrichs_Scalar

- `ae_positive_energy` ← no named project theorem · Model labels `FRIEDRICHS_SCALAR_BAND`
- `exponential_edge_power_integrable_iff` ← no named project theorem · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `friedrichs_defect_strictAnti` ← `friedrichs_integral_antitone`, `friedrichs_nonnegative_gap_integrable` · Model labels `FRIEDRICHS_SCALAR_BAND`
- `friedrichs_density_integrable` ← no named project theorem · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `friedrichs_density_nonnegative` ← no named project theorem · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `friedrichs_edge_finite_iff` ← `ae_positive_energy`, `exponential_edge_power_integrable_iff`, `friedrichs_edge_integrable`, `friedrichs_edge_kernel` · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `friedrichs_edge_integrable` ← `ae_positive_energy`, `friedrichs_edge_kernel` · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `friedrichs_edge_kernel` ← no named project theorem · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `friedrichs_edge_norm_finite_iff` ← `ae_positive_energy`, `exponential_edge_power_integrable_iff` · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `friedrichs_edge_value` ← `ae_positive_energy`, `friedrichs_edge_kernel` · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `friedrichs_integral_antitone` ← `ae_positive_energy` · Model labels `FRIEDRICHS_SCALAR_BAND`
- `friedrichs_integral_continuous` ← `ae_positive_energy` · Model labels `FRIEDRICHS_SCALAR_BAND`
- `friedrichs_nonnegative_gap_integrable` ← `ae_positive_energy` · Model labels `FRIEDRICHS_SCALAR_BAND`
- `friedrichs_positive_gap_integrable` ← `ae_positive_energy` · Model labels `FRIEDRICHS_SCALAR_BAND`
- `friedrichs_positive_gap_norm_integrable` ← `ae_positive_energy` · Model labels `FRIEDRICHS_SCALAR_BAND`
- `friedrichs_residue_positive_and_le_one` ← `ae_positive_energy` · Model labels `FRIEDRICHS_SCALAR_BAND`
- `friedrichs_root_iff_strict_threshold` ← `friedrichs_defect_strictAnti`, `friedrichs_integral_antitone`, `friedrichs_integral_continuous`, `friedrichs_nonnegative_gap_integrable` · Model labels `FRIEDRICHS_SCALAR_BAND`
- `phase11_edge_norm_diverges` ← `friedrichs_edge_norm_finite_iff` · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `phase11_friedrichs_root` ← `friedrichs_density_nonnegative`, `friedrichs_edge_integrable`, `friedrichs_edge_value`, `friedrichs_root_iff_strict_threshold` · Model labels `FRIEDRICHS_EXPONENTIAL_EDGE`
- `positive_branch_between_two_defects` ← `friedrichs_defect_strictAnti`, `friedrichs_root_iff_strict_threshold` · Model labels `FRIEDRICHS_SCALAR_BAND`
- `real_below_gapless_edge_is_not_positive` ← no named project theorem · Model labels none

## Embedded_Protection

- `analytic_interval_zero_continues` ← no named project theorem · Model labels `ANALYTIC_PARAMETER_DOMAIN`
- `bright_dark_model` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`
- `embedded_tune_isolated` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`
- `fixed_dark_state_persists_under_sector_preserving_changes` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`
- `inclusive_nonnegative_channel_sum_zero` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`
- `independent_channels_kill_common_dark_state` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`
- `no_dark_eigenvector_after_mixing` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`
- `node_alone_does_not_match_discrete_equation` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`
- `removable_node_equation` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`
- `tuned_node_discrete_equation` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`
- `tuned_node_norm` ← no named project theorem · Model labels `BIC_ALL_CHANNEL_ROWS`

## Dressed_Reactivation

- `fixed_dynamics_reactivation_returns_lower_mass` ← `reach_preserves_sector` · Model labels `FIXED_POST_PULSE_DYNAMICS`
- `reactivation_example_energy_and_recoil` ← no named project theorem · Model labels `FIXED_POST_PULSE_DYNAMICS`, `RELATIVISTIC_CONSERVATION`

## Geometric_Reduction

- `continuous_constraint_cannot_flip` ← no named project theorem · Model labels `CONTINUOUS_COMPONENT_CONTROL`
- `gauge_invariant_decay_counterexample` ← no named project theorem · Model labels `PROJECTION_LIFTED_STEP`
- `rank_nonzero_fiber` ← no named project theorem · Model labels `SINGULAR_RANK_FAMILY`
- `rank_zero_fiber_nontrivial` ← no named project theorem · Model labels `SINGULAR_RANK_FAMILY`
- `reduced_invariance_excludes` ← `reach_preserves_sector`, `reduced_reach_projects` · Model labels `PROJECTION_LIFTED_STEP`
- `reduced_reach_lifts` ← no named project theorem · Model labels `PROJECTION_LIFTED_STEP`
- `reduced_reach_projects` ← no named project theorem · Model labels `PROJECTION_LIFTED_STEP`

## Geometric_Daughter_Support

- `continuous_family_soft_daughters` ← no named project theorem · Model labels `RELATIVISTIC_CONSERVATION`
- `equal_charge_rotation_counterexample` ← no named project theorem · Model labels `EQUAL_CHARGE_ROTATION`
- `same_label_balanced_daughter` ← no named project theorem · Model labels `RELATIVISTIC_CONSERVATION`
- `scalar_pair_invariant` ← no named project theorem · Model labels `ROTATIONAL_SCALAR_CONTROL`
- `scalar_pair_nontrivial` ← no named project theorem · Model labels `ROTATIONAL_SCALAR_CONTROL`
- `shared_sector_channel_infimum` ← no named project theorem · Model labels `COMMON_DAUGHTER_CHANNEL_SUPPORT`

## Normalizable_Mass_Family

- `countable_distinct_normalizable_eigenvalues` ← `countable_separated_family` · Model labels `SEPARABLE_SYMMETRIC_SPECTRUM`
- `countable_separated_family` ← no named project theorem · Model labels `SEPARABLE_SYMMETRIC_SPECTRUM`

## Geometric_Response_And_Reactivation

- `conservative_with_excitation` ← no named project theorem · Model labels `TWO_LEVEL_RESPONSE_SUPPORT`
- `fixed_prepared_step_reactivation` ← `reach_preserves_sector` · Model labels `FIXED_INCIDENT_FIELD_CHANNELS`
- `reactivation_same_total_energy` ← no named project theorem · Model labels `FIXED_INCIDENT_FIELD_CHANNELS`, `RELATIVISTIC_CONSERVATION`
- `subgap_support_empty` ← no named project theorem · Model labels `TWO_LEVEL_RESPONSE_SUPPORT`

## Continuous_Mass_Representation

- `atomless_mass_eigenprofile_zero` ← no named project theorem · Model labels `ATOMLESS_MASS_REPRESENTATION`
- `continuous_mass_window` ← no named project theorem · Model labels `ATOMLESS_MASS_REPRESENTATION`
- `mass_phase_preserves_window` ← no named project theorem · Model labels `UNIT_MODULUS_MASS_EVOLUTION`

## Inclusive_Analytic_Exclusion

- `inclusive_analytic_zero_extends` ← `analytic_interval_zero_continues`, `positive_weight_inclusive_zero_iff` · Model labels `POSITIVE_MEASURED_CHANNEL_WEIGHTS`, `COMMON_ANALYTIC_CHANNEL_FAMILY`
- `positive_weight_inclusive_zero_iff` ← no named project theorem · Model labels `POSITIVE_MEASURED_CHANNEL_WEIGHTS`

## Open_Channel_And_Soft_Controls

- `finite_soft_factor_zero_iff` ← no named project theorem · Model labels `LEADING_SOFT_FACTORIZATION`
- `scattering_closed_channel` ← `scattering_probability_balance` · Model labels `CAYLEY_TWO_CHANNEL_SCATTERING`
- `scattering_open_channel` ← no named project theorem · Model labels `CAYLEY_TWO_CHANNEL_SCATTERING`
- `scattering_probability_balance` ← no named project theorem · Model labels `CAYLEY_TWO_CHANNEL_SCATTERING`
- `soft_zero_leading_nonzero_remainder` ← no named project theorem · Model labels `LEADING_SOFT_FACTORIZATION`
- `square_root_boundary_support` ← no named project theorem · Model labels `SQUARE_ROOT_CHANNEL_EDGE`

## Single_Hamiltonian_Surface_Algebra

- `surface_edge_not_decaying` ← no named project theorem · Model labels `LOCAL_SURFACE_RECURRENCE`
- `surface_mode_below_bulk` ← no named project theorem · Model labels `LOCAL_SURFACE_RECURRENCE`
- `surface_mode_decay_iff` ← no named project theorem · Model labels `LOCAL_SURFACE_RECURRENCE`

## Gravitating_Dilutions

- `dilated_compactness` ← no named project theorem · Model labels `NEWTONIAN_GRAVITATIONAL_DILATION`
- `dilated_mass_radius_product` ← no named project theorem · Model labels `NEWTONIAN_GRAVITATIONAL_DILATION`
- `dilute_dilations_small_and_wide` ← no named project theorem · Model labels `NEWTONIAN_GRAVITATIONAL_DILATION`
- `unrestricted_dilations_unbounded` ← no named project theorem · Model labels `NEWTONIAN_GRAVITATIONAL_DILATION`

## Constrained_Branch_And_Spectral_Signs

- `constrained_turn_tangent` ← no named project theorem · Model labels `CHARGE_CONSTRAINED_TURN`
- `first_law_critical_points` ← no named project theorem · Model labels `CHARGE_CONSTRAINED_TURN`
- `fold_same_mass_and_charge_opposite_sign` ← no named project theorem · Model labels `MASS_AND_CHARGE_FOLD_CONTROL`
- `free_charge_emission_energy_forbidden` ← no named project theorem · Model labels `FREE_CHARGE_CARRIER_BUDGET`
- `negative_stiffness_growing_mode` ← no named project theorem · Model labels `LINEAR_STIFFNESS_MODE`

## Coupled_Instability_And_Radiation

- `boundary_detuning_strictMono` ← no named project theorem · Model labels `COUPLED_HALF_LINE_BOUND_MODE`
- `boundary_instability_before_radiation_edge` ← `boundary_detuning_strictMono` · Model labels `COUPLED_HALF_LINE_BOUND_MODE`
- `real_tail_no_stationary_current` ← no named project theorem · Model labels `REAL_STATIONARY_TAIL_CURRENT`

## Reduced_Localization_Counterexamples

- `spread_below_window_fraction` ← no named project theorem · Model labels `FIXED_NORM_SPREADING`
- `width_stationary_curvature_signs` ← no named project theorem · Model labels `CONSERVATIVE_GAUSSIAN_WIDTH`

## Quantum_Action_Scaling_And_Matching

- `cubic_relative_dilation` ← no named project theorem · Model labels `CLASSICAL_ACTION_WEIGHT_INPUT`
- `four_dimensional_action_weights` ← no named project theorem · Model labels `CLASSICAL_ACTION_WEIGHT_INPUT`
- `matched_log_independent_of_subtraction_scale` ← no named project theorem · Model labels `MATCHED_NONLOCAL_LOG`

## Perturbative_Metric_And_Truncation

- `close_metric_horizon_persists` ← `continuous_sign_bracket_has_root` · Model labels `EFT_HORIZON_C1_CONTROL`
- `close_metric_strictMono` ← no named project theorem · Model labels `EFT_HORIZON_C1_CONTROL`
- `continuous_sign_bracket_has_root` ← no named project theorem · Model labels `EFT_HORIZON_C1_CONTROL`
- `cubic_exact_roots_cannot_coincide` ← no named project theorem · Model labels `LOCAL_CUBIC_METRIC_COEFFICIENTS`
- `cubic_formal_double_root_mismatch` ← no named project theorem · Model labels `LOCAL_CUBIC_METRIC_COEFFICIENTS`
- `higher_derivative_extra_pole_identity` ← no named project theorem · Model labels `TRUNCATED_PROPAGATOR_RESUMMATION`

## Rg_Schemes_And_Uv_Counterexamples

- `areal_improvement_root_iff` ← no named project theorem · Model labels `RG_SCALE_SETTING_MODEL`
- `positive_pole_responses_match_then_differ` ← no named project theorem · Model labels `POSITIVE_MOMENT_MATCH_COUNTERMODEL`
- `saturating_improvement_always_root` ← `continuous_sign_bracket_has_root` · Model labels `RG_SCALE_SETTING_MODEL`

## Quantum_Spectral_And_Amplitude_Controls

- `controlled_perturbation_preserves_nonzero_amplitude` ← no named project theorem · Model labels `UNIFORM_AMPLITUDE_REMAINDER_BOUND`
- `odd_contact_root_iff` ← `continuous_sign_bracket_has_root` · Model labels `CONTACT_BOUND_MODE_DEFECT`
- `two_geometry_fibers_no_sharp_mass` ← `atomless_mass_eigenprofile_zero` · Model labels `PRODUCT_GEOMETRY_MASS_SPECTRA`

## Collective Invariant Mass

- `fixed_count_atomless_mass` ← `atomless_mass_eigenprofile_zero`, `continuous_mass_window` · Model labels `ON_SHELL_NULL_KINEMATICS`
- `fixed_pair_energy_mass_support` ← no named project theorem · Model labels `ON_SHELL_NULL_KINEMATICS`
- `two_null_sum_mass_squared` ← no named project theorem · Model labels `ON_SHELL_NULL_KINEMATICS`

## Conditional Corpuscular Scaling

- `assumed_critical_wavelength` ← no named project theorem · Model labels `CORPUSCULAR_BOOKKEEPING`
- `conditional_corpuscular_scaling` ← no named project theorem · Model labels `CORPUSCULAR_BOOKKEEPING`
- `critical_product_is_input` ← no named project theorem · Model labels `CORPUSCULAR_BOOKKEEPING`

## Radius And Variational Controls

- `negative_dilation_trial_unbounded` ← no named project theorem · Model labels `RADIUS_SELF_ENERGY_DIAGNOSTIC`
- `radius_diagnostic_strict_maximum` ← no named project theorem · Model labels `RADIUS_SELF_ENERGY_DIAGNOSTIC`

## Finite Mode And Outgoing Controls

- `closed_mode_depletion_no_escape` ← no named project theorem · Model labels `COLLECTIVE_MODE_COMPARATOR`
- `finite_two_level_gap_positive` ← no named project theorem · Model labels `COLLECTIVE_MODE_COMPARATOR`
- `real_profile_zero_lead_current` ← no named project theorem · Model labels `COLLECTIVE_MODE_COMPARATOR`

## Fragmentation And Small-Count Ambiguity

- `below_fragment_threshold_closed` ← no named project theorem · Model labels `FRAGMENT_REST_ENERGY_LEDGER`
- `binding_against_free_not_fragmentation_stability` ← no named project theorem · Model labels `FRAGMENT_REST_ENERGY_LEDGER`
- `finite_count_rate_difference` ← no named project theorem · Model labels `LARGE_N_COUPLING_PAIR`
- `pair_shutdown_not_fixed_by_large_count` ← no named project theorem · Model labels `LARGE_N_COUPLING_PAIR`

## Klein_Support

- `klein_open_iff` ← no named project theorem · Model labels `KLEIN_SUPPORT`
- `klein_touching_only_zero` ← no named project theorem · Model labels `KLEIN_SUPPORT`
- `klein_transverse_window` ← `klein_open_iff` · Model labels `KLEIN_SUPPORT`
- `massive_closure_gapless_survives` ← `klein_open_iff` · Model labels `KLEIN_SUPPORT`

## Drop_Scale

- `inverse_drop_orientation` ← `klein_open_iff` · Model labels `DROP_SCALE`
- `linear_drop_orientation` ← `klein_open_iff` · Model labels `DROP_SCALE`
- `schwinger_force_times_c` ← no named project theorem · Model labels `DROP_SCALE`
- `schwinger_planck_substitution` ← no named project theorem · Model labels `DROP_SCALE`

## Neutral_Ends

- `closed_pair_with_soft_daughters` ← `continuous_family_soft_daughters`, `klein_open_iff` · Model labels `NEUTRAL_ENDS`
- `positive_lapse_no_klein` ← no named project theorem · Model labels `NEUTRAL_ENDS`

## Pair_Ledger

- `finite_pair_rest_budget` ← no named project theorem · Model labels `PAIR_LEDGER`
- `massive_balanced_pair_energy` ← no named project theorem · Model labels `PAIR_LEDGER`
- `split_preserves_compactness` ← no named project theorem · Model labels `PAIR_LEDGER`

## Trap_Signs

- `ingoing_trapped_outgoing_untrapped` ← no named project theorem · Model labels `TRAP_SIGNS`
- `roberts_trapped_region` ← no named project theorem · Model labels `TRAP_SIGNS`
- `shell_turning_radius` ← no named project theorem · Model labels `TRAP_SIGNS`

## Escape_Rows

- `equal_lead_dark_state` ← no named project theorem · Model labels `ESCAPE_ROWS`
- `independent_escape_row` ← `independent_channels_kill_common_dark_state` · Model labels `ESCAPE_ROWS`

## Cycle_Escape

- `divergent_leakage_zero_retention` ← `finite_cycle_bounds` · Model labels `CYCLE_ESCAPE`
- `finite_cycle_bounds` ← no named project theorem · Model labels `CYCLE_ESCAPE`
- `one_escape_strict_loss` ← no named project theorem · Model labels `CYCLE_ESCAPE`
- `telescoping_retention` ← no named project theorem · Model labels `CYCLE_ESCAPE`

## Phase20_Periodic_Budget

- `cycle_excludes_each_loss` ← no named project theorem · Model labels `PERIODIC_BUDGET`
- `periodic_budget_constant` ← no named project theorem · Model labels `PERIODIC_BUDGET`

## Phase20_Sharp_Rest_Energy

- `beats_require_rest_energy_variance` ← no named project theorem · Model labels `SHARP_REST_ENERGY`

## Phase20_Harmonic_Support

- `harmonic_support_scale_invariant` ← no named project theorem · Model labels `HARMONIC_SUPPORT`
- `open_harmonic_flux_needs_drive` ← `dispersion_propagating_iff`, `driven_flux_positive_iff` · Model labels `HARMONIC_SUPPORT`
- `some_harmonic_crosses` ← no named project theorem · Model labels `HARMONIC_SUPPORT`

## Phase20_Cycle_Escape

- `current_balance_no_period` ← `one_escape_strict_loss` · Model labels `CYCLE_ESCAPE`

## Phase21_Crossing_Ledger

- `crossing_fraction` ← no named project theorem · Model labels `CROSSING_LEDGER`
- `no_double_counted_horizon` ← no named project theorem · Model labels `CROSSING_LEDGER`
- `recoil_radiation_compactness` ← no named project theorem · Model labels `CROSSING_LEDGER`

## Phase21_Rst_Branch

- `rst_no_retrapping` ← no named project theorem · Model labels `RST_BRANCH`
- `rst_postpulse_marginal` ← no named project theorem · Model labels `RST_BRANCH`
- `rst_regular_horizon_shrinks` ← no named project theorem · Model labels `RST_BRANCH`
- `rst_trapped_signs` ← no named project theorem · Model labels `RST_BRANCH`

## Phase21_Rst_Flux

- `rst_flux_positive` ← no named project theorem · Model labels `RST_FLUX`
- `rst_terminal_balance` ← no named project theorem · Model labels `RST_FLUX`

## Phase22_Null_Frame

- `angular_projection_bound` ← no named project theorem · Model labels `NULL_FRAME`
- `angular_projection_identity` ← no named project theorem · Model labels `NULL_FRAME`
- `radial_fit_horizon` ← no named project theorem · Model labels `NULL_FRAME`

## Phase22_Maxwell_Fit

- `maxwell_outward_cone_2018` ← `angular_projection_bound`, `maxwell_radial_2018`, `maxwell_tangent_2018` · Model labels `MAXWELL_FIT`
- `maxwell_radial_2018` ← no named project theorem · Model labels `MAXWELL_FIT`
- `maxwell_tangent_2018` ← no named project theorem · Model labels `MAXWELL_FIT`

## Phase22_Focusing_Sign

- `defocusing_budget` ← no named project theorem · Model labels `FOCUSING_SIGN`
- `inward_dust_projection` ← no named project theorem · Model labels `FOCUSING_SIGN`

## Phase22_Crossing_Shells

- `captured_late_ray_with_earlier_loss` ← no named project theorem · Model labels `CROSSING_SHELLS`
- `return_window_below_initial_radius` ← no named project theorem · Model labels `CROSSING_SHELLS`
- `returned_fraction_leaves_loss` ← no named project theorem · Model labels `CROSSING_SHELLS`
- `shell_escape_jump_iff` ← no named project theorem · Model labels `CROSSING_SHELLS`
- `shell_exchange_formula` ← no named project theorem · Model labels `CROSSING_SHELLS`

## Phase22_Regular_Luminosity

- `regular_positive_luminosity_defocus` ← no named project theorem · Model labels `REGULAR_LUMINOSITY`

## Phase23_Finite_Noise

- `correlated_pair_moment` ← no named project theorem · Model labels `FINITE_NOISE`
- `equal_marginals_opposite_sums` ← no named project theorem · Model labels `FINITE_NOISE`
- `finite_noise_tail` ← no named project theorem · Model labels `FINITE_NOISE`
- `no_tail_and_positive_tail` ← no named project theorem · Model labels `FINITE_NOISE`
- `same_noise_moments` ← no named project theorem · Model labels `FINITE_NOISE`

## Phase23_Noise_Response

- `adverse_slope_can_still_escape` ← no named project theorem · Model labels `NOISE_RESPONSE`
- `optical_noise_needed` ← `defocusing_budget` · Model labels `NOISE_RESPONSE`
- `regular_first_crossing` ← no named project theorem · Model labels `NOISE_RESPONSE`
- `response_crossing_criterion` ← no named project theorem · Model labels `NOISE_RESPONSE`
- `small_response_excludes_flip` ← no named project theorem · Model labels `NOISE_RESPONSE`
- `weighted_drop_needs_a_drop` ← no named project theorem · Model labels `NOISE_RESPONSE`

## Phase23_Chiral_Sample

- `rst_gaussian_shift` ← no named project theorem · Model labels `CHIRAL_SAMPLE`
- `rst_slope_tail` ← no named project theorem · Model labels `CHIRAL_SAMPLE`
- `rst_variance_ratio` ← no named project theorem · Model labels `CHIRAL_SAMPLE`

## Phase23_Noise_Smearing

- `conformal_phase_weight` ← no named project theorem · Model labels `NOISE_SMEARING`
- `noise_kernel_beam_scale` ← no named project theorem · Model labels `NOISE_SMEARING`

## Phase23_Flux_Storage

- `horizon_flux_difference` ← no named project theorem · Model labels `FLUX_STORAGE`
- `photon_noise_survives` ← no named project theorem · Model labels `FLUX_STORAGE`
