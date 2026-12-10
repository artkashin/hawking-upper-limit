import SubcriticalDM.ConfigurationSpace
import SubcriticalDM.SpectralProtection
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Topology.Order.IntermediateValue

namespace SubcriticalDM

section ReducedStates

/-- The extra coordinate along a gauge orbit is absent from the reduced relation. -/
def LiftedReducedStep {X G : Type*} (step : X → X → Prop) (x y : X × G) : Prop :=
  step x.1 y.1

theorem reduced_reach_projects {X G : Type*} {step : X → X → Prop} {x y : X × G}
    (h : ConfigurationReach (LiftedReducedStep step) x y) :
    ConfigurationReach step x.1 y.1 := by
  induction h with
  | start => exact .start
  | next _ edge ih => exact .next ih edge

theorem reduced_reach_lifts {X G : Type*} {step : X → X → Prop} {x y : X}
    (h : ConfigurationReach step x y) (g : G) :
    ConfigurationReach (LiftedReducedStep step) (x, g) (y, g) := by
  induction h with
  | start => exact .start
  | next _ edge ih => exact .next ih edge

theorem gauge_invariant_decay_counterexample :
    let physical : (Bool × Bool) × Bool → Prop := fun x => x.1.2 = true
    let step := LiftedReducedStep fun x y : Bool × Bool =>
      x.1 = false ∧ y.1 = true ∧ x.2 = y.2
    physical ((false, true), false) ∧ physical ((true, true), true) ∧
      InvariantSector step physical ∧
      ConfigurationReach step ((false, true), false) ((true, true), true) := by
  dsimp [LiftedReducedStep, InvariantSector]
  exact ⟨rfl, rfl, fun _ _ h edge => edge.2.2.symm.trans h,
    .next .start ⟨rfl, rfl, rfl⟩⟩

/-- An exact reduction-level exclusion requires preservation of the specified subset. -/
theorem reduced_invariance_excludes {X G : Type*} {step : X → X → Prop} {S : X → Prop}
    (inv : InvariantSector step S) {x y : X × G} (hx : S x.1) (hy : ¬ S y.1) :
    ¬ ConfigurationReach (LiftedReducedStep step) x y := by
  intro h
  exact hy (reach_preserves_sector inv hx (reduced_reach_projects h))

/-- A real continuous trajectory on the regular two-component constraint cannot flip sign. -/
theorem continuous_constraint_cannot_flip (q : ℝ → ℝ) (cont : ContinuousOn q (Set.Icc 0 1))
    (constraint : ∀ t ∈ Set.Icc (0 : ℝ) 1, (q t)^2 = 1)
    (initial : q 0 = -1) : q 1 ≠ 1 := by
  intro final
  have hz : (0 : ℝ) ∈ Set.Icc (q 0) (q 1) := by rw [initial, final]; norm_num
  obtain ⟨t, ht, hzero⟩ := intermediate_value_Icc (show (0 : ℝ) ≤ 1 by norm_num) cont hz
  have hc := constraint t ht
  rw [hzero] at hc
  norm_num at hc

/-- The regular nonzero fibers of C = λp force p = 0. -/
theorem rank_nonzero_fiber {a p : ℝ} (h : a ≠ 0) : a * p = 0 ↔ p = 0 := by
  simp [mul_eq_zero, h]

/-- At λ=0 every momentum belongs to the fiber, including p=1. -/
theorem rank_zero_fiber_nontrivial : ∃ p : ℝ, p ≠ 0 ∧ 0 * p = 0 :=
  ⟨1, one_ne_zero, zero_mul 1⟩

end ReducedStates

section Channels

/-- Opposed quanta with positive energy conserve total four-momentum at any lower rest mass. -/
theorem same_label_balanced_daughter {L : Type*} (label : L) {m daughter : ℝ}
    (hlt : daughter < m) :
    ∃ (daughterLabel : L) (e p₁ p₂ : ℝ), daughterLabel = label ∧ 0 < e ∧
      p₁ = e ∧ p₂ = -e ∧ p₁ + p₂ = 0 ∧ daughter + e + e = m := by
  refine ⟨label, (m-daughter)/2, (m-daughter)/2, -((m-daughter)/2), rfl, by linarith,
    rfl, rfl, by ring, by ring⟩

/-- `E` is the available channel support, conditional on actual shared-sector daughters in `D`. -/
theorem shared_sector_channel_infimum {D E : Set ℝ}
    (light : ∀ ε > 0, ∃ d ∈ D, 0 < d ∧ d < ε)
    (support : ∀ d ∈ D, ∀ e > d, e ∈ E) (nonnegative : ∀ e ∈ E, 0 ≤ e) : IsGLB E 0 := by
  refine ⟨nonnegative, ?_⟩
  intro b hb
  by_contra hn
  have hpos : 0 < b := lt_of_not_ge hn
  obtain ⟨d, hd, _, hlt⟩ := light (b/2) (by linarith)
  have he := support d hd (b/2) hlt
  have hle : b ≤ b/2 := hb he
  linarith

/-- Real rotation of an equal-charge pair gives exact transfer without changing that charge. -/
theorem equal_charge_rotation_counterexample (energy : ℝ) :
    ∃ a b : ℝ, a^2 + b^2 = 1 ∧ a = 0 ∧ b^2 = 1 ∧
      energy * a^2 + energy * b^2 = energy := by
  refine ⟨Real.cos (Real.pi/2), Real.sin (Real.pi/2), ?_, Real.cos_pi_div_two, ?_, ?_⟩
  · rw [Real.cos_pi_div_two, Real.sin_pi_div_two]; norm_num
  · rw [Real.sin_pi_div_two]; norm_num
  · rw [Real.cos_pi_div_two, Real.sin_pi_div_two]; ring

/-- At fixed parent mass, nearby allowed daughters give arbitrarily soft opposed quanta. -/
theorem continuous_family_soft_daughters {m ε : ℝ} (hm : 0 < m) (he : 0 < ε) :
    ∃ d e : ℝ, 0 < d ∧ d < m ∧ 0 < e ∧ e < ε ∧ d + e + e = m := by
  let e := min (m / 4) (ε / 2)
  have hp : 0 < e := lt_min (by linarith) (by linarith)
  have hmass : e ≤ m / 4 := min_le_left _ _
  have hsoft : e ≤ ε / 2 := min_le_right _ _
  exact ⟨m - 2*e, e, by linarith, by linarith, hp, by linarith, by ring⟩

/-- Orthogonal rotations preserve the coefficients of the scalar tensor ∑ᵢ eᵢ⊗eᵢ. -/
theorem scalar_pair_invariant {n : ℕ} (R : Matrix (Fin n) (Fin n) ℝ)
    (orthogonal : R * R.transpose = 1) :
    ∀ a b, (∑ i, R a i * R b i) = if a = b then 1 else 0 := by
  intro a b
  simpa [Matrix.mul_apply, Matrix.one_apply] using congrFun (congrFun orthogonal a) b

theorem scalar_pair_nontrivial : (1 : Matrix (Fin 3) (Fin 3) ℝ) 0 0 ≠ 0 := by simp

end Channels

section Separability

open Metric TopologicalSpace

theorem countable_separated_family {ι E : Type*} [MetricSpace E] [SeparableSpace E]
    (v : ι → E) {r : ℝ} (hr : 0 < r)
    (separated : ∀ i j, i ≠ j → 2*r ≤ dist (v i) (v j)) : (Set.univ : Set ι).Countable := by
  have hd : (Set.univ : Set ι).PairwiseDisjoint (fun i => ball (v i) r) := by
    intro i _ j _ hij
    refine Set.disjoint_left.mpr ?_
    intro x hxi hxj
    have hi : dist x (v i) < r := hxi
    have hj : dist x (v j) < r := hxj
    have ht := dist_triangle (v i) x (v j)
    rw [dist_comm (v i) x] at ht
    linarith [separated i j hij]
  exact hd.countable_of_isOpen (fun _ _ => isOpen_ball)
    (fun i _ => ⟨v i, mem_ball_self hr⟩)

/-- A common symmetric spectral domain is modeled by its eigenvector inner-product identity.
The ambient Hilbert space may be complex and the symmetric operator may be unbounded. -/
theorem countable_distinct_normalizable_eigenvalues {𝕜 H : Type*} [RCLike 𝕜]
    [NormedAddCommGroup H] [InnerProductSpace 𝕜 H] [SeparableSpace H]
    (v : ℝ → H) (s : Set ℝ) (unit : ∀ a ∈ s, ‖v a‖ = 1)
    (symmetric : ∀ a ∈ s, ∀ b ∈ s,
      @inner 𝕜 H _ ((a : 𝕜) • v a) (v b) = @inner 𝕜 H _ (v a) ((b : 𝕜) • v b)) : s.Countable := by
  have orth (a b : s) (hne : a ≠ b) : @inner 𝕜 H _ (v a) (v b) = 0 := by
    have h := symmetric a a.property b b.property
    have h' : (↑(a : ℝ) - ↑(b : ℝ)) * @inner 𝕜 H _ (v a) (v b) = 0 := by
      rw [inner_smul_left, inner_smul_right, RCLike.conj_ofReal] at h
      rw [sub_mul, h, sub_self]
    have hsub : (↑(a : ℝ) - ↑(b : ℝ) : 𝕜) ≠ 0 := by
      intro hzero
      exact hne (Subtype.ext (RCLike.ofReal_injective (sub_eq_zero.mp hzero)))
    exact (mul_eq_zero.mp h').resolve_left hsub
  have hcount := countable_separated_family (fun a : s => v a) (r := 1/2) (by norm_num)
    (fun a b hne => by
      have hs := norm_sub_sq (𝕜 := 𝕜) (v a) (v b)
      rw [orth a b hne, map_zero, unit a a.property, unit b b.property] at hs
      rw [dist_eq_norm]
      nlinarith [norm_nonneg (v a - v b)])
  simpa using hcount.image (Subtype.val : s → ℝ)

end Separability

section Response

/-- Positive conservative susceptibility comes from a finite positive excitation gap. -/
theorem conservative_with_excitation {q gap : ℝ} (hq : q ≠ 0) (hg : 0 < gap) :
    0 < 2 * q^2 / gap := by positivity

/-- The spectral delta measure at `gap` has no support on the open subgap interval. -/
theorem subgap_support_empty {gap : ℝ} : ({gap} : Set ℝ) ∩ Set.Ioo 0 gap = ∅ := by
  ext ω
  simp only [Set.mem_inter_iff, Set.mem_singleton_iff, Set.mem_Ioo, Set.mem_empty_iff_false]
  constructor
  swap
  · exact False.elim
  rintro ⟨rfl, _, h⟩
  exact lt_irrefl _ h

/-- A fixed graph that includes the incident and outgoing fields explicitly. -/
inductive CompletePreparation where
  | isolated | incoming | excited | outgoing
  deriving DecidableEq

def reversiblePreparedStep (a b : CompletePreparation) : Prop :=
  (a = .incoming ∧ b = .excited) ∨ (a = .excited ∧ b = .incoming) ∨
    (a = .excited ∧ b = .outgoing) ∨ (a = .outgoing ∧ b = .excited)

theorem fixed_prepared_step_reactivation :
    ¬ ConfigurationReach reversiblePreparedStep .isolated .outgoing ∧
    ConfigurationReach reversiblePreparedStep .incoming .outgoing ∧
    ConfigurationReach reversiblePreparedStep .outgoing .incoming := by
  have inv : InvariantSector reversiblePreparedStep (· = .isolated) := by
    intro a b ha edge
    subst a
    simp [reversiblePreparedStep] at edge
  refine ⟨?_, ?_, ?_⟩
  · intro h
    exact CompletePreparation.noConfusion (reach_preserves_sector inv rfl h)
  · exact .next (.next .start (Or.inl ⟨rfl,rfl⟩)) (Or.inr (Or.inr (Or.inl ⟨rfl,rfl⟩)))
  · exact .next (.next .start (Or.inr (Or.inr (Or.inr ⟨rfl,rfl⟩)))) (Or.inr (Or.inl ⟨rfl,rfl⟩))

/-- The kinematic two-body energy ledgers for one fixed interaction block. -/
theorem reactivation_same_total_energy :
    (1 : ℝ) < 2 ∧ 0 < (1/2 : ℝ) ∧ (1/2 : ℝ) < 1 ∧
    (5/4 : ℝ)^2 - (3/4)^2 = 1^2 ∧ (5/4 : ℝ) + 3/4 = 2 ∧
    (17/16 : ℝ)^2 - (15/16)^2 = (1/2)^2 ∧ (17/16 : ℝ) + 15/16 = 2 := by norm_num

end Response

end SubcriticalDM
