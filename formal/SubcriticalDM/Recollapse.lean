import SubcriticalDM.SpectralProtection
import Mathlib.Analysis.SpecialFunctions.Exp

/-! Conditional energy, trapping, cancellation and repeated leakage tests. -/
noncomputable section
open Filter Topology
namespace SubcriticalDM

theorem finite_pair_rest_budget {E m kinetic field binding : ℝ} (n : ℕ)
    (hk : 0 ≤ kinetic) (hf : 0 ≤ field)
    (balance : E = 2*n*m + kinetic + field - binding) :
    2*n*m ≤ E + binding := by linarith

theorem split_preserves_compactness {E m k b f R : ℝ} (n : ℕ)
    (balance : E = 2*n*m + k + f - b) :
    2*(2*n*m + k + f - b)/R = 2*E/R := by rw [← balance]

theorem massive_balanced_pair_energy {E m p : ℝ}
    (shell : E^2 = m^2 + p^2) :
    (E+E)^2 - (p + -p)^2 = 4*(m^2+p^2) := by
  linear_combination 4*shell

theorem ingoing_trapped_outgoing_untrapped {C : ℝ} (hc : 1 < C) :
    (1-C)/2 < 0 ∧ (-1 : ℝ) < 0 ∧ (0 : ℝ) < 1 ∧ 0 < -(1-C)/2 := by
  constructor
  · linarith
  · exact ⟨by norm_num, by norm_num, by linarith⟩

theorem shell_turning_radius {μ M : ℝ} (h : M < μ) (positive : 0 < μ) :
    0 < μ^2/(2*(μ-M)) ∧ M + μ^2/(2*(μ^2/(2*(μ-M)))) = μ := by
  have hd : 0 < μ-M := sub_pos.mpr h
  constructor
  · positivity
  · field_simp [hd.ne', positive.ne']
    ring

theorem roberts_trapped_region {p v : ℝ} (hp : 0 < p) (hv : 0 < v) :
    (∃ u : ℝ, (1-p^2)*v < u ∧ u < (1-p)*v) ↔ 1 < p := by
  constructor
  · rintro ⟨u, h₁, h₂⟩
    have hh := (mul_lt_mul_iff_of_pos_right hv).mp (h₁.trans h₂)
    by_contra! h
    nlinarith
  · intro h
    exact exists_between ((mul_lt_mul_iff_of_pos_right hv).mpr (by nlinarith))

theorem equal_lead_dark_state (d t g : ℝ) :
    channelRow (g,g) (1,-1) = 0 ∧
    twoLevelAction d d t (1,-1) = (d-t,-(d-t)) := by
  simp [channelRow, twoLevelAction]
  constructor <;> ring

theorem independent_escape_row {g h : ℝ} (hg : g ≠ 0) (hh : h ≠ 0)
    {s : ℝ × ℝ} (equal : channelRow (g,g) s = 0)
    (extra : channelRow (0,h) s = 0) : s = (0,0) := by
  have second : s.2 = 0 := (mul_eq_zero.mp (by simpa [channelRow] using extra :
    h * s.2 = 0)).resolve_left hh
  apply independent_channels_kill_common_dark_state hg hh _ extra
  simpa [channelRow, second] using equal

def retainedFraction (f : ℕ → ℝ) (n : ℕ) :=
  ∏ i ∈ Finset.range n, (1 - f i)

theorem one_escape_strict_loss {energy f : ℝ} (he : 0 < energy) (hf : 0 < f) :
    energy*(1-f) < energy := by nlinarith

theorem finite_cycle_bounds (f : ℕ → ℝ) (hf : ∀ i, f i ∈ Set.Icc (0 : ℝ) 1) (n : ℕ) :
    0 ≤ retainedFraction f n ∧
    retainedFraction f n ≤ Real.exp (-(∑ i ∈ Finset.range n, f i)) := by
  induction n with
  | zero => simp [retainedFraction]
  | succ n ih =>
    have hlo := (hf n).1
    have hhi := (hf n).2
    have hbound : 1 - f n ≤ Real.exp (-f n) := by
      linarith [Real.add_one_le_exp (-f n)]
    rw [show retainedFraction f (n+1) = retainedFraction f n * (1-f n) by
          simp [retainedFraction, Finset.prod_range_succ],
        Finset.sum_range_succ, neg_add, Real.exp_add]
    exact ⟨mul_nonneg ih.1 (by linarith),
      mul_le_mul ih.2 hbound (by linarith) (Real.exp_pos _).le⟩

theorem divergent_leakage_zero_retention (f : ℕ → ℝ)
    (hf : ∀ i, f i ∈ Set.Icc (0 : ℝ) 1)
    (diverges : Tendsto (fun n => ∑ i ∈ Finset.range n, f i) atTop atTop) :
    Tendsto (retainedFraction f) atTop (𝓝 0) :=
  squeeze_zero (fun n => (finite_cycle_bounds f hf n).1)
    (fun n => (finite_cycle_bounds f hf n).2) (Real.tendsto_exp_atBot.comp (tendsto_neg_atTop_atBot.comp diverges))

/-- Positive losses forever can still leave at least half the initial energy. -/
theorem telescoping_retention (n : ℕ) :
    retainedFraction (fun i => 1/((i : ℝ)+2)^2) n =
      ((n : ℝ)+2)/(2*((n : ℝ)+1)) := by
  induction n with
  | zero => norm_num [retainedFraction]
  | succ n ih =>
    unfold retainedFraction at *
    rw [Finset.prod_range_succ, ih, Nat.cast_succ]
    field_simp
    ring

end SubcriticalDM
