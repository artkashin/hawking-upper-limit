import SubcriticalDM.CreationResource
import SubcriticalDM.AssumptionModels
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-! Countermodels, conditional gates, and Lorentz-invariant comparisons. -/
noncomputable section

namespace SubcriticalDM

def recoilCandidate (M d e : ℝ) : Prop :=
  0 < d ∧ d < M ∧ 0 < e ∧ d^2 = M^2 - 2*M*e

theorem recoil_output_cost_approaches_zero {M : ℝ} (hM : 0 < M) :
    ApproachedFloor (fun h : ℝ × ℝ => recoilCandidate M h.1 h.2) Prod.snd 0 := by
  intro δ hδ
  obtain ⟨d,e,p,hd,hlt,he,hsmall,hs,hl⟩ :=
    conservation_allows_soft_photon hM (by norm_num : (0:ℝ) < 1) hδ
  refine ⟨(d,e),⟨hd,hlt,he,?_⟩,by simpa using hsmall⟩
  have hh := photon_recoil hM (by norm_num : (0:ℝ) < 1) hs hl
  simp only [one_pow,mul_one] at hh
  have hab := (eq_div_iff (by positivity : 2*M ≠ 0)).1 hh
  linarith

theorem shifted_cost_has_positive_infimum {F : ℝ} (hF : 0 < F) :
    0 < F ∧ NecessaryFloor (fun e : ℝ => 0 < e) (fun e => F+e) F ∧
      ApproachedFloor (fun e : ℝ => 0 < e) (fun e => F+e) F := by
  refine ⟨hF, fun e he => le_add_of_nonneg_right he.le, ?_⟩
  intro δ hd
  refine ⟨δ/2, by positivity, ?_⟩
  linarith

theorem same_soft_history_space_distinct_floors {M F : ℝ} (hM : 0 < M) :
    let possible := fun h : ℝ × ℝ => recoilCandidate M h.1 h.2
    NecessaryFloor possible Prod.snd 0 ∧ ApproachedFloor possible Prod.snd 0 ∧
      NecessaryFloor possible (fun h => F+h.2) F ∧
      ApproachedFloor possible (fun h => F+h.2) F := by
  dsimp
  have near := recoil_output_cost_approaches_zero hM
  refine ⟨fun h hp => hp.2.2.1.le, near, fun h hp => le_add_of_nonneg_right hp.2.2.1.le, ?_⟩
  intro δ hd
  obtain ⟨h,hc,small⟩ := near δ hd
  exact ⟨h,hc,by dsimp at small ⊢; linarith⟩

theorem soft_cost_does_not_determine_rate :
    ∃ (cost rate₁ rate₂ : ℝ → ℝ),
      NecessaryFloor (fun e => 0 < e) cost 1 ∧
        ∀ e > 0, rate₁ e = 0 ∧ 0 < rate₂ e := by
  exact ⟨fun e => 1+e, fun _ => 0, fun _ => 1, fun e h => le_add_of_nonneg_right h.le,
    fun _ _ => ⟨rfl,by norm_num⟩⟩

/-- This rate is a prescribed reachability indicator, not a physical rate law. -/
def resourceIndicator (A B p q M : ℝ) (_ : Unit) : ℝ :=
  if RequiredCreation A p M < AvailableCreation B q M then 1 else 0

theorem power_gate_model {A B p q : ℝ} (hA : 0 < A) (hB : 0 < B) (hp : 0 < p+q) :
    ExactGate (resourceIndicator A B p q) (PowerBoundary A B p q) := by
  have hb : 0 < PowerBoundary A B p q := by unfold PowerBoundary; positivity
  refine ⟨hb, ?_, ?_⟩
  · intro M hM hle _
    exact if_neg fun h => (not_lt_of_ge hle) ((power_activation_increasing hA hB hM hp).1 h)
  · intro M hM
    have hh := (power_activation_increasing hA hB (hb.trans hM) hp).2 hM
    exact ⟨(), by rw [resourceIndicator, if_pos hh]; norm_num⟩

theorem action_floor_with_deadline {G M S c : ℝ} (hG : 0 < G)
    (hM : 0 < M) (hc : 0 < c) (hS : 0 < S) :
    S / hawkingTime G M c = (S/4) * c^3 / (G*M) := by
  unfold hawkingTime
  field_simp [ne_of_gt hG,ne_of_gt hM,ne_of_gt hc]
  ring

theorem duration_can_trade_for_energy {S ε : ℝ} (hS : 0 < S) (he : 0 < ε) :
    ∃ E t : ℝ, 0 < E ∧ E < ε ∧ 0 < t ∧ E*t = S := by
  refine ⟨ε/2,S/(ε/2),by positivity,by linarith,by positivity,?_⟩
  field_simp [ne_of_gt he]
  ring

theorem arbitrarily_small_rotation_action {ε : ℝ} (he : 0 < ε) :
    ∃ θ : ℝ, 0 < θ ∧ θ < ε ∧ 0 < Real.sin θ ^ 2 := by
  let θ := min (ε/2) (Real.pi/2)
  have ht : 0 < θ := lt_min (by positivity) (by have := Real.pi_pos; positivity)
  have ht' : θ < Real.pi := (min_le_right _ _).trans_lt (by linarith [Real.pi_pos])
  exact ⟨θ,ht,(min_le_left _ _).trans_lt (by linarith),sq_pos_of_pos (Real.sin_pos_of_pos_of_lt_pi ht ht')⟩

theorem bounded_power_can_stay_positive {P cap : ℝ} (hp : 0 < P) (hc : 0 < cap) :
    0 < min P cap ∧ min P cap ≤ cap := ⟨lt_min hp hc, min_le_right _ _⟩

def collinearBoost (E rapidity : ℝ) : ℝ := E * Real.exp rapidity

theorem no_observer_energy_ceiling {E L : ℝ} (he : 0 < E) (hl : 0 < L) :
    ∃ rapidity : ℝ, L < collinearBoost E rapidity := by
  refine ⟨Real.log (2*L/E), ?_⟩
  unfold collinearBoost
  rw [Real.exp_log (by positivity)]
  have heq : E * (2*L/E) = 2*L := by field_simp [ne_of_gt he]
  linarith

def oppositePhotonInvariant (E₁ E₂ : ℝ) : ℝ := 4*E₁*E₂

theorem opposite_photon_invariant_under_boost (E₁ E₂ χ : ℝ) :
    oppositePhotonInvariant (collinearBoost E₁ χ) (collinearBoost E₂ (-χ)) =
      oppositePhotonInvariant E₁ E₂ := by
  have h : Real.exp χ * Real.exp (-χ) = 1 := by rw [← Real.exp_add,add_neg_cancel,Real.exp_zero]
  unfold oppositePhotonInvariant collinearBoost
  calc
    _ = (4*E₁*E₂)*(Real.exp χ * Real.exp (-χ)) := by ring
    _ = _ := by rw [h,mul_one]

theorem opposite_photon_invariant_unbounded (L : ℝ) (hl : 0 < L) :
    ∃ E : ℝ, 0 < E ∧ L < oppositePhotonInvariant E E := by
  refine ⟨L+1,by positivity,?_⟩
  unfold oppositePhotonInvariant
  nlinarith [sq_nonneg L]

theorem curvature_boundary_iff {x : ℝ} (hx : 0 < x) :
    1 ≤ (x^4)⁻¹ ↔ x ≤ 1 := by
  rw [inv_eq_one_div,le_div_iff₀ (pow_pos hx 4),one_mul]
  constructor
  · intro h
    by_contra! hlt
    nlinarith [one_lt_pow₀ hlt (by decide : (4:ℕ) ≠ 0)]
  · intro h
    simpa using pow_le_pow_left₀ hx.le h 4

theorem power_gate_absorption_reactivation {A B p q M e : ℝ} (hA : 0 < A) (hB : 0 < B)
    (hp : 0 < p+q) (hs : Stable (resourceIndicator A B p q) M) (he : 0 ≤ e)
    (raises : PowerBoundary A B p q ^ 2 < M*(M+2*e)) :
    0 < resourceIndicator A B p q (Real.sqrt (M*(M+2*e))) () := by
  obtain ⟨ch,hch⟩ := absorbed_energy_can_reactivate (power_gate_model hA hB hp) hs he raises
  cases ch
  exact hch

theorem finite_quantum_cap_allows_collective_budget {total cap : ℝ} (ht : 0 < total)
    (hc : 0 < cap) :
    ∃ (pairs : ℕ) (e : ℝ), 0 < pairs ∧ 0 < e ∧ e < cap ∧ (2*(pairs:ℝ))*e = total := by
  obtain ⟨n,hn⟩ := exists_nat_gt (total/(2*cap))
  have hn' : 0 < (n:ℝ) := (div_pos ht (by positivity)).trans hn
  have hn0 : 0 < n := by exact_mod_cast hn'
  refine ⟨n, total/(2*(n:ℝ)), hn0, by positivity, ?_, ?_⟩
  · have hb := (div_lt_iff₀ (show 0 < 2*cap by positivity)).1 hn
    apply (div_lt_iff₀ (show 0 < 2*(n:ℝ) by positivity)).2
    simpa [mul_assoc,mul_left_comm,mul_comm] using hb
  · field_simp [ne_of_gt hn']

theorem support_exact_gate_needs_boundary_rule :
    StrictAffordable (fun e : ℝ => 0 < e) (fun e => 1+e) 2 ∧
      ¬ StrictAffordable (fun e : ℝ => 0 < e) (fun e => 1+e) 1 ∧
      (∃ h : Unit, (fun _ => (1:ℝ)) h ≤ 1) := by
  refine ⟨⟨1/2, by norm_num, by norm_num⟩, ?_, ⟨(),le_rfl⟩⟩
  exact universal_floor_strict_exclusion
    (fun e he => le_add_of_nonneg_right he.le) le_rfl

theorem dimensionless_action_budget_iff {a x : ℝ} (hx : 0 < x) :
    a < 4*x^2 ↔ Real.sqrt (a/4) < x := by
  rw [Real.sqrt_lt' hx]
  constructor <;> intro h <;> linarith

/-- Schur-complement factor for one eliminated intermediate basis state. -/
theorem off_resonant_effective_coupling_nonzero {E Δ g₁ g₂ : ℝ}
    (h : E < Δ) (h₁ : g₁ ≠ 0) (h₂ : g₂ ≠ 0) : g₁*g₂/(E-Δ) ≠ 0 :=
  div_ne_zero (mul_ne_zero h₁ h₂) (ne_of_lt (sub_neg.mpr h))

end SubcriticalDM
