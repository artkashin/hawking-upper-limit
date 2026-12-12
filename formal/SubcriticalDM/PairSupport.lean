import SubcriticalDM.CreationResource
import SubcriticalDM.GeometricSectors

/-! Stationary spectral overlap, distinct gaps and scale tests. -/
noncomputable section
namespace SubcriticalDM

def KleinOpen (halfDrop transverseMass : ℝ) : Prop :=
  ∃ w : ℝ, transverseMass < w + halfDrop ∧ w - halfDrop < -transverseMass

theorem klein_open_iff (a m : ℝ) : KleinOpen a m ↔ m < a := by
  constructor
  · rintro ⟨w, h, k⟩
    linarith
  · intro h
    exact ⟨0, by linarith, by linarith⟩

theorem klein_touching_only_zero (m w : ℝ)
    (left : m ≤ w + m) (right : w - m ≤ -m) : w = 0 := by linarith

theorem klein_transverse_window {a m : ℝ} (ha : 0 < a) (p : ℝ) :
    KleinOpen a (Real.sqrt (m^2 + p^2)) ↔ p^2 < a^2 - m^2 := by
  rw [klein_open_iff, Real.sqrt_lt (by positivity) ha.le]
  constructor <;> intro h <;> linarith

theorem massive_closure_gapless_survives {a m : ℝ} (ha : 0 < a) (hm : a ≤ m) :
    ¬ KleinOpen a m ∧ KleinOpen a 0 := by
  rw [klein_open_iff, klein_open_iff]
  exact ⟨not_lt.mpr hm, ha⟩

theorem inverse_drop_orientation {C m M : ℝ} (hm : 0 < m) (hM : 0 < M) :
    KleinOpen (C/M) m ↔ M < C/m := by
  rw [klein_open_iff, lt_div_iff₀ hM, lt_div_iff₀ hm, mul_comm m M]

theorem linear_drop_orientation {C m M : ℝ} (hc : 0 < C) :
    KleinOpen (C*M) m ↔ m/C < M := by
  rw [klein_open_iff, div_lt_iff₀ hc, mul_comm C M]

theorem schwinger_force_times_c (m c h : ℝ) :
    m^2*c^3/h*c = m^2*c^4/h := by ring

theorem schwinger_planck_substitution {m c h G : ℝ} (hG : G ≠ 0) (hh : h ≠ 0)
    (mass : m^2 = h*c/G) : m^2*c^4/h = c^5/G := by
  rw [mass]
  field_simp
  ring

theorem positive_lapse_no_klein {left right m : ℝ} (hl : 0 ≤ left)
    (hr : 0 ≤ right) (hm : 0 ≤ m) :
    ¬ ∃ w : ℝ, left*m < w ∧ w < -(right*m) := by
  rintro ⟨w, h, k⟩
  linarith [mul_nonneg hl hm, mul_nonneg hr hm]

theorem closed_pair_with_soft_daughters {a m M : ℝ} (ha : a ≤ m)
    (hM : 0 < M) {ε : ℝ} (he : 0 < ε) :
    ¬ KleinOpen a m ∧ ∃ d e : ℝ, 0 < d ∧ d < M ∧ 0 < e ∧ e < ε ∧ d + e + e = M :=
  ⟨(klein_open_iff a m).not.mpr (not_lt.mpr ha), continuous_family_soft_daughters hM he⟩

end SubcriticalDM
