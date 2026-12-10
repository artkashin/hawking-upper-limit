import SubcriticalDM.ContinuousMass

/-! Kinematics and collective-model counterexamples in declared comparison models. -/

noncomputable section

open Set Filter MeasureTheory

namespace SubcriticalDM

/-- Add two future on-shell four-momenta in a Minkowski frame with c = 1. -/
theorem two_null_sum_mass_squared (e₁ e₂ x₁ y₁ z₁ x₂ y₂ z₂ : ℝ)
    (h₁ : e₁ ^ 2 = x₁ ^ 2 + y₁ ^ 2 + z₁ ^ 2)
    (h₂ : e₂ ^ 2 = x₂ ^ 2 + y₂ ^ 2 + z₂ ^ 2) :
    (e₁ + e₂) ^ 2 - ((x₁ + x₂) ^ 2 + (y₁ + y₂) ^ 2 + (z₁ + z₂) ^ 2) =
      2 * (e₁ * e₂ - (x₁ * x₂ + y₁ * y₂ + z₁ * z₂)) := by
  linear_combination h₁ + h₂

/-- For equal-energy quanta, fixed count and energies allow any mass between zero and 2E. -/
theorem fixed_pair_energy_mass_support {energy m : ℝ} (he : 0 < energy)
    (hm : 0 ≤ m) (hu : m ≤ 2 * energy) :
    ∃ c ∈ Icc (-1 : ℝ) 1, m ^ 2 = 2 * energy ^ 2 * (1 - c) := by
  have hd : 0 < 2 * energy ^ 2 := by positivity
  have hs : m ^ 2 ≤ 4 * energy ^ 2 := by nlinarith [mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ 2 * energy + m by linarith)]
  refine ⟨1 - m ^ 2 / (2 * energy ^ 2), ⟨?_, ?_⟩, ?_⟩
  · have h : m ^ 2 / (2 * energy ^ 2) ≤ 2 := (div_le_iff₀ hd).mpr (by nlinarith)
    linarith
  · have h : 0 ≤ m ^ 2 / (2 * energy ^ 2) := by positivity
    linarith
  · field_simp [hd.ne']

/-- Fixed two-particle labeling is compatible with positive mass support and no sharp eigenprofile. -/
theorem fixed_count_atomless_mass {a b : ℝ} (hab : a < b) (target : ℝ) (ψ : ℝ → ℂ)
    (he : ∀ᵐ m ∂((volume : Measure ℝ).restrict (Icc a b)),
      (↑(m - target) : ℂ) * ψ m = 0) :
    0 < (volume : Measure ℝ).restrict (Icc a b) univ ∧
      ψ =ᵐ[(volume : Measure ℝ).restrict (Icc a b)] 0 :=
  ⟨(continuous_mass_window hab).1,
    atomless_mass_eigenprofile_zero ((volume : Measure ℝ).restrict (Icc a b)) target ψ he⟩

/-- With every portrait input explicit, the critical product is fixed by independent coefficients. -/
theorem conditional_corpuscular_scaling {x η f χ C : ℝ}
    (hx : 0 < x) (hη : 0 < η) (hχ : 0 < χ)
    (wavelength ec occupation α : ℝ) (hl : wavelength = 2 * η * x)
    (he : ec = χ / wavelength) (hn : occupation * ec = f * x) (ha : α = C * ec ^ 2) :
    occupation = 2 * f * η * x ^ 2 / χ ∧
      α = C * χ ^ 2 / (4 * η ^ 2 * x ^ 2) ∧ occupation * α = C * f * χ / (2 * η) := by
  have hwavelength : wavelength ≠ 0 := by rw [hl]; positivity
  have he0 : ec ≠ 0 := by rw [he]; exact div_ne_zero hχ.ne' hwavelength
  have hN : occupation = f * x / ec := (eq_div_iff he0).2 hn
  rw [hN, ha, he, hl]
  refine ⟨?_, ?_, ?_⟩ <;> field_simp [hx.ne', hη.ne', hχ.ne'] <;> (try ring) <;> simp

/-- The inferred wavelength from given criticality is itself conditional. -/
theorem assumed_critical_wavelength {wavelength N C χ κ : ℝ} (hl : wavelength ≠ 0)
    (hk : κ ≠ 0) (h : N * (C * (χ / wavelength) ^ 2) = κ) :
    wavelength ^ 2 = C * χ ^ 2 * N / κ := by
  apply (eq_div_iff hk).2
  field_simp [hl] at h
  linear_combination -h

/-- Unit criticality is independent of mass and need not be one. -/
theorem critical_product_is_input :
    (1 : ℝ) * 1 * 1 / (2 * 1) ≠ 1 ∧
      (3 : ℝ) * 1 * 2 / (2 * 1) ≠ 1 := by norm_num

def radiusEnergy (K B R : ℝ) : ℝ := K / R - B / R ^ 3

/-- The prescribed Newtonian competition has a unique positive maximum at s, given K s² = 3B. -/
theorem radius_diagnostic_strict_maximum {K B s R : ℝ} (hK : 0 < K)
    (hs : 0 < s) (hR : 0 < R) (hne : R ≠ s) (hB : K * s ^ 2 = 3 * B) :
    radiusEnergy K B R < radiusEnergy K B s := by
  have hB' : B = K * s ^ 2 / 3 := by linarith
  have hfactor : radiusEnergy K B s - radiusEnergy K B R =
      K * (R - s) ^ 2 * (2 * R + s) / (3 * s * R ^ 3) := by
    rw [hB']
    unfold radiusEnergy
    field_simp [hs.ne', hR.ne']
    ring
  have hpos : 0 < (R - s) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
  have hdiff : 0 < radiusEnergy K B s - radiusEnergy K B R := by rw [hfactor]; positivity
  exact sub_pos.mp hdiff

/-- A negative coefficient of a scale-homogeneous trial energy gives unbounded lowering. -/
theorem negative_dilation_trial_unbounded {q : ℝ} (hq : q < 0) (target : ℝ) :
    ∃ R : ℝ, 0 < R ∧ q / R < target := by
  let d : ℝ := |target| + 1
  have hd : 0 < d := by dsimp [d]; positivity
  refine ⟨-q / d, div_pos (neg_pos.mpr hq) hd, ?_⟩
  have hq0 : q ≠ 0 := hq.ne
  rw [show q / (-q / d) = -d by field_simp [hq0, hd.ne'] ; ring]
  dsimp [d]
  linarith [neg_abs_le target]

/-- At fixed hopping the gap of a real symmetric two-level block cannot close at a finite tilt. -/
theorem finite_two_level_gap_positive (tilt hopping : ℝ) (h : hopping ≠ 0) :
    0 < Real.sqrt (tilt ^ 2 + 4 * hopping ^ 2) := by
  apply Real.sqrt_pos.2
  have hh : 0 < hopping ^ 2 := sq_pos_of_ne_zero h
  positivity

/-- Mode occupation can change through a number-preserving rotation; escape is absent in this control. -/
theorem closed_mode_depletion_no_escape :
    ∃ initialPlus finalPlus initialMinus finalMinus escape : ℝ,
      initialPlus + initialMinus = finalPlus + finalMinus ∧
        finalPlus < initialPlus ∧ escape = 0 ∧ finalMinus > initialMinus := by
  exact ⟨1, 0, 0, 1, 0, by norm_num⟩

/-- In a nearest-neighbor lead a real stationary wave profile has no probability current. -/
theorem real_profile_zero_lead_current (left right hopping : ℝ) :
    2 * hopping * (star (left : ℂ) * (right : ℂ)).im = 0 := by
  simp [Complex.mul_im]

/-- The strict opposite inequality to a fragmentation threshold makes the budget negative. -/
theorem below_fragment_threshold_closed {parent e₁ e₂ ε : ℝ} (h : parent < e₁ + e₂)
    (he : 0 ≤ ε) : parent - e₁ - e₂ - ε < 0 := by linarith

/-- Binding against four free quanta can coexist with an open, count-preserving fragmentation channel. -/
theorem binding_against_free_not_fragmentation_stability :
    (0 : ℝ) < 16/5 ∧ (16/5 : ℝ) < 4 * 1 ∧
      0 < (16/5 : ℝ) - 2 * (11/10) - 1/4 ∧ 0 < (11/10 : ℝ) ∧
      (2 : ℕ) + 2 = 4 := by norm_num

def pairOnlyRate (n g : ℝ) : ℝ := g ^ 2 * (n * (n - 1)) / n ^ 2

def extraChannelRate (n g : ℝ) : ℝ := g ^ 2 * (n * (n - 1) + 1) / n ^ 2

/-- The squared couplings agree through 1/N and have an exact difference of order 1/N². -/
theorem finite_count_rate_difference {n : ℝ} (hn : n ≠ 0) (g : ℝ) :
    pairOnlyRate n g = g ^ 2 * (1 - 1/n) ∧
      extraChannelRate n g - pairOnlyRate n g = g ^ 2 / n ^ 2 := by
  unfold pairOnlyRate extraChannelRate
  constructor <;> field_simp [hn] <;> ring

/-- The two large-N-matching controls disagree about exact single-constituent shutdown. -/
theorem pair_shutdown_not_fixed_by_large_count {g : ℝ} (hg : g ≠ 0) :
    pairOnlyRate 1 g = 0 ∧ 0 < extraChannelRate 1 g := by
  simp [pairOnlyRate, extraChannelRate, sq_pos_of_ne_zero hg]

end SubcriticalDM
