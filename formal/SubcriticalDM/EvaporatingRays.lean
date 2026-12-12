import SubcriticalDM.Recollapse

/-! RST post-pulse inequalities and four-dimensional budget comparisons. -/
noncomputable section
namespace SubcriticalDM

theorem crossing_fraction {x : ℝ} (hx : 0 < x) :
    (1/(15360*Real.pi*x^2))*(2*x)/x = 1/(7680*Real.pi*x^2) := by
  field_simp
  ring

theorem recoil_radiation_compactness {M R e : ℝ} (hm : 0 < M) (outside : 2*M ≤ R)
    (cap : 2*e ≤ M) : 2*e/R ≤ 1/2 := by
  have hr : 0 < R := by linarith
  rw [div_le_div_iff₀ hr (by norm_num : (0 : ℝ) < 2)]
  linarith

theorem no_double_counted_horizon {M R shell core : ℝ} (hm : 0 < M)
    (outside : 2*M < R) (budget : core+shell ≤ M) :
    2*(core+shell)/R < 1 := by
  have hr : 0 < R := by linarith
  rw [div_lt_iff₀ hr]
  linarith

theorem rst_postpulse_marginal {B a A : ℝ} (regular : a < A) :
    (B-a)/(A-a) = 0 ↔ B = a := by
  rw [div_eq_zero_iff, or_iff_left (sub_ne_zero.mpr regular.ne'), sub_eq_zero]

theorem rst_no_retrapping {a X Y k : ℝ} (ha : 0 < a) (hx : 0 < X)
    (later : X < Y) (exterior : 0 ≤ X*k-a) : 0 < Y*k-a := by
  have hk : 0 < k := by
    by_contra! h
    linarith [mul_nonpos_of_nonneg_of_nonpos hx.le h]
  linarith [mul_lt_mul_of_pos_right later hk]

theorem rst_trapped_signs {B a A q : ℝ} (regular : a < A)
    (inner : B < a) (ingoing : a*q < B) :
    (B-a)/(A-a) < 0 ∧ (-B+a*q)/(A-a) < 0 := by
  constructor <;> apply div_neg_of_neg_of_pos _ (sub_pos.mpr regular) <;> linarith

theorem rst_regular_horizon_shrinks {a x y m : ℝ} (ha : 0 < a) (order : x < y) :
    m-a*y < m-a*x := by linarith [mul_lt_mul_of_pos_left order ha]

theorem rst_flux_positive {a q : ℝ} (ha : 0 < a) (hq : 0 < q) (hl : q < 1) :
    0 < a*(1-q^2) := mul_pos ha (by nlinarith)

theorem rst_terminal_balance {a q m : ℝ} (ha : 0 < a) (hl : q < 1) :
    m < a*(m/a+1-q) ∧ a*(m/a+1-q) - a*(1-q) = m := by
  have id : a*(m/a+1-q) = m+a*(1-q) := by field_simp; ring
  rw [id]
  exact ⟨lt_add_of_pos_right _ (mul_pos ha (sub_pos.mpr hl)), by ring⟩

end SubcriticalDM
