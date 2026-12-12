import SubcriticalDM.Counterstream

/-! Conditional finite probability and response tests. No stochastic gravity axioms. -/
noncomputable section
namespace SubcriticalDM

open scoped BigOperators

theorem finite_noise_tail {ι : Type*} (s : Finset ι) (p x : ι → ℝ)
    (pos : ∀ i ∈ s, 0 ≤ p i) (unit : ∑ i ∈ s, p i = 1)
    (center : ∑ i ∈ s, p i * x i = 0)
    {d V : ℝ} (hd : 0 < d) (hv : 0 ≤ V)
    (moment : ∑ i ∈ s, p i * (x i)^2 = V) :
    (∑ i ∈ s, if d ≤ x i then p i else 0) ≤ V / (V+d^2) := by
  have point : ∀ i ∈ s, (if d ≤ x i then p i else 0) * (V+d^2)^2 ≤
      p i * (x i)^2 * d^2 + p i * x i * (2*d*V) + p i * V^2 := by
    intro i hi
    rw [show p i * (x i)^2 * d^2 + p i * x i * (2*d*V) + p i * V^2 =
      p i * (d*x i+V)^2 by ring]
    split_ifs with h
    · apply mul_le_mul_of_nonneg_left _ (pos i hi)
      exact pow_le_pow_left₀ (by positivity) (by nlinarith) 2
    · rw [zero_mul]
      exact mul_nonneg (pos i hi) (sq_nonneg _)
  have bound := Finset.sum_le_sum point
  rw [← Finset.sum_mul, Finset.sum_add_distrib, Finset.sum_add_distrib,
      ← Finset.sum_mul, ← Finset.sum_mul, ← Finset.sum_mul, moment, center, unit] at bound
  have denom : 0 < V+d^2 := by positivity
  rw [le_div_iff₀ denom]
  apply le_of_mul_le_mul_right _ denom
  linarith only [bound]

theorem same_noise_moments :
    (1/2 : ℝ)*(-1)+1/2*1 = 0 ∧ (1/2 : ℝ)*(-1)^2+1/2*1^2 = 1 ∧
    (4/5 : ℝ)*(-1/2)+1/5*2 = 0 ∧ (4/5 : ℝ)*(-1/2)^2+1/5*2^2 = 1 ∧
    (1 : ℝ) < 2 ∧ (1/5 : ℝ) = 1/(1+2^2) := by norm_num

theorem no_tail_and_positive_tail :
    ((1/2 : ℝ)*(if (2 : ℝ) ≤ -1 then 1 else 0)+
      1/2*(if (2 : ℝ) ≤ 1 then 1 else 0) = 0) ∧
    ((4/5 : ℝ)*(if (2 : ℝ) ≤ -1/2 then 1 else 0)+
      1/5*(if (2 : ℝ) ≤ 2 then 1 else 0) = 1/5) := by norm_num

theorem response_crossing_criterion {m g kick scale : ℝ} (hs : 0 < scale) :
    m+scale*(g-kick) < 0 ↔ g+m/scale < kick := by
  have h : m/scale < kick-g ↔ m < (kick-g)*scale := div_lt_iff₀ hs
  constructor
  · intro hn
    have := h.mpr (by linarith)
    linarith
  · intro hn
    have := h.mp (by linarith)
    linarith

theorem adverse_slope_can_still_escape {m g kick scale : ℝ}
    (hs : 0 < scale) (less : kick < g+m/scale) :
    0 < m+scale*(g-kick) := by
  have h := (lt_div_iff₀ hs).mp (show kick-g < m/scale by linarith)
  linarith

theorem small_response_excludes_flip {m δ : ℝ} (small : |δ| < m) :
    0 < m+δ := by linarith [(abs_lt.mp small).1]

theorem weighted_drop_needs_a_drop {ι : Type*} (s : Finset ι) (w d : ι → ℝ)
    (pos : ∀ i ∈ s, 0 ≤ w i) (loss : ∑ i ∈ s, w i * d i < 0) :
    ∃ i ∈ s, d i < 0 := by
  by_contra! h
  exact (not_lt.mpr (Finset.sum_nonneg fun i hi => mul_nonneg (pos i hi) (h i hi))) loss

theorem rst_gaussian_shift (v v₀ width : ℝ) (hw : 0 < width) :
    -(v-v₀)^2/width^2-v =
    -(v-(v₀-width^2/2))^2/width^2-v₀+width^2/4 := by
  field_simp
  ring

theorem rst_slope_tail {a α width draw : ℝ} (hw : 0 < width) :
    a-(draw-α)/width^2 < 0 ↔ α+a*width^2 < draw := by
  rw [sub_neg, lt_div_iff₀ (sq_pos_of_pos hw)]
  constructor <;> intro h <;> linarith

theorem rst_variance_ratio {N width : ℝ} (hn : 0 < N) (hw : 0 < width) :
    (N/24/width^4)/(N/48)^2 = 96/(N*width^4) := by
  field_simp
  ring

theorem correlated_pair_moment (a b : ℝ) :
    ((a+b)/2)^2 = (a^2+2*a*b+b^2)/4 := by ring

theorem equal_marginals_opposite_sums (a : ℝ) (ha : 0 < a) :
    (a+(-a))/2 = 0 ∧ 0 < (a+a)/2 ∧ (-a+(-a))/2 < 0 := by
  constructor
  · ring
  constructor <;> linarith

theorem conformal_phase_weight (μ q : ℝ) :
    (μ-q)^2 - (1-q^2)*(1-μ^2)/2 =
      4*q^2/3 - 2*q*μ + (1-q^2/3)*((3*μ^2-1)/2) := by ring

theorem noise_kernel_beam_scale {a b w L J : ℝ} :
    J/((L*a)*(L*b)^5*(L*w)^2) = (J/(a*b^5*w^2))/L^8 := by
  simp only [div_eq_mul_inv, mul_inv_rev, mul_pow]
  ring

theorem horizon_flux_difference {outward inward stored : ℝ}
    (balance : outward+inward+stored = 0) :
    inward = -outward ↔ stored = 0 := by constructor <;> intro h <;> linarith

theorem photon_noise_survives {n : ℝ} (hn : 0 < n) :
    0 < n*(1+n) ∧ 0 < 1/(1+n) ∧ 1/(1+n) < 1 := by
  refine ⟨by positivity, by positivity, ?_⟩
  rw [div_lt_iff₀ (by positivity : 0 < 1+n)]
  linarith

theorem regular_first_crossing {H H₀ critical a q B S : ℝ}
    (initial : critical < H₀) (increased : H₀ ≤ H)
    (ingoing : a*q < B) (flip : S < 0) :
    critical < H ∧ -B+a*q < 0 ∧ S < 0 :=
  ⟨initial.trans_le increased, by linarith, flip⟩

theorem optical_noise_needed {initial mean δ : ℝ}
    (hi : 0 < initial) (h : mean ≤ 0) (flip : initial-(mean+δ) < 0) :
    initial-mean < δ ∧ initial ≤ initial-mean ∧ 0 < δ := by
  have pos := defocusing_budget hi h
  exact ⟨by linarith, by linarith, by linarith⟩

end SubcriticalDM
