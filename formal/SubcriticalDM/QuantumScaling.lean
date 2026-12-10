import SubcriticalDM.SelfGravitating

/-! Controlled-scale diagnostics and countermodels. No microscopic gravity dynamics is assumed. -/

noncomputable section

open MeasureTheory Set

namespace SubcriticalDM

section Scaling

theorem four_dimensional_action_weights {s : ℝ} (hs : 0 < s) :
    s^4 * (1/s^2) = s^2 ∧
    s^4 * (1/s^2)^2 = 1 ∧
    s^4 * (1/s^2)^3 = 1/s^2 := by
  refine ⟨?_, ?_, ?_⟩ <;> field_simp [hs.ne'] <;> ring

theorem cubic_relative_dilation (c m s : ℝ) :
    c/(s*m)^4 = (c/m^4)/s^4 := by
  rw [mul_pow, div_div, mul_comm (s^4)]

theorem matched_log_independent_of_subtraction_scale {q μ μ₀ : ℝ}
    (hq : 0 < q) (hμ : 0 < μ) (hr : 0 < μ₀) (c β : ℝ) :
    c + 2*β*Real.log (μ/μ₀) + 2*β*Real.log (q/μ) =
      c + 2*β*Real.log (q/μ₀) := by
  rw [Real.log_div (ne_of_gt hμ) (ne_of_gt hr), Real.log_div (ne_of_gt hq) (ne_of_gt hμ),
    Real.log_div (ne_of_gt hq) (ne_of_gt hr)]
  ring

end Scaling

section MetricControl

/-- A perturbation which preserves the endpoint signs cannot remove this root. -/
theorem continuous_sign_bracket_has_root {a b : ℝ} (f : ℝ → ℝ) (hab : a ≤ b)
    (hc : ContinuousOn f (Icc a b)) (hl : f a < 0) (hu : 0 < f b) :
    ∃ x ∈ Ioo a b, f x = 0 := by
  have hz : (0 : ℝ) ∈ Icc (f a) (f b) := ⟨hl.le, hu.le⟩
  obtain ⟨x, ⟨hxa, hxb⟩, h⟩ := intermediate_value_Icc hab hc hz
  refine ⟨x, ⟨?_, ?_⟩, h⟩
  · exact lt_of_le_of_ne hxa (by intro eq; rw [eq, h] at hl; exact lt_irrefl _ hl)
  · exact lt_of_le_of_ne hxb (by intro eq; rw [← eq, h] at hu; exact lt_irrefl _ hu)

/-- The order-reduced metric has a sign-bracketed root if the displayed error bounds hold. -/
theorem close_metric_horizon_persists (δ : ℝ → ℝ)
    (hc : ContinuousOn (fun x => 1 - 1/x + δ x) (Icc (3/4 : ℝ) (5/4)))
    (left : |δ (3/4)| < 1/5) (right : |δ (5/4)| < 1/5) :
    ∃ x ∈ Ioo (3/4 : ℝ) (5/4), 1 - 1/x + δ x = 0 := by
  have hl := (abs_lt.mp left).2
  have hr := (abs_lt.mp right).1
  exact continuous_sign_bracket_has_root _ (by norm_num) hc (by norm_num; linarith)
    (by norm_num; linarith)

/-- Uniform two-sided slope control preserves strict monotonicity on the horizon bracket. -/
theorem close_metric_strictMono (δ : ℝ → ℝ)
    (small : ∀ a ∈ Icc (3/4 : ℝ) (5/4), ∀ b ∈ Icc (3/4 : ℝ) (5/4),
      a < b → δ a - δ b < (16/25)*(b-a)) :
    StrictMonoOn (fun x => 1 - 1/x + δ x) (Icc (3/4 : ℝ) (5/4)) := by
  intro a ha b hb hab
  have ha₀ : 0 < a := by linarith [ha.1]
  have hb₀ : 0 < b := by linarith [hb.1]
  have product : a*b ≤ (5/4 : ℝ)^2 := by
    have h := mul_le_mul ha.2 hb.2 hb₀.le (by norm_num : (0 : ℝ) ≤ 5/4)
    nlinarith
  have hdiv := div_le_div_of_nonneg_left (sub_nonneg.mpr hab.le) (mul_pos ha₀ hb₀) product
  have fixed : (b-a)/((5/4 : ℝ)^2) = (16/25)*(b-a) := by ring
  have difference : 1/a - 1/b = (b-a)/(a*b) := by field_simp
  rw [fixed, ← difference] at hdiv
  linarith [small a ha b hb hab]

/-- First-order areal-gauge toy coefficients tested beyond their perturbative domain. -/
def cubicLapse (x e : ℝ) : ℝ := 1 - 1/x + e/x^7

def cubicRadial (x e : ℝ) : ℝ := 1 - 1/x + (54*x-49)*e/(5*x^7)

theorem cubic_exact_roots_cannot_coincide {x e : ℝ} (hx : x ≠ 0) (he : e ≠ 0) :
    ¬ (cubicLapse x e = 0 ∧ cubicRadial x e = 0) := by
  rintro ⟨hf, hg⟩
  have hident : cubicRadial x e - cubicLapse x e = 54*(x-1)*e/(5*x^7) := by
    unfold cubicRadial cubicLapse
    ring
  rw [hf, hg, sub_self] at hident
  have hnum := (div_eq_zero_iff.mp hident.symm).resolve_right (by positivity)
  have hleft := (mul_eq_zero.mp hnum).resolve_right he
  have hxone := sub_eq_zero.mp ((mul_eq_zero.mp hleft).resolve_left (by norm_num))
  subst x
  exact he (by simpa [cubicLapse] using hf)

theorem cubic_formal_double_root_mismatch :
    let x : ℝ := 6/7
    let e : ℝ := (6/7)^6/7
    cubicLapse x e = 0 ∧ 1/x^2 - 7*e/x^8 = 0 ∧ cubicRadial x e = -9/35 := by
  norm_num [cubicLapse, cubicRadial]

theorem higher_derivative_extra_pole_identity {z : ℝ} (hz : z ≠ 0) (hone : z + 1 ≠ 0) :
    1/(z*(z+1)) = 1/z - 1/(z+1) := by
  field_simp [hz, hone]

end MetricControl

section RunningAndMatching

theorem areal_improvement_root_iff {p : ℝ} :
    (∃ x > 0, x^2-p*x+1 = 0) ↔ 2 ≤ p := by
  constructor
  · rintro ⟨x, hx, root⟩
    by_contra hn
    have hh := mul_pos (sub_pos.mpr (lt_of_not_ge hn)) hx
    nlinarith [sq_nonneg (x-1)]
  · intro hp
    have hdisc : 0 ≤ p^2-4 := by nlinarith
    let d := Real.sqrt (p^2-4)
    have hd : 0 ≤ d := Real.sqrt_nonneg _
    have hsq : d^2 = p^2-4 := Real.sq_sqrt hdisc
    refine ⟨(p+d)/2, by linarith, ?_⟩
    nlinarith

theorem saturating_improvement_always_root {p : ℝ} (hp : 0 < p) :
    ∃ x ∈ Ioo (0 : ℝ) p,
      x*((x^2+p^2)^2+x^2+3*p^2)-p*(x^2+p^2)^2 = 0 := by
  refine continuous_sign_bracket_has_root _ hp.le (by fun_prop) ?_ ?_
  · simp
    positivity
  · ring_nf
    positivity

theorem positive_pole_responses_match_then_differ :
    (2/(2 : ℝ)) = 1/4 + (9/4)/3 ∧
    (2/(2 : ℝ)^2) = 1/4 + (9/4)/3^2 ∧
    2/(3 : ℝ) < (1/4)/2 + (9/4)/4 := by norm_num

end RunningAndMatching

section OperatorControls

/-- Given the endpoint limit and strict monotonicity of the odd contact defect,
its normalizable root can enter only when the endpoint limit becomes negative. -/
theorem odd_contact_root_iff {b : ℝ} (f : ℝ → ℝ) (hb : 0 < b)
    (hc : ContinuousOn f (Icc 0 b)) (hm : StrictMonoOn f (Icc 0 b)) (top : 0 < f b) :
    (∃ x ∈ Ioo 0 b, f x = 0) ↔ f 0 < 0 := by
  constructor
  · rintro ⟨x, hx, root⟩
    have ht := hm (show (0 : ℝ) ∈ Icc 0 b from ⟨le_rfl, hb.le⟩)
      (show x ∈ Icc 0 b from ⟨hx.1.le, hx.2.le⟩) hx.1
    rwa [root] at ht
  · intro low
    exact continuous_sign_bracket_has_root f hb.le hc low top

/-- Two discrete geometry fibers can have an atomless mass in each fiber. -/
theorem two_geometry_fibers_no_sharp_mass (μ : Measure ℝ) [NoAtoms μ] (a : ℝ)
    (ψ χ : ℝ → ℂ)
    (eig : ∀ᵐ m ∂μ, (↑(m-a) : ℂ)*ψ m = 0 ∧ (↑(m-a) : ℂ)*χ m = 0) :
    ∀ᵐ m ∂μ, ψ m = 0 ∧ χ m = 0 := by
  have hψ := atomless_mass_eigenprofile_zero μ a ψ (eig.mono fun _ h => h.1)
  have hχ := atomless_mass_eigenprofile_zero μ a χ (eig.mono fun _ h => h.2)
  exact hψ.and hχ

theorem controlled_perturbation_preserves_nonzero_amplitude {A δ : ℂ}
    (h : ‖δ‖ < ‖A‖) : A + δ ≠ 0 := by
  intro zero
  have he : δ = -A := eq_neg_of_add_eq_zero_right zero
  rwa [he, norm_neg, lt_self_iff_false] at h

end OperatorControls

end SubcriticalDM
