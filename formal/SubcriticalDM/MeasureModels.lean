import SubcriticalDM.TerminalDistributions
import SubcriticalDM.MassMoments

noncomputable section

open MeasureTheory Set

namespace SubcriticalDM

def terminalMeasure (b : ℕ) (Mc : ℝ) : Measure ℝ :=
  (volume.restrict (Ioc 0 Mc)).withDensity (fun x => ENNReal.ofReal (terminalDensity b Mc x))

theorem terminal_measure_zero_atom (b : ℕ) (Mc : ℝ) :
    terminalMeasure b Mc {0} = 0 := by
  unfold terminalMeasure
  rw [withDensity_apply _ (measurableSet_singleton _)]
  rw [Measure.restrict_restrict (measurableSet_singleton _)]
  have he : Ioc (0:ℝ) Mc ∩ {0} = ∅ := by
    ext x
    simp only [mem_inter_iff, mem_Ioc, mem_singleton_iff, mem_empty_iff_false, iff_false]
    rintro ⟨⟨hx,_⟩,rfl⟩
    exact (lt_irrefl _ hx)
  have he' : {0} ∩ Ioc (0:ℝ) Mc = ∅ := by rw [inter_comm,he]
  simp [he,he']

theorem terminal_measure_total {b : ℕ} (hb : 0 < b) {Mc : ℝ} (hM : 0 < Mc) :
    terminalMeasure b Mc univ = 1 := by
  unfold terminalMeasure
  rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
  have hcont : Continuous (terminalDensity b Mc) :=
    continuous_const.mul (continuous_id.pow _)
  have hi : IntervalIntegrable (terminalDensity b Mc) volume 0 Mc :=
    hcont.intervalIntegrable _ _
  have hn : ∀ᵐ x ∂(volume.restrict (Ioc 0 Mc)), 0 ≤ terminalDensity b Mc x := by
    rw [ae_restrict_iff' measurableSet_Ioc]
    exact Filter.Eventually.of_forall fun x hx => terminal_density_nonnegative b hM hx.1.le
  rw [← ofReal_integral_eq_lintegral_ofReal hi.1 hn,
    ← intervalIntegral.integral_of_le hM.le, terminal_density_normalized hb hM]
  norm_num

/-- The nonzero-denominator form of integral Cauchy–Schwarz. Stating all
three integrability premises keeps this lemma valid on infinite measures. -/
theorem integral_product_cauchy {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (f g : X → ℝ) (hf : Integrable (fun x => f x ^ 2) μ)
    (hg : Integrable (fun x => g x ^ 2) μ)
    (hfg : Integrable (fun x => f x * g x) μ) (ha : 0 < ∫ x, f x ^ 2 ∂μ) :
    (∫ x, f x * g x ∂μ)^2 ≤ (∫ x, f x ^ 2 ∂μ) * (∫ x, g x ^ 2 ∂μ) := by
  let A := ∫ x, f x ^ 2 ∂μ
  let B := ∫ x, f x * g x ∂μ
  let C := ∫ x, g x ^ 2 ∂μ
  have hn : 0 ≤ ∫ x, (A*g x - B*f x)^2 ∂μ :=
    integral_nonneg fun _ => sq_nonneg _
  have hid : (fun x => (A*g x - B*f x)^2) =
      fun x => (A^2*g x^2 + B^2*f x^2) - (2*A*B)*(f x*g x) := by
    funext x
    ring
  have hsum : Integrable (fun x => A^2*g x^2 + B^2*f x^2) μ :=
    (hg.const_mul _).add (hf.const_mul _)
  have hcross : Integrable (fun x => (2*A*B)*(f x*g x)) μ := hfg.const_mul _
  have hA : Integrable (fun x => A^2 * g x ^ 2) μ := hg.const_mul _
  have hB : Integrable (fun x => B^2 * f x ^ 2) μ := hf.const_mul _
  rw [hid, integral_sub hsum hcross, integral_add hA hB] at hn
  simp only [integral_const_mul] at hn
  change 0 ≤ A^2*C + B^2*A - (2*A*B)*B at hn
  change B^2 ≤ A*C
  apply (mul_le_mul_left ha).1
  linarith only [hn, show (A^2*C+B^2*A-(2*A*B)*B) = A*(A*C) - A*B^2 by ring]

def measureMoment {X : Type*} [MeasurableSpace X] (μ : Measure X) (mass : X → ℝ)
    (p : ℕ) : ℝ := ∫ x, mass x ^ p ∂μ

/-- The Holtsmark effective mass is no greater than the covariance effective
mass even for infinite total number count. Here r is the square root of mass. -/
theorem measure_effective_middle {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (r : X → ℝ) (h2 : Integrable (fun x => r x^2) μ)
    (h3 : Integrable (fun x => r x^3) μ) (h4 : Integrable (fun x => r x^4) μ)
    (hp : 0 < measureMoment μ r 2) :
    (measureMoment μ r 3 / measureMoment μ r 2)^2 ≤
      measureMoment μ r 4 / measureMoment μ r 2 := by
  have he3 : (fun x => r x * r x^2) = fun x => r x^3 := by
    funext x
    ring
  have he4 : (fun x => (r x^2)^2) = fun x => r x^4 := by
    funext x
    ring
  have h := integral_product_cauchy μ r (fun x => r x^2)
    h2 (he4.symm ▸ h4) (he3.symm ▸ h3) hp
  rw [he3, he4] at h
  rw [div_pow]
  apply (div_le_div_iff₀ (sq_pos_of_pos hp) hp).2
  let I := measureMoment μ r
  change I 3^2 * I 2 ≤ I 4 * (I 2)^2
  have hc : I 3^2 ≤ I 2 * I 4 := h
  calc
    I 3^2 * I 2 ≤ (I 2 * I 4) * I 2 := mul_le_mul_of_nonneg_right hc hp.le
    _ = _ := by ring

/-- The finite-count lower bound follows from two different Cauchy–Schwarz
applications. The hypotheses spell out finiteness and positive denominators. -/
theorem measure_effective_lower {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (r : X → ℝ) (hr : ∀ᵐ x ∂μ, 0 ≤ r x) (h0 : Integrable (fun _ : X => (1:ℝ)) μ)
    (h1 : Integrable r μ) (h2 : Integrable (fun x => r x^2) μ)
    (h3 : Integrable (fun x => r x^3) μ)
    (hp0 : 0 < measureMoment μ r 0) (hp2 : 0 < measureMoment μ r 2) :
    measureMoment μ r 2 / measureMoment μ r 0 ≤
      (measureMoment μ r 3 / measureMoment μ r 2)^2 := by
  let I := measureMoment μ r
  have hp1 : 0 < I 1 := by
    change 0 < ∫ x, r x ^ 1 ∂μ
    simp only [pow_one]
    apply (integral_pos_iff_support_of_nonneg_ae hr h1).2
    have hsq : ∀ᵐ x ∂μ, 0 ≤ r x^2 := Filter.Eventually.of_forall fun x => sq_nonneg (r x)
    have hpos := (integral_pos_iff_support_of_nonneg_ae hsq h2).1 hp2
    refine lt_of_lt_of_le hpos (measure_mono ?_)
    intro x hx hx0
    exact hx (by simp [hx0])
  have ha := integral_product_cauchy μ (fun _ => 1) r (by simpa using h0) h2
    (by simpa using h1) (by simpa [I,measureMoment] using hp0)
  simp only [one_pow,one_mul] at ha
  have h12 : I 1^2 ≤ I 0 * I 2 := by simpa [I,measureMoment] using ha
  have hs : ∀ᵐ x ∂μ, (Real.sqrt (r x))^2 = r x := by
    filter_upwards [hr] with x hx using Real.sq_sqrt hx
  have hs3 : ∀ᵐ x ∂μ, (Real.sqrt (r x)*r x)^2 = r x^3 := by
    filter_upwards [hs] with x hx
    rw [mul_pow,hx]
    ring
  have hs2 : ∀ᵐ x ∂μ, Real.sqrt (r x)*(Real.sqrt (r x)*r x) = r x^2 := by
    filter_upwards [hs] with x hx
    linear_combination (r x) * hx
  have hb := integral_product_cauchy μ (fun x => Real.sqrt (r x))
    (fun x => Real.sqrt (r x) * r x) (h1.congr (Filter.EventuallyEq.symm hs)) (h3.congr (Filter.EventuallyEq.symm hs3))
    (h2.congr (Filter.EventuallyEq.symm hs2)) (by simpa only [integral_congr_ae hs, pow_one, I, measureMoment] using hp1)
  simp only [integral_congr_ae hs2, integral_congr_ae hs3, integral_congr_ae hs] at hb
  have h23 : I 2^2 ≤ I 1 * I 3 := by simpa [I,measureMoment] using hb
  have hpower : I 2^3 ≤ I 0 * I 3^2 := by
    apply (mul_le_mul_right hp2).1
    calc
      I 2^3 * I 2 = (I 2^2)^2 := by ring
      _ ≤ (I 1 * I 3)^2 := pow_le_pow_left₀ (sq_nonneg _) h23 2
      _ = I 1^2 * I 3^2 := by ring
      _ ≤ (I 0 * I 2) * I 3^2 := mul_le_mul_of_nonneg_right h12 (sq_nonneg _)
      _ = (I 0 * I 3^2) * I 2 := by ring
  rw [div_pow]
  apply (div_le_div_iff₀ hp0 (sq_pos_of_pos hp2)).2
  linear_combination hpower

/-- This upper bound uses finite integrable mass moments, without assuming
that the count measure is finite. -/
theorem measure_power_effective_le {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (mass : X → ℝ) (Mc : ℝ) (support : ∀ᵐ x ∂μ, 0 ≤ mass x ∧ mass x ≤ Mc)
    (hi : Integrable mass μ) (h2 : Integrable (fun x => mass x^2) μ)
    (hp : 0 < ∫ x, mass x ∂μ) :
    measureMoment μ mass 2 / (∫ x, mass x ∂μ) ≤ Mc := by
  unfold measureMoment
  apply (div_le_iff₀ hp).2
  rw [← integral_const_mul]
  apply integral_mono_ae h2 (hi.const_mul Mc)
  filter_upwards [support] with x hx
  nlinarith [mul_nonneg hx.1 (sub_nonneg.mpr hx.2)]

/-- The higher-moment lower bound on the cutoff also avoids assuming
finite total number density. Use r = sqrt(mass). -/
theorem measure_stronger_support_bound {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (r : X → ℝ) (Mc : ℝ) (hMc : 0 ≤ Mc)
    (support : ∀ᵐ x ∂μ, 0 ≤ r x ∧ r x ^ 2 ≤ Mc)
    (h3 : Integrable (fun x => r x^3) μ) (h4 : Integrable (fun x => r x^4) μ)
    (hp : 0 < measureMoment μ r 3) :
    (measureMoment μ r 4 / measureMoment μ r 3)^2 ≤ Mc := by
  have hn : 0 ≤ measureMoment μ r 4 := integral_nonneg_of_ae (by
    filter_upwards [support] with x hx using pow_nonneg hx.1 4)
  have hb : measureMoment μ r 4 / measureMoment μ r 3 ≤ Real.sqrt Mc := by
    apply (div_le_iff₀ hp).2
    unfold measureMoment
    rw [← integral_const_mul]
    apply integral_mono_ae h4 (h3.const_mul _)
    filter_upwards [support] with x hx
    have hr : r x ≤ Real.sqrt Mc := Real.le_sqrt_of_sq_le hx.2
    calc
      r x ^ 4 = r x * r x^3 := by ring
      _ ≤ Real.sqrt Mc * r x^3 := mul_le_mul_of_nonneg_right hr (pow_nonneg hx.1 _)
  calc
    _ ≤ (Real.sqrt Mc)^2 := pow_le_pow_left₀ (div_nonneg hn hp.le) hb 2
    _ = Mc := Real.sq_sqrt hMc

end SubcriticalDM
