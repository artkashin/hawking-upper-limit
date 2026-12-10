import SubcriticalDM.Foundations
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.MeasureTheory.Integral.DominatedConvergence

/-! Scalar Friedrichs integrals in the energy excess coordinate. The
operator-domain and spectral-measure arguments are developed separately. -/

noncomputable section

open Set MeasureTheory

namespace SubcriticalDM

def positiveEnergyMeasure : Measure ℝ := volume.restrict (Ioi 0)

theorem ae_positive_energy : ∀ᵐ x ∂positiveEnergyMeasure, 0 < x :=
  ae_restrict_mem measurableSet_Ioi

def friedrichsDensity (g s x : ℝ) : ℝ := g^2 * (Real.exp (-x) * x^s)

def friedrichsIntegral (J : ℝ → ℝ) (gap : ℝ) : ℝ :=
  ∫ x, J x / (x + gap) ∂positiveEnergyMeasure

def friedrichsDefect (J : ℝ → ℝ) (edge bare gap : ℝ) : ℝ :=
  edge - gap - bare + friedrichsIntegral J gap

def friedrichsNormCorrection (J : ℝ → ℝ) (gap : ℝ) : ℝ :=
  ∫ x, J x / (x + gap)^2 ∂positiveEnergyMeasure

def friedrichsResidue (J : ℝ → ℝ) (gap : ℝ) : ℝ :=
  (1 + friedrichsNormCorrection J gap)⁻¹

theorem friedrichs_density_nonnegative (g s x : ℝ) (hx : 0 ≤ x) :
    0 ≤ friedrichsDensity g s x := by unfold friedrichsDensity; positivity

theorem friedrichs_density_integrable {g s : ℝ} (h : -1 < s) :
    Integrable (friedrichsDensity g s) positiveEnergyMeasure := by
  have hh : 0 < s + 1 := by linarith
  have hv := (Real.GammaIntegral_convergent hh).const_mul (g^2)
  simpa [friedrichsDensity, positiveEnergyMeasure] using hv

theorem friedrichs_positive_gap_integrable {J : ℝ → ℝ}
    (hi : Integrable J positiveEnergyMeasure) (nn : ∀ x > 0, 0 ≤ J x)
    {a : ℝ} (ha : 0 < a) : Integrable (fun x => J x / (x+a)) positiveEnergyMeasure := by
  have hm : Measurable (fun x : ℝ => (x+a)⁻¹) := by fun_prop
  have hmeas : AEStronglyMeasurable (fun x => J x/(x+a)) positiveEnergyMeasure := by
    simpa [div_eq_mul_inv] using hi.aestronglyMeasurable.mul hm.aestronglyMeasurable
  apply (hi.div_const a).mono' hmeas
  filter_upwards [ae_positive_energy] with x hx
  have hp : 0 < x := hx
  rw [Real.norm_eq_abs, abs_of_nonneg (div_nonneg (nn x hp) (by linarith))]
  exact div_le_div_of_nonneg_left (nn x hp) ha (by linarith)

theorem friedrichs_nonnegative_gap_integrable {J : ℝ → ℝ}
    (hJ : Measurable J) (nn : ∀ x > 0, 0 ≤ J x)
    (hi : Integrable (fun x => J x / x) positiveEnergyMeasure)
    {a : ℝ} (ha : 0 ≤ a) : Integrable (fun x => J x / (x+a)) positiveEnergyMeasure := by
  apply hi.mono' (hJ.div (by fun_prop)).aestronglyMeasurable
  filter_upwards [ae_positive_energy] with x hx
  have hp : 0 < x := hx
  rw [Real.norm_eq_abs, abs_of_nonneg (div_nonneg (nn x hp) (by linarith))]
  exact div_le_div_of_nonneg_left (nn x hp) hp (by linarith)

theorem friedrichs_integral_antitone {J : ℝ → ℝ} (nn : ∀ x > 0, 0 ≤ J x)
    {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b)
    (hai : Integrable (fun x => J x/(x+a)) positiveEnergyMeasure)
    (hbi : Integrable (fun x => J x/(x+b)) positiveEnergyMeasure) :
    friedrichsIntegral J b ≤ friedrichsIntegral J a := by
  apply integral_mono_ae hbi hai
  filter_upwards [ae_positive_energy] with x hx
  have hp : 0 < x := hx
  exact div_le_div_of_nonneg_left (nn x hp) (by linarith) (by linarith)

theorem friedrichs_integral_continuous {J : ℝ → ℝ} (hJ : Measurable J)
    (nn : ∀ x > 0, 0 ≤ J x)
    (hi : Integrable (fun x => J x/x) positiveEnergyMeasure) :
    ContinuousOn (friedrichsIntegral J) (Ici 0) := by
  apply continuousOn_of_dominated (bound := fun x => J x/x)
  · intro a _
    exact (hJ.div (by fun_prop)).aestronglyMeasurable
  · intro a ha
    filter_upwards [ae_positive_energy] with x hx
    have hp : 0 < x := hx
    have hn : 0 ≤ a := ha
    rw [Real.norm_eq_abs, abs_of_nonneg (div_nonneg (nn x hp) (by linarith))]
    exact div_le_div_of_nonneg_left (nn x hp) hp (by linarith)
  · exact hi
  · filter_upwards [ae_positive_energy] with x hx
    refine continuousOn_const.div (continuous_const.add continuous_id).continuousOn ?_
    intro a ha
    have hp : 0 < x := hx
    have hn : 0 ≤ a := ha
    linarith

theorem friedrichs_defect_strictAnti {J : ℝ → ℝ} (edge bare : ℝ)
    (hJ : Measurable J) (nn : ∀ x > 0, 0 ≤ J x)
    (hi : Integrable (fun x => J x/x) positiveEnergyMeasure) :
    StrictAntiOn (friedrichsDefect J edge bare) (Ici 0) := by
  intro a ha b hb hab
  have ham : 0 ≤ a := ha
  have hbm : 0 ≤ b := hb
  have h := friedrichs_integral_antitone nn ham hab.le
    (friedrichs_nonnegative_gap_integrable hJ nn hi ham)
    (friedrichs_nonnegative_gap_integrable hJ nn hi hbm)
  unfold friedrichsDefect
  linarith

theorem friedrichs_root_iff_strict_threshold {J : ℝ → ℝ} (edge bare : ℝ)
    (hJ : Measurable J) (nn : ∀ x > 0, 0 ≤ J x)
    (hi : Integrable (fun x => J x/x) positiveEnergyMeasure) :
    (∃! a : ℝ, 0 < a ∧ friedrichsDefect J edge bare a = 0) ↔
      bare < edge + friedrichsIntegral J 0 := by
  have anti := friedrichs_defect_strictAnti edge bare hJ nn hi
  constructor
  · rintro ⟨a, ⟨ha, he⟩, _⟩
    have hh := anti ((show (0:ℝ) ∈ Ici 0 by simp)) ha.le ha
    rw [he] at hh
    unfold friedrichsDefect at hh
    linarith
  · intro h
    let B := edge + friedrichsIntegral J 0 - bare + 1
    have hB : 0 < B := by dsimp [B]; linarith
    have hzero : 0 < friedrichsDefect J edge bare 0 := by unfold friedrichsDefect; linarith
    have hlow : friedrichsDefect J edge bare B ≤ 0 := by
      have hh := friedrichs_integral_antitone nn (by norm_num : (0:ℝ) ≤ 0) hB.le
        (friedrichs_nonnegative_gap_integrable hJ nn hi le_rfl)
        (friedrichs_nonnegative_gap_integrable hJ nn hi hB.le)
      unfold friedrichsDefect
      dsimp [B]
      linarith
    have hc : ContinuousOn (friedrichsDefect J edge bare) (Ici 0) := by
      unfold friedrichsDefect
      exact ((continuous_const.sub continuous_id).sub continuous_const).continuousOn.add
        (friedrichs_integral_continuous hJ nn hi)
    obtain ⟨a, ha, he⟩ := intermediate_value_Icc' hB.le (hc.mono fun _ hx => hx.1)
      (show 0 ∈ Icc (friedrichsDefect J edge bare B) (friedrichsDefect J edge bare 0)
        from ⟨hlow,hzero.le⟩)
    have hpos : 0 < a := lt_of_le_of_ne ha.1 (by
      intro hx
      rw [← hx] at he
      linarith)
    refine ⟨a, ⟨hpos,he⟩, ?_⟩
    rintro b ⟨hb,hbe⟩
    exact anti.injOn hb.le hpos.le (hbe.trans he.symm)

theorem friedrichs_edge_kernel {g s x : ℝ} (hx : 0 < x) :
    friedrichsDensity g s x / x = g^2 * (Real.exp (-x) * x^(s-1)) := by
  unfold friedrichsDensity
  rw [Real.rpow_sub hx, Real.rpow_one]
  ring

theorem friedrichs_edge_integrable {g s : ℝ} (hs : 0 < s) :
    Integrable (fun x => friedrichsDensity g s x/x) positiveEnergyMeasure := by
  apply ((Real.GammaIntegral_convergent hs).const_mul (g^2)).congr
  filter_upwards [ae_positive_energy] with x hx using (friedrichs_edge_kernel hx).symm

theorem friedrichs_edge_value {g s : ℝ} (hs : 0 < s) :
    friedrichsIntegral (friedrichsDensity g s) 0 = g^2 * Real.Gamma s := by
  rw [friedrichsIntegral, Real.Gamma_eq_integral hs, ← integral_const_mul]
  apply integral_congr_ae
  filter_upwards [ae_positive_energy] with x hx
  simpa using (friedrichs_edge_kernel (g := g) (s := s) hx)

theorem phase11_friedrichs_root (edge bare g : ℝ) :
    (∃! a : ℝ, 0 < a ∧ friedrichsDefect (friedrichsDensity g (1/2)) edge bare a = 0) ↔
      bare < edge + g^2 * Real.sqrt Real.pi := by
  have hs : (0:ℝ) < 1/2 := by norm_num
  have hm : Measurable (friedrichsDensity g (1/2)) := by unfold friedrichsDensity; fun_prop
  rw [friedrichs_root_iff_strict_threshold edge bare hm
    (fun x hx => friedrichs_density_nonnegative _ _ _ hx.le) (friedrichs_edge_integrable hs),
    friedrichs_edge_value hs, Real.Gamma_one_half_eq]

theorem friedrichs_residue_positive_and_le_one {J : ℝ → ℝ} {a : ℝ}
    (nn : ∀ x > 0, 0 ≤ J x)
    (_finite : Integrable (fun x => J x/(x+a)^2) positiveEnergyMeasure) :
    0 < friedrichsResidue J a ∧ friedrichsResidue J a ≤ 1 := by
  have hn : 0 ≤ friedrichsNormCorrection J a := by
    apply integral_nonneg_of_ae
    filter_upwards [ae_positive_energy] with x hx using div_nonneg (nn x hx) (sq_nonneg _)
  have hp : 0 < 1 + friedrichsNormCorrection J a := by linarith
  refine ⟨inv_pos.mpr hp, ?_⟩
  rw [friedrichsResidue, inv_eq_one_div, div_le_one hp]
  linarith

theorem exponential_edge_power_integrable_iff {p : ℝ} :
    Integrable (fun x : ℝ => Real.exp (-x) * x^p) positiveEnergyMeasure ↔ -1 < p := by
  constructor
  · intro hi
    have hi' : IntegrableOn (fun x : ℝ => Real.exp (-x) * x^p) (Ioo 0 1) :=
      IntegrableOn.mono_set hi Ioo_subset_Ioi_self
    have hpow : IntegrableOn (fun x : ℝ => x^p) (Ioo 0 1) := by
      apply (hi'.const_mul (Real.exp 1)).mono' (by fun_prop)
      filter_upwards [ae_restrict_mem measurableSet_Ioo] with x hx
      have hxp : 0 ≤ x^p := Real.rpow_nonneg hx.1.le _
      rw [Real.norm_eq_abs, abs_of_nonneg hxp, ← mul_assoc, ← Real.exp_add]
      exact le_mul_of_one_le_left hxp (Real.one_le_exp_iff.2 (by linarith [hx.2]))
    exact (intervalIntegral.integrableOn_Ioo_rpow_iff zero_lt_one).1 hpow
  · intro h
    simpa using Real.GammaIntegral_convergent (show 0 < p+1 by linarith)

theorem friedrichs_edge_norm_finite_iff {g s : ℝ} (hg : g ≠ 0) :
    Integrable (fun x => friedrichsDensity g s x/(x+0)^2) positiveEnergyMeasure ↔ 1 < s := by
  have he : (fun x => friedrichsDensity g s x/(x+0)^2) =ᵐ[positiveEnergyMeasure]
      (fun x => g^2 * (Real.exp (-x) * x^(s-2))) := by
    filter_upwards [ae_positive_energy] with x hx
    have hp : 0 < x := hx
    simp only [add_zero, friedrichsDensity]
    rw [Real.rpow_sub hp, Real.rpow_two]
    ring
  rw [integrable_congr he]
  constructor
  · intro h
    have inv := h.const_mul (g^2)⁻¹
    have him : Integrable (fun x : ℝ => Real.exp (-x) * x^(s-2)) positiveEnergyMeasure := by
      simpa only [← mul_assoc, inv_mul_cancel₀ (pow_ne_zero 2 hg), one_mul] using inv
    linarith [(exponential_edge_power_integrable_iff.1 him)]
  · intro h
    exact (exponential_edge_power_integrable_iff.2 (by linarith : -1 < s-2)).const_mul _

theorem friedrichs_edge_finite_iff {g s : ℝ} (hg : g ≠ 0) :
    Integrable (fun x => friedrichsDensity g s x/x) positiveEnergyMeasure ↔ 0 < s := by
  constructor
  · intro h
    have he : (fun x => friedrichsDensity g s x/x) =ᵐ[positiveEnergyMeasure]
        (fun x => g^2 * (Real.exp (-x) * x^(s-1))) := by
      filter_upwards [ae_positive_energy] with x hx using (friedrichs_edge_kernel hx)
    have h' := (h.congr he).const_mul (g^2)⁻¹
    have hi : Integrable (fun x : ℝ => Real.exp (-x) * x^(s-1)) positiveEnergyMeasure := by
      simpa only [← mul_assoc, inv_mul_cancel₀ (pow_ne_zero 2 hg), one_mul] using h'
    linarith [(exponential_edge_power_integrable_iff.1 hi)]
  · exact friedrichs_edge_integrable

theorem phase11_edge_norm_diverges {g : ℝ} (hg : g ≠ 0) :
    ¬ Integrable (fun x => friedrichsDensity g (1/2) x/(x+0)^2) positiveEnergyMeasure := by
  rw [friedrichs_edge_norm_finite_iff hg]
  norm_num

theorem friedrichs_positive_gap_norm_integrable {J : ℝ → ℝ}
    (hi : Integrable J positiveEnergyMeasure) (nn : ∀ x > 0, 0 ≤ J x)
    {a : ℝ} (ha : 0 < a) :
    Integrable (fun x => J x/(x+a)^2) positiveEnergyMeasure := by
  have hm : Measurable (fun x : ℝ => ((x+a)^2)⁻¹) := by fun_prop
  have hmeas : AEStronglyMeasurable (fun x => J x/(x+a)^2) positiveEnergyMeasure := by
    simpa [div_eq_mul_inv] using hi.aestronglyMeasurable.mul hm.aestronglyMeasurable
  apply (hi.div_const (a^2)).mono' hmeas
  filter_upwards [ae_positive_energy] with x hx
  rw [Real.norm_eq_abs, abs_of_nonneg (div_nonneg (nn x hx) (sq_nonneg _))]
  exact div_le_div_of_nonneg_left (nn x hx) (sq_pos_of_pos ha)
    (pow_le_pow_left₀ ha.le (by linarith) 2)

end SubcriticalDM
