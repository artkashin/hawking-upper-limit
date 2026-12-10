import SubcriticalDM.GeometricSectors
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-! Atomless mass distributions, inclusive analytic exclusion, and open-channel controls. -/

noncomputable section

open Set Filter MeasureTheory

namespace SubcriticalDM

section MassRepresentation

/-- The window has positive spectral weight and each sharp mass has zero weight. -/
theorem continuous_mass_window {a b : ℝ} (hab : a < b) :
    0 < (volume : Measure ℝ).restrict (Icc a b) univ ∧
      ∀ m : ℝ, (volume : Measure ℝ).restrict (Icc a b) {m} = 0 := by
  refine ⟨?_, fun m => measure_singleton m⟩
  rw [Measure.restrict_apply MeasurableSet.univ, univ_inter, Real.volume_Icc]
  exact ENNReal.ofReal_pos.mpr (sub_pos.mpr hab)

/-- A sharp eigenprofile of multiplication by the mass vanishes on an atomless measure. -/
theorem atomless_mass_eigenprofile_zero (μ : Measure ℝ) [NoAtoms μ] (a : ℝ)
    (ψ : ℝ → ℂ) (eigen : ∀ᵐ m ∂μ, (↑(m - a) : ℂ) * ψ m = 0) : ψ =ᵐ[μ] 0 := by
  filter_upwards [eigen, (countable_singleton a).ae_not_mem μ] with m he hn
  have hsub : m - a ≠ 0 := sub_ne_zero.mpr (by simpa using hn)
  exact (mul_eq_zero.mp he).resolve_left (by exact_mod_cast hsub)

/-- A fixed unit-modulus evolution phase preserves the probability of every mass window. -/
theorem mass_phase_preserves_window (μ : Measure ℝ) (W : Set ℝ) (ψ phase : ℝ → ℂ)
    (unit : ∀ m, ‖phase m‖ = 1) :
    (∫ m in W, ‖phase m * ψ m‖^2 ∂μ) = ∫ m in W, ‖ψ m‖^2 ∂μ := by
  apply integral_congr_ae
  exact Eventually.of_forall fun m => by simp only [norm_mul, unit, one_mul]

end MassRepresentation

section AnalyticExclusion

/-- There is no cancellation between positive rate contributions in a measured channel space. -/
theorem positive_weight_inclusive_zero_iff {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (f weight : X → ℝ) (positive : ∀ᵐ c ∂μ, 0 < weight c)
    (integrable : Integrable (fun c => weight c * f c ^ 2) μ) :
    (∫ c, weight c * f c ^ 2 ∂μ) = 0 ↔ f =ᵐ[μ] 0 := by
  have nn : 0 ≤ᵐ[μ] fun c => weight c * f c ^ 2 :=
    positive.mono fun c hc => mul_nonneg hc.le (sq_nonneg _)
  rw [integral_eq_zero_iff_of_nonneg_ae nn integrable]
  constructor
  · intro h
    filter_upwards [positive, h] with c hw hz
    exact pow_eq_zero ((mul_eq_zero.mp hz).resolve_left hw.ne')
  · intro h
    exact h.mono fun c hc => by simp [show f c = 0 from hc]

/-- A common set of channels of full measure is obtained via countably many dense samples. -/
theorem inclusive_analytic_zero_extends {X : Type*} [MeasurableSpace X] (μ : Measure X)
    {D : Set ℝ} {a b : ℝ} (hc : IsPreconnected D) (hab : a < b) (hI : Ioo a b ⊆ D)
    (samples : ℕ → ℝ) (dense : Ioo a b ⊆ closure (range samples))
    (f weight : ℝ → X → ℝ)
    (analytic : ∀ᵐ c ∂μ, AnalyticOnNhd ℝ (fun m => f m c) D)
    (positive : ∀ n, ∀ᵐ c ∂μ, 0 < weight (samples n) c)
    (integrable : ∀ n, Integrable (fun c => weight (samples n) c * f (samples n) c ^ 2) μ)
    (zero : ∀ n, (∫ c, weight (samples n) c * f (samples n) c ^ 2 ∂μ) = 0) :
    ∀ᵐ c ∂μ, ∀ m ∈ D, f m c = 0 := by
  have hz : ∀ᵐ c ∂μ, ∀ n, f (samples n) c = 0 := ae_all_iff.2 fun n =>
    (positive_weight_inclusive_zero_iff μ _ _ (positive n) (integrable n)).mp (zero n)
  filter_upwards [analytic, hz] with c ha hs
  refine analytic_interval_zero_continues ha hc hab hI ?_
  intro x hx
  have hmaps : (fun m => f m c) '' range samples ⊆ ({0} : Set ℝ) := by
    rintro y ⟨_, ⟨n, rfl⟩, rfl⟩
    exact hs n
  have hy := mem_closure_image (ha x (hI hx)).continuousAt (dense hx)
  exact (isClosed_singleton.closure_eq.subset (closure_mono hmaps hy))

end AnalyticExclusion

section ScatteringAndInfrared

/-- Squared conversion amplitude for a reciprocal two-channel Cayley control. -/
def conversionProbability (x elastic : ℝ) : ℝ :=
  4 * x / ((1 + x)^2 + elastic^2)

/-- Squared elastic amplitude in the same flux-normalized incoming column. -/
def elasticProbability (x elastic : ℝ) : ℝ :=
  ((1 - x)^2 + elastic^2) / ((1 + x)^2 + elastic^2)

theorem scattering_probability_balance {x : ℝ} (elastic : ℝ) (hn : 0 ≤ x) :
    elasticProbability x elastic + conversionProbability x elastic = 1 := by
  have hd : 0 < (1 + x)^2 + elastic^2 := by positivity
  unfold elasticProbability conversionProbability
  field_simp [hd.ne']
  ring

theorem scattering_closed_channel (elastic : ℝ) (h : elastic ≠ 0) :
    conversionProbability 0 elastic = 0 ∧ elasticProbability 0 elastic = 1 ∧
      0 < 4 * elastic^2 / (1 + elastic^2) := by
  refine ⟨by simp [conversionProbability], ?_, by positivity⟩
  simpa [conversionProbability] using scattering_probability_balance elastic (le_refl 0)

theorem scattering_open_channel {x : ℝ} (elastic : ℝ) (hx : 0 < x) :
    0 < conversionProbability x elastic := by
  unfold conversionProbability
  positivity

/-- The square-root spectral boundary weight has a strict kinematic edge. -/
theorem square_root_boundary_support (edge energy : ℝ) :
    (0 < Real.sqrt (energy - edge)) ↔ edge < energy := by
  rw [Real.sqrt_pos, sub_pos]

/-- A finite nonzero leading soft factor neither creates nor removes a hard zero. -/
theorem finite_soft_factor_zero_iff {factor hard : ℂ} (h : factor ≠ 0) :
    factor * hard = 0 ↔ hard = 0 := by simp [mul_eq_zero, h]

/-- Vanishing of a leading factorized term puts no restriction on a subleading remainder. -/
theorem soft_zero_leading_nonzero_remainder (factor : ℝ) {ω : ℝ} (hω : 0 < ω) :
    factor * 0 = 0 ∧ factor * 0 + ω ≠ 0 := by simp [hω.ne']

end ScatteringAndInfrared

section SurfaceBand

/-- The decaying root of the boundary recurrence has modulus (1/|v|). -/
theorem surface_mode_decay_iff {v : ℝ} (hv : v ≠ 0) :
    |1 / v| < 1 ↔ 1 < |v| := by
  rw [abs_div, abs_one, div_lt_one (abs_pos.mpr hv)]

/-- The boundary energy of the negative branch lies strictly below the bulk band. -/
theorem surface_mode_below_bulk {v E : ℝ} (hv : v < -1) :
    E + v + 1 / v < E - 2 := by
  have hn : v < 0 := by linarith
  have hsq : 0 < (v+1)^2 := sq_pos_of_ne_zero (show v+1 ≠ 0 by linarith)
  have he : (v+1)^2 / v = v + 1/v + 2 := by
    apply (div_eq_iff hn.ne).mpr
    rw [add_mul, add_mul, div_mul_cancel₀ _ hn.ne]
    ring
  have hquot := div_neg_of_pos_of_neg hsq hn
  rw [he] at hquot
  linarith

theorem surface_edge_not_decaying (E : ℝ) :
    E + (-1) + 1 / (-1) = E - 2 ∧ ¬ |(1 : ℝ) / (-1)| < 1 := by
  constructor
  · ring
  · norm_num

end SurfaceBand

end SubcriticalDM
