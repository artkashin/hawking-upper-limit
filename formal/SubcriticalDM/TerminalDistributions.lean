import SubcriticalDM.Foundations
import Mathlib.Analysis.SpecialFunctions.Integrals

noncomputable section

open MeasureTheory Filter Topology
open scoped BigOperators

namespace SubcriticalDM

/-- Density on the interval [0, Mc]. Set b=1 for balanced uniform emission
and b=2 for uniform photon energy with recoil. -/
def terminalDensity (b : ℕ) (Mc y : ℝ) : ℝ :=
  ((b:ℝ)/Mc^b) * y^(b-1)

def terminalCDF (b : ℕ) (Mc y : ℝ) : ℝ := (y/Mc)^b

theorem terminal_density_nonnegative (b : ℕ) {Mc x : ℝ} (hM : 0 < Mc) (hx : 0 ≤ x) :
    0 ≤ terminalDensity b Mc x := by unfold terminalDensity; positivity

theorem probability_integral {b : ℕ} (hb : 0 < b) {Mc y : ℝ} (hM : 0 < Mc) :
    (∫ x in (0:ℝ)..y, terminalDensity b Mc x) = terminalCDF b Mc y := by
  unfold terminalDensity terminalCDF
  rw [intervalIntegral.integral_const_mul, integral_pow, Nat.sub_add_cancel hb]
  simp only [zero_pow (Nat.ne_of_gt hb),sub_zero,div_pow]
  have hb' : (b:ℝ) ≠ 0 := by exact_mod_cast Nat.ne_of_gt hb
  field_simp [hb', ne_of_gt hM]
  ring

theorem terminal_density_normalized {b : ℕ} (hb : 0 < b) {Mc : ℝ} (hM : 0 < Mc) :
    (∫ x in (0:ℝ)..Mc, terminalDensity b Mc x)=1 := by
  simp [probability_integral hb hM,terminalCDF,ne_of_gt hM]

theorem terminal_mean {b : ℕ} (hb : 0 < b) {Mc : ℝ} (hM : 0 < Mc) :
    (∫ x in (0:ℝ)..Mc, x * terminalDensity b Mc x) = (b:ℝ)/(b+1)*Mc := by
  have heq : (fun x : ℝ => x*terminalDensity b Mc x) =
      fun x => ((b:ℝ)/Mc^b)*x^b := by
    funext x
    unfold terminalDensity
    have hpow : x*x^(b-1)=x^b := by
      rw [mul_comm,← pow_succ,Nat.sub_add_cancel hb]
    calc
      _ = ((b:ℝ)/Mc^b)*(x*x^(b-1)) := by ring
      _ = _ := by rw [hpow]
  rw [heq,intervalIntegral.integral_const_mul,integral_pow]
  simp only [zero_pow (Nat.succ_ne_zero b),sub_zero,pow_succ]
  field_simp [ne_of_gt hM]
  ring

theorem terminal_zero_cdf {b : ℕ} (hb : 0 < b) {Mc : ℝ} :
    terminalCDF b Mc 0 = 0 := by simp [terminalCDF,Nat.ne_of_gt hb]

theorem collective_quantile {Mc p : ℝ} (hMc : 0 < Mc) :
    terminalCDF 1 Mc (Mc*p) = p := by
  unfold terminalCDF
  field_simp

theorem recoil_quantile {Mc p : ℝ} (hMc : 0 < Mc) (hp : 0 ≤ p) :
    terminalCDF 2 Mc (Mc*Real.sqrt p) = p := by
  have h : Mc*Real.sqrt p/Mc=Real.sqrt p := by field_simp
  simpa [terminalCDF,h] using Real.sq_sqrt hp

theorem mass_weighted_density {b : ℕ} (hb : 0 < b) {Mc y : ℝ} (hM : 0 < Mc) :
    y * terminalDensity b Mc y / ((b:ℝ)/(b+1)*Mc) = terminalDensity (b+1) Mc y := by
  have hb' : (b:ℝ) ≠ 0 := by exact_mod_cast Nat.ne_of_gt hb
  unfold terminalDensity
  simp only [Nat.add_sub_cancel, Nat.cast_add, Nat.cast_one, pow_succ]
  have hy : y*y^(b-1)=y^b := by rw [← mul_comm,← pow_succ,Nat.sub_add_cancel hb]
  field_simp [hb',ne_of_gt hM]
  calc
    _ = (↑b+1)*↑b*Mc^(b+1)*(y*y^(b-1)) := by ring
    _ = _ := by rw [hy,pow_succ]; ring

/-- Within a fixed parent above threshold the ratio of the two CDFs is
independent of parent. This algebra is the discrete mass-space version of
the exponential log-overshoot identity. -/
theorem crossing_factorization (b : ℕ) {Mc x y : ℝ} (hM : 0 < Mc) (hx : 0 < x) :
    (y/x)^b=(Mc/x)^b*terminalCDF b Mc y := by
  unfold terminalCDF
  rw [← mul_pow]
  congr 1
  field_simp
  ring

theorem integrated_parent_independence {ι : Type*} (s : Finset ι) (w parent : ι → ℝ)
    (b : ℕ) {Mc y : ℝ} (hM : 0 < Mc) (hx : ∀ i ∈ s, 0 < parent i) :
    (∑ i ∈ s, w i*(y/parent i)^b) =
      (∑ i ∈ s, w i*(Mc/parent i)^b)*terminalCDF b Mc y := by
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i hi
  rw [crossing_factorization b hM (hx i hi)]
  ring

theorem geometric_survival_bound {s : ℕ → ℝ} {q : ℝ} (hq : 0 ≤ q)
    (hs : s 0 ≤ 1) (step : ∀ n, s (n+1) ≤ q*s n) (n : ℕ) :
    s n ≤ q^n := by
  induction n with
  | zero => simpa
  | succ n ih =>
    exact (step n).trans ((mul_le_mul_of_nonneg_left ih hq).trans_eq (by ring))

theorem eventual_crossing {s : ℕ → ℝ} {q : ℝ} (hq : 0 ≤ q) (hq1 : q < 1)
    (hs : s 0 ≤ 1) (hs0 : ∀ n, 0 ≤ s n) (step : ∀ n, s (n+1) ≤ q*s n) :
    Tendsto s atTop (𝓝 0) :=
  tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds
    (tendsto_pow_atTop_nhds_zero_of_lt_one hq hq1) hs0
    (geometric_survival_bound hq hs step)

/-- The probability bookkeeping is explicit rather than derived from a
path-space measure: each new cohort has the same conditional terminal CDF. -/
theorem first_entry_cdf_limit {surv cdf : ℕ → ℝ} {F : ℝ}
    (h0 : surv 0=1) (c0 : cdf 0=0)
    (step : ∀ n, cdf (n+1)=cdf n+(surv n-surv (n+1))*F)
    (limit : Tendsto surv atTop (𝓝 0)) :
    Tendsto cdf atTop (𝓝 F) := by
  have invariant : ∀ n, cdf n=(1-surv n)*F := by
    intro n
    induction n with
    | zero => simp [h0,c0]
    | succ n ih =>
      rw [step,ih]
      ring
  have hone : Tendsto (fun _ : ℕ => (1:ℝ)) atTop (𝓝 1) := tendsto_const_nhds
  have ht := (hone.sub limit).mul (tendsto_const_nhds :
    Tendsto (fun _ : ℕ => F) atTop (𝓝 F))
  rw [funext invariant]
  simpa only [sub_zero,one_mul] using ht

theorem uniform_crossing_chance_bounded {b : ℕ} {Mc parent bound : ℝ}
    (hc : 0 < Mc) (hp : 0 < parent) (hb : parent ≤ bound) :
    (Mc/bound)^b ≤ (Mc/parent)^b := by
  have bound_pos := hp.trans_le hb
  apply pow_le_pow_left₀ (div_nonneg hc.le bound_pos.le)
  apply (div_le_div_iff₀ bound_pos hp).2
  exact mul_le_mul_of_nonneg_left hb hc.le

/-- With the indicated first-entry bookkeeping and a uniform lower hit
probability, the conditional power-law CDF is the global first-hit limit. -/
theorem uniform_first_hit_law {surv cdf : ℕ → ℝ} {b : ℕ} {Mc bound y : ℝ}
    (hc : 0 < Mc) (hb : Mc < bound) (s0 : surv 0=1) (c0 : cdf 0=0)
    (nn : ∀ n, 0 ≤ surv n)
    (loss : ∀ n, surv (n+1) ≤ (1-(Mc/bound)^b)*surv n)
    (step : ∀ n, cdf (n+1)=cdf n+(surv n-surv (n+1))*terminalCDF b Mc y) :
    Tendsto cdf atTop (𝓝 (terminalCDF b Mc y)) := by
  have hbound := hc.trans hb
  have hp : 0 < Mc/bound := div_pos hc hbound
  have hp1 : Mc/bound ≤ 1 := (div_le_iff₀ hbound).2 (by simpa using hb.le)
  have hpp : (Mc/bound)^b ≤ 1 := by
    simpa using pow_le_pow_left₀ hp.le hp1 b
  apply first_entry_cdf_limit s0 c0 step
  exact eventual_crossing (sub_nonneg.mpr hpp) (by linarith [pow_pos hp b]) s0.le nn loss

theorem fixed_fraction_has_distinct_endings :
    (1:ℚ)<101/100 ∧ (1:ℚ)<13/10 ∧
    0<(73/100:ℚ)*(101/100) ∧ (73/100:ℚ)*(101/100)<1 ∧
    0<(73/100:ℚ)*(13/10) ∧ (73/100:ℚ)*(13/10)<1 ∧
    (73/100:ℚ)*(101/100)≠(73/100:ℚ)*(13/10) := by norm_num

end SubcriticalDM
