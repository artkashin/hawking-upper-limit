import SubcriticalDM.Foundations

open scoped BigOperators

noncomputable section

namespace SubcriticalDM

def rootMoment {ι : Type*} (s : Finset ι) (w r : ι → ℝ) (n : ℕ) : ℝ :=
  ∑ i ∈ s, w i * r i ^ n

/-- Here the physical mass of mark i is (r i)^2. -/
theorem root_moment_nonneg {ι : Type*} (s : Finset ι) (w r : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hr : ∀ i ∈ s, 0 ≤ r i) (n : ℕ) :
    0 ≤ rootMoment s w r n :=
  Finset.sum_nonneg fun i hi => mul_nonneg (hw i hi) (pow_nonneg (hr i hi) _)

theorem root_moment_cauchy {ι : Type*} (s : Finset ι) (w r : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hr : ∀ i ∈ s, 0 ≤ r i) (a b k : ℕ)
    (heq : 2*k = a+b) :
    rootMoment s w r k ^ 2 ≤ rootMoment s w r a * rootMoment s w r b := by
  unfold rootMoment
  apply Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul s
  · exact fun i hi => mul_nonneg (hw i hi) (pow_nonneg (hr i hi) _)
  · exact fun i hi => mul_nonneg (hw i hi) (pow_nonneg (hr i hi) _)
  · intro i _
    rw [mul_pow,← pow_mul, Nat.mul_comm k 2, heq, pow_add]
    ring

theorem effective_mass_bounds {ι : Type*} (s : Finset ι) (w r : ι → ℝ) (Mc : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (cap : ∀ i ∈ s, r i ^ 2 ≤ Mc)
    (hn : 0 < rootMoment s w r 0) (hρ : 0 < rootMoment s w r 2) :
    rootMoment s w r 2 / rootMoment s w r 0 ≤
        (rootMoment s w r 3 / rootMoment s w r 2)^2 ∧
      (rootMoment s w r 3 / rootMoment s w r 2)^2 ≤
        rootMoment s w r 4 / rootMoment s w r 2 ∧
      rootMoment s w r 4 / rootMoment s w r 2 ≤ Mc := by
  let I := rootMoment s w r
  change I 2 / I 0 ≤ (I 3 / I 2)^2 ∧ (I 3 / I 2)^2 ≤ I 4 / I 2 ∧ I 4 / I 2 ≤ Mc
  have h12 : I 1^2 ≤ I 0 * I 2 := root_moment_cauchy s w r hw hr 0 2 1 (by decide)
  have h23 : I 2^2 ≤ I 1 * I 3 := root_moment_cauchy s w r hw hr 1 3 2 (by decide)
  have h34 : I 3^2 ≤ I 2 * I 4 := root_moment_cauchy s w r hw hr 2 4 3 (by decide)
  have h3 := root_moment_nonneg s w r hw hr 3
  have hpower : I 2^3 ≤ I 0 * I 3^2 := by
    apply (mul_le_mul_right hρ).1
    calc
      I 2^3 * I 2 = (I 2^2)^2 := by ring
      _ ≤ (I 1 * I 3)^2 := pow_le_pow_left₀ (by positivity) h23 2
      _ = I 1^2 * I 3^2 := by ring
      _ ≤ (I 0 * I 2) * I 3^2 := mul_le_mul_of_nonneg_right h12 (by positivity)
      _ = (I 0 * I 3^2) * I 2 := by ring
  refine ⟨?_,?_,?_⟩
  · rw [div_pow]
    apply (div_le_div_iff₀ hn (sq_pos_of_pos hρ)).2
    linear_combination hpower
  · rw [div_pow]
    apply (div_le_div_iff₀ (sq_pos_of_pos hρ) hρ).2
    linear_combination I 2 * h34
  · apply (div_le_iff₀ hρ).2
    unfold I rootMoment
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i hi
    calc
      w i * r i ^ 4 = r i^2 * (w i * r i^2) := by ring
      _ ≤ Mc * (w i * r i^2) := mul_le_mul_of_nonneg_right (cap i hi)
        (mul_nonneg (hw i hi) (sq_nonneg _))

theorem stronger_support_bound {ι : Type*} (s : Finset ι) (w r : ι → ℝ) (Mc : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (hc : 0 ≤ Mc) (cap : ∀ i ∈ s, r i ^ 2 ≤ Mc)
    (h3 : 0 < rootMoment s w r 3) :
    (rootMoment s w r 4 / rootMoment s w r 3)^2 ≤ Mc := by
  have h4 := root_moment_nonneg s w r hw hr 4
  have hb : rootMoment s w r 4 / rootMoment s w r 3 ≤ Real.sqrt Mc := by
    apply (div_le_iff₀ h3).2
    unfold rootMoment
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i hi
    have hi' : r i ≤ Real.sqrt Mc := Real.le_sqrt_of_sq_le (cap i hi)
    calc
      w i * r i^4 = r i * (w i*r i^3) := by ring
      _ ≤ Real.sqrt Mc * (w i*r i^3) :=
        mul_le_mul_of_nonneg_right hi' (mul_nonneg (hw i hi) (pow_nonneg (hr i hi) 3))
  calc
    _ ≤ (Real.sqrt Mc)^2 := pow_le_pow_left₀ (div_nonneg h4 h3.le) hb 2
    _ = Mc := Real.sq_sqrt hc

end SubcriticalDM
