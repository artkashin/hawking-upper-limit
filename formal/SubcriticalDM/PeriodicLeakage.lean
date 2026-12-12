import SubcriticalDM.Recollapse
import SubcriticalDM.GeometrySpectra

/-! No gravitational field equation is a Lean axiom. -/
noncomputable section
namespace SubcriticalDM

theorem periodic_budget_constant {E : ℝ → ℝ} {T : ℝ} (pos : 0 < T)
    (period : Function.Periodic E T) (decreases : Antitone E)
    {x y : ℝ} (order : x ≤ y) : E x = E y := by
  obtain ⟨n, hn⟩ := exists_nat_gt ((y-x)/T)
  have bound : y ≤ x + n • T := by
    rw [nsmul_eq_mul]
    linarith [(div_lt_iff₀ pos).mp hn]
  exact le_antisymm (by simpa only [(period.nsmul n) x] using decreases bound)
    (decreases order)

theorem cycle_excludes_each_loss {E news matter : ℝ}
    (hn : 0 ≤ news) (hm : 0 ≤ matter)
    (returns : E = E - news - matter) : news = 0 ∧ matter = 0 := by
  constructor <;> linarith

theorem beats_require_rest_energy_variance {p a b : ℝ}
    (lo : 0 < p) (hi : p < 1) (distinct : a ≠ b) :
    0 < p*a^2+(1-p)*b^2-(p*a+(1-p)*b)^2 := by
  have h := mul_pos (mul_pos lo (sub_pos.mpr hi)) (sq_pos_of_ne_zero (sub_ne_zero.mpr distinct))
  linarith only [show p*a^2+(1-p)*b^2-(p*a+(1-p)*b)^2 = p*(1-p)*(a-b)^2 by ring, h]

theorem some_harmonic_crosses {gap ω : ℝ} (hg : 0 ≤ gap) (hw : 0 < ω) :
    ∃ n : ℕ, 0 < n ∧ gap < n*ω := by
  obtain ⟨n, hn⟩ := exists_nat_gt (gap/ω)
  have h : (0 : ℝ) < n := (div_nonneg hg hw.le).trans_lt hn
  exact ⟨n, by exact_mod_cast h, (div_lt_iff₀ hw).mp hn⟩

theorem harmonic_support_scale_invariant {s : ℝ} (hs : 0 < s) (e ω : ℝ) (n : ℕ) :
    0 < s^2*e+n*(s^2*ω) ↔ 0 < e+n*ω := by
  rw [show s^2*e+n*(s^2*ω) = s^2*(e+n*ω) by ring]
  exact mul_pos_iff_of_pos_left (sq_pos_of_pos hs)

theorem open_harmonic_flux_needs_drive {A μ ω : ℝ} (hm : 0 ≤ μ) (hw : μ < ω) :
    0 < drivenFlux A μ ω ↔ A ≠ 0 := by
  constructor
  · intro h he
    simp [he, drivenFlux] at h
  · intro ha
    have pos := hm.trans_lt hw
    exact (driven_flux_positive_iff ha hm pos).mpr ((dispersion_propagating_iff hm pos).mpr hw)

theorem current_balance_no_period {E f : ℝ} (he : 0 < E) (hf : 0 < f) :
    E*(1-f) ≠ E := (one_escape_strict_loss he hf).ne

end SubcriticalDM
