import SubcriticalDM.MassMoments
import SubcriticalDM.Overshoot

noncomputable section

namespace SubcriticalDM

/-- Each pair holds the square root of the mass and its number weight. -/
def populationA : List (ℚ × ℚ) := [(1/5,77/336),(3/5,234/336),(1,25/336)]
def populationB : List (ℚ × ℚ) := [(2/5,214/336),(4/5,122/336)]
def rationalMoment (xs : List (ℚ × ℚ)) (n : ℕ) : ℚ :=
  (xs.map fun p => p.2 * p.1 ^ n).sum
def occupiedMaximum (xs : List (ℚ × ℚ)) : ℚ :=
  xs.foldr (fun p m => max (p.1^2) m) 0

def observedMoments (xs : List (ℚ × ℚ)) : ℚ × ℚ × ℚ × ℚ :=
  (rationalMoment xs 0,rationalMoment xs 2,rationalMoment xs 3,rationalMoment xs 4)

theorem exact_matching_moments : observedMoments populationA = observedMoments populationB := by
  norm_num [observedMoments,rationalMoment,populationA,populationB]

theorem exact_different_maxima :
    occupiedMaximum populationA = 1 ∧ occupiedMaximum populationB = 16/25 := by
  norm_num [occupiedMaximum,populationA,populationB,max_def]

theorem moments_do_not_determine_maximum :
    ¬ ∃ (recover : ℚ × ℚ × ℚ × ℚ → ℚ), ∀ xs, recover (observedMoments xs)=occupiedMaximum xs := by
  rintro ⟨recover,h⟩
  have ha := h populationA
  have hb := h populationB
  rw [exact_matching_moments] at ha
  have he := ha.symm.trans hb
  rw [exact_different_maxima.1,exact_different_maxima.2] at he
  norm_num at he

theorem same_snapshot_distinct_gates :
    ∃ (law : List ℝ) (a b : ℝ), law ≠ [] ∧ a ≠ b ∧
      ExactGate (fun x (_ : Unit) => hardRate a x) a ∧
      ExactGate (fun x (_ : Unit) => hardRate b x) b ∧
      ∀ x ∈ law, Stable (fun m (_ : Unit) => hardRate a m) x ∧
        Stable (fun m (_ : Unit) => hardRate b m) x := by
  have ha := hard_gate_model (Mc := (1:ℝ)) (by norm_num)
  have hb := hard_gate_model (Mc := (2:ℝ)) (by norm_num)
  refine ⟨[1/2],1,2,by simp,by norm_num,ha,hb,?_⟩
  intro x hx
  simp at hx
  subst x
  exact ⟨(stable_iff_subcritical ha).2 (by norm_num),
    (stable_iff_subcritical hb).2 (by norm_num)⟩

def supportRate (M : ℝ) (_ : Unit) : ℝ := by
  classical
  exact if singleSupport (1/2) M then 1 else 0

theorem inverse_gap_consistent_gate : ExactGate supportRate 1 := by
  classical
  refine ⟨by norm_num,?_,?_⟩
  · intro M hM hcap _
    have hnone : ¬ singleSupport (1/2) M := by
      rw [single_support_iff hM]
      nlinarith [mul_nonneg (sub_nonneg.mpr hcap) (show 0 ≤ M+1 by positivity)]
    rw [supportRate,if_neg hnone]
  · intro M hM
    have hs : singleSupport (1/2) M := by
      rw [single_support_iff (by linarith : 0 < M)]
      nlinarith [mul_pos (sub_pos.mpr hM) (show 0 < M+1 by positivity)]
    exact ⟨(),by rw [supportRate,if_pos hs]; norm_num⟩

end SubcriticalDM
