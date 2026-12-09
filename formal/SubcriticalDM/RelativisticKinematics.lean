import SubcriticalDM.Foundations

/-! Conservation in the parent rest frame. The outgoing system carries
energy e and momentum magnitude p. The daughter is on shell. -/

noncomputable section

namespace SubcriticalDM

def OnShellDaughter (M d c e p : ℝ) : Prop :=
  (restEnergy M c - e)^2 - (p*c)^2 = (restEnergy d c)^2

theorem photon_recoil {M d c e p : ℝ} (hM : 0 < M) (hc : 0 < c)
    (h : OnShellDaughter M d c e p) (light : p*c = e) :
    e = (M^2-d^2)*c^2/(2*M) := by
  unfold OnShellDaughter restEnergy at h
  rw [light] at h
  apply (eq_div_iff (by positivity : 2*M ≠ 0)).2
  apply mul_left_cancel₀ (show c^2 ≠ 0 by positivity)
  linear_combination -h

theorem recoil_bounds {M d c e p : ℝ} (hM : 0 < M) (hc : 0 < c)
    (hd : 0 < d) (hlt : d < M) (h : OnShellDaughter M d c e p) (light : p*c = e) :
    0 < e ∧ e < restEnergy M c / 2 := by
  rw [photon_recoil hM hc h light]
  unfold restEnergy
  have hdiff : 0 < M^2-d^2 := by nlinarith [mul_pos (sub_pos.mpr hlt) (show 0 < M+d by positivity)]
  constructor
  · positivity
  · apply (div_lt_iff₀ (by positivity : 0 < 2*M)).2
    nlinarith [mul_pos (sq_pos_of_pos hd) (sq_pos_of_pos hc)]

theorem recoil_zero_daughter {M c e p : ℝ} (hM : 0 < M) (hc : 0 < c)
    (h : OnShellDaughter M 0 c e p) (light : p*c = e) :
    e = restEnergy M c / 2 := by
  rw [photon_recoil hM hc h light]
  unfold restEnergy
  field_simp [ne_of_gt hM]
  ring

theorem balanced_energy {M d c e : ℝ} (h : restEnergy M c = restEnergy d c + e) :
    e = (M-d)*c^2 := by unfold restEnergy at h; linarith only [h, show (M-d)*c^2 = M*c^2-d*c^2 by ring]

theorem conservation_allows_soft_photon {M c ε : ℝ} (hM : 0 < M)
    (hc : 0 < c) (hε : 0 < ε) :
    ∃ d e p : ℝ, 0 < d ∧ d < M ∧ 0 < e ∧ e < ε ∧
      OnShellDaughter M d c e p ∧ p*c=e := by
  let e := min (restEnergy M c / 4) (ε / 2)
  have he : 0 < e := lt_min (by have := restEnergy_pos hM hc; positivity) (by positivity)
  have he' : e < ε := lt_of_le_of_lt (min_le_right _ _) (by linarith)
  have hb : e ≤ M*c^2/4 := min_le_left _ _
  have hp : 0 < M*c^2 := by positivity
  have harg : 0 ≤ M^2-2*M*(e/c^2) := by
    have aux : e/c^2 ≤ M/4 := by
      apply (div_le_iff₀ (sq_pos_of_pos hc)).2
      linarith
    nlinarith [mul_nonneg hM.le (sub_nonneg.mpr aux)]
  let d := Real.sqrt (M^2-2*M*(e/c^2))
  have hd2 : d^2 = M^2-2*M*(e/c^2) := Real.sq_sqrt harg
  have hd0 : 0 ≤ d := Real.sqrt_nonneg _
  have hd : 0 < d := by
    have aux : e/c^2 ≤ M/4 := by
      apply (div_le_iff₀ (sq_pos_of_pos hc)).2
      linarith
    by_contra! h
    have hz : d=0 := le_antisymm h hd0
    rw [hz] at hd2
    nlinarith [mul_nonneg hM.le (sub_nonneg.mpr aux)]
  have out : e/c^2*c^2=e := by field_simp [ne_of_gt hc]
  refine ⟨d,e,e/c,hd,?_,he,he',?_,?_⟩
  · by_contra! h
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ d+M by positivity),
      mul_pos hM (show 0<e/c^2 by positivity)]
  · unfold OnShellDaughter restEnergy
    have hcp : e/c*c=e := by field_simp [ne_of_gt hc]
    rw [hcp]
    calc
      (M*c^2-e)^2-e^2 = (M^2-2*M*(e/c^2))*c^4 := by
        linear_combination 2*M*c^2*out
      _ = (d*c^2)^2 := by rw [← hd2]; ring
  · field_simp [ne_of_gt hc]

theorem balanced_beats_single_cap (M : ℝ) (hM : 0 < M) :
    ∃ d e : ℝ, 0 < d ∧ e > M/2 ∧ d + e = M := by
  exact ⟨M/4,3*M/4,by positivity,by linarith,by ring⟩

end SubcriticalDM
