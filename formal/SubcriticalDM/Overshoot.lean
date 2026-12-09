import SubcriticalDM.GeometricThreshold
import SubcriticalDM.TransitionSystems

noncomputable section

namespace SubcriticalDM

theorem gap_daughter_bound {x y e : ℝ} (hx : 0 < x)
    (he : (1/2)/x ≤ e) (h : y^2=x^2-2*x*e) : y^2 ≤ x^2-1 := by
  have he' := (div_le_iff₀ hx).1 he
  nlinarith

theorem overshoot_below_gate {x y e : ℝ} (hx : 1 < x) (hb : x < Real.sqrt 2)
    (hy : 0 < y) (he : (1/2)/x ≤ e) (h : y^2=x^2-2*x*e) : y < 1 := by
  have x0 : 0 < x := by linarith
  have hb' : x^2<2 := by
    have hs := Real.sq_sqrt (by norm_num : (0:ℝ)≤2)
    nlinarith [mul_pos (sub_pos.mpr hb) (show 0 < Real.sqrt 2 + x by positivity)]
  have hbound := gap_daughter_bound x0 he h
  by_contra! hy'
  nlinarith [mul_nonneg (sub_nonneg.mpr hy') (show 0 ≤ y+1 by positivity)]

theorem arbitrary_positive_subcritical_daughter {y : ℝ} (hy : 0 < y) (hb : y < 1) :
    ∃ x e : ℝ, 1 < x ∧ x < Real.sqrt 2 ∧ 0 < e ∧
      (1/2)/x ≤ e ∧ y^2=x^2-2*x*e := by
  let x := Real.sqrt (1+y^2)
  have x0 : 0 < x := Real.sqrt_pos.2 (by positivity)
  have hx2 : x^2=1+y^2 := Real.sq_sqrt (by positivity)
  have x1s := (square_threshold (by norm_num : (0:ℝ)≤1) x0).1
    (by nlinarith [sq_pos_of_pos hy])
  have x1 : 1 < x := by simpa using x1s
  have x2 : x < Real.sqrt 2 := by
    have hs := Real.sq_sqrt (by norm_num : (0:ℝ)≤2)
    by_contra! hn
    nlinarith [mul_nonneg (sub_nonneg.mpr hn) (show 0 ≤ x+Real.sqrt 2 by positivity),
      mul_pos (sub_pos.mpr hb) (show 0 < 1+y by positivity)]
  refine ⟨x,(1/2)/x,x1,x2,by positivity,le_rfl,?_⟩
  have hmul : 2*x*((1/2)/x)=1 := by field_simp
  linarith [hx2]

theorem no_positive_daughter_floor {ε : ℝ} (hε : 0 < ε) :
    ∃ x y e : ℝ, 1 < x ∧ 0 < y ∧ y < ε ∧ y < 1 ∧
      (1/2)/x ≤ e ∧ y^2=x^2-2*x*e := by
  let y := min (ε/2) (1/2)
  have hy : 0 < y := lt_min (by positivity) (by norm_num)
  have h1 : y < 1 := lt_of_le_of_lt (min_le_right _ _) (by norm_num)
  have heps : y < ε := lt_of_le_of_lt (min_le_left _ _) (by linarith)
  obtain ⟨x,e,hx,_,_,he,hr⟩ := arbitrary_positive_subcritical_daughter hy h1
  exact ⟨x,y,e,hx,hy,heps,h1,he,hr⟩

end SubcriticalDM
