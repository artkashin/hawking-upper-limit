import SubcriticalDM.ContinuousMass
import SubcriticalDM.GeometrySpectra

/-! Scaling, turning-point limitations, and a coupled negative-mode control.
The equilibrium equations of general relativity are not formalized here. -/

namespace SubcriticalDM

section GravitationalScaling

/-- The Newtonian dilation changes both the mass and the localization radius. -/
theorem dilated_mass_radius_product (m r : ℝ) {s : ℝ} (hs : 0 < s) :
    (s*m)*(r/s) = m*r := by
  field_simp [hs.ne']
  ring

theorem dilated_compactness (m : ℝ) {r : ℝ} (s : ℝ) (hr : 0 < r) :
    (s*m)/(r/s) = s^2*(m/r) := by
  field_simp [hr.ne']
  ring

/-- An unrestricted positive solution dilation cannot have a finite positive mass cap. -/
theorem unrestricted_dilations_unbounded {m : ℝ} (hm : 0 < m) (bound : ℝ) :
    ∃ s > 0, bound < s*m := by
  refine ⟨(max bound 0 + 1)/m, by positivity, ?_⟩
  rw [div_mul_cancel₀ _ hm.ne']
  linarith [le_max_left bound 0]

/-- Arbitrarily small positive scaled mass is compatible with arbitrarily large radius. -/
theorem dilute_dilations_small_and_wide {m r ε bound : ℝ} (hm : 0 < m) (hr : 0 < r)
    (he : 0 < ε) (hb : 0 < bound) :
    ∃ s > 0, 0 < s*m ∧ s*m < ε ∧ bound < r/s := by
  let s := min (ε/(2*m)) (r/(2*bound))
  have hs : 0 < s := lt_min (by positivity) (by positivity)
  have hs₁ : s ≤ ε/(2*m) := min_le_left _ _
  have hs₂ : s ≤ r/(2*bound) := min_le_right _ _
  have h₁ := (le_div_iff₀ (show 0 < 2*m by positivity)).mp hs₁
  have h₂ := (le_div_iff₀ (show 0 < 2*bound by positivity)).mp hs₂
  exact ⟨s, hs, mul_pos hs hm, by linarith, (lt_div_iff₀ hs).mpr (by linarith)⟩

end GravitationalScaling

section TurningPoints

/-- The first-law relation makes mass and charge derivatives vanish together. -/
theorem first_law_critical_points {dM dQ ω : ℝ} (hw : 0 < ω) (relation : dM = ω*dQ) :
    dM = 0 ↔ dQ = 0 := by
  rw [relation, mul_eq_zero]
  simp [hw.ne']

/-- At fixed charge budget, free carrier emission is impossible below its rest-energy cost. -/
theorem free_charge_emission_energy_forbidden {loss charge frequency carrier : ℝ}
    (positive : 0 < charge) (below : frequency < carrier)
    (branch : loss = frequency*charge) : ¬ carrier*charge ≤ loss := by
  rw [branch]
  exact not_le_of_gt (mul_lt_mul_of_pos_right below positive)

/-- For a Hessian tangent mapped along the constraint normal, all constrained pairings vanish. -/
theorem constrained_turn_tangent {V : Type*} [AddCommGroup V] [Module ℝ V]
    (L : V →ₗ[ℝ] V) (test : V →ₗ[ℝ] ℝ) {v normal : V} {s : ℝ}
    (tangent : L v = s • normal) (allowed : test normal = 0) : test (L v) = 0 := by
  rw [tangent, map_smul, allowed, smul_zero]

/-- A fold model with coincident mass and charge cannot classify stability by either label. -/
theorem fold_same_mass_and_charge_opposite_sign {peakM peakQ s : ℝ}
    (hs : 0 < s) (hm : s^2 < peakM) (hq : s^2 < peakQ) :
    peakM-s^2 = peakM-(-s)^2 ∧
    peakQ-s^2 = peakQ-(-s)^2 ∧
    0 < peakM-s^2 ∧ 0 < peakQ-s^2 ∧ -s < 0 ∧ 0 < s := by
  exact ⟨by ring, by ring, sub_pos.mpr hm, sub_pos.mpr hq, neg_neg_of_pos hs, hs⟩

/-- A negative squared frequency has a genuine growing solution of x'' + ellx = 0. -/
theorem negative_stiffness_growing_mode {ell : ℝ} (hell : ell < 0) :
    ∃ rate > 0, rate^2 + ell = 0 ∧
      (∀ t : ℝ, HasDerivAt (fun x => Real.exp (rate*x)) (rate*Real.exp (rate*t)) t ∧
        HasDerivAt (fun x => rate*Real.exp (rate*x)) (-ell*Real.exp (rate*t)) t) ∧
      ∀ bound : ℝ, ∃ t ≥ 0, bound < Real.exp (rate*t) := by
  let r := Real.sqrt (-ell)
  have hr : 0 < r := Real.sqrt_pos.mpr (neg_pos.mpr hell)
  have hsq : r^2 = -ell := Real.sq_sqrt (neg_nonneg.mpr hell.le)
  refine ⟨r, hr, by linarith, ?_, ?_⟩
  · intro t
    have hl : HasDerivAt (fun x : ℝ => r*x) r t := by
      simpa using (hasDerivAt_id t).const_mul r
    have h : HasDerivAt (fun x => Real.exp (r*x)) (r*Real.exp (r*t)) t := by
      simpa [Function.comp_def, mul_comm] using (Real.hasDerivAt_exp (r*t)).comp t hl
    refine ⟨h, ?_⟩
    convert h.const_mul r using 1
    rw [← hsq]
    ring
  · intro b
    refine ⟨(max b 0 + 1)/r, by positivity, ?_⟩
    have he := Real.add_one_le_exp (max b 0 + 1)
    rw [mul_div_cancel₀ _ hr.ne']
    linarith [le_max_left b 0]

end TurningPoints

section CoupledMode

/-- Bare detuning needed for a below-band mode of the coupled half-line model. -/
noncomputable def boundaryDetuning (μ g ell : ℝ) : ℝ := ell + g^2 / Real.sqrt (μ^2 - ell)

theorem boundary_detuning_strictMono (μ g : ℝ) :
    StrictMonoOn (boundaryDetuning μ g) (Set.Iio (μ^2)) := by
  intro a _ b hb h
  have hp : 0 < Real.sqrt (μ^2-b) := Real.sqrt_pos.mpr (sub_pos.mpr hb)
  have hs : Real.sqrt (μ^2-b) ≤ Real.sqrt (μ^2-a) := Real.sqrt_le_sqrt (by linarith)
  have hq := div_le_div_of_nonneg_left (sq_nonneg g) hp hs
  unfold boundaryDetuning
  linarith

/-- This instability onset has a strictly positive separation from the radiation edge. -/
theorem boundary_instability_before_radiation_edge {μ a ell : ℝ} (g : ℝ)
    (hμ : 0 < μ) (below : ell < μ^2) (root : boundaryDetuning μ g ell = a) :
    (ell < 0 ↔ a < g^2/μ) ∧ boundaryDetuning μ g 0 = g^2/μ ∧ 0 < μ^2 := by
  have h0 : 0 < μ^2 := by positivity
  have hc : boundaryDetuning μ g 0 = g^2/μ := by
    simp [boundaryDetuning, Real.sqrt_sq_eq_abs, abs_of_pos hμ]
  refine ⟨?_, hc, h0⟩
  have hm := boundary_detuning_strictMono μ g
  constructor
  · intro h
    have hl := hm below h0 h
    rwa [root, hc] at hl
  · intro h
    by_contra hn
    have hl := hm.monotoneOn h0 below (le_of_not_gt hn)
    rw [root, hc] at hl
    linarith

/-- A real exponential spatial tail has zero stationary current factor. -/
theorem real_tail_no_stationary_current (amplitude decay radius : ℝ) :
    let profile : ℂ := ↑(amplitude * Real.exp (-decay*radius))
    let gradient : ℂ := ↑(-decay * (amplitude * Real.exp (-decay*radius)))
    (star profile * gradient).im = 0 := by
  have zero_current (a b : ℝ) : (star (a : ℂ) * (b : ℂ)).im = 0 := by
    simp [Complex.mul_im]
  exact zero_current _ _

end CoupledMode

section ReducedWitnesses

/-- Two distinct width equilibria have opposite curvature signs. -/
theorem width_stationary_curvature_signs {B r₁ r₂ : ℝ} (hB : 0 < B) (h₁ : 0 < r₁)
    (hr : r₁ < r₂) : B*(r₁-r₂)/r₁^4 < 0 ∧ 0 < B*(r₂-r₁)/r₂^4 := by
  have h₂ : 0 < r₂ := h₁.trans hr
  exact ⟨div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg hB (sub_neg.mpr hr)) (by positivity),
    div_pos (mul_pos hB (sub_pos.mpr hr)) (by positivity)⟩

/-- Spreading at fixed norm can make any fixed observation-window fraction small. -/
theorem spread_below_window_fraction {radius ε : ℝ} (hr : 0 < radius) (he : 0 < ε) :
    ∃ width > radius, 0 < radius/width ∧ radius/width < ε := by
  let width := radius + radius/ε + 1
  have hw : radius < width := by dsimp [width]; linarith [div_pos hr he]
  refine ⟨width, hw, div_pos hr (hr.trans hw), (div_lt_iff₀ (hr.trans hw)).mpr ?_⟩
  have hex : radius / ε * ε = radius := div_mul_cancel₀ _ he.ne'
  dsimp [width]
  linarith [mul_pos hr he]

end ReducedWitnesses

end SubcriticalDM
