import SubcriticalDM.EvaporatingRays

/-! Conditional algebra for Phase 22. Neither a field equation nor an RSET is postulated. -/
noncomputable section
namespace SubcriticalDM

def radialProjection (ξ a b c d z : ℝ) : ℝ :=
  a*z*(z-2)+b*z^3*(4-3*z)/6+(ξ-c)*z^4*(4*z-5)/5+d*z^5*(6-5*z)/5

def fitFlux (ξ a b c d : ℝ) : ℝ := ξ/20+a/4-b/24-c/20-d/20

def tangentProjection (ξ a k b c d z : ℝ) : ℝ :=
  (radialProjection ξ a b c d z + 2*fitFlux ξ a b c d +
    4*(1-z)*z*(a+z*(k+z*(b+z*(c+z*d))))-ξ*z^4*(1-z))/2

def angularProjection (Q T f s : ℝ) : ℝ :=
  s^2*Q+(1-s^2)*T-2*f*s*(1-s)

theorem angular_projection_identity (ρ P p f s : ℝ) :
    angularProjection (ρ+P-2*f) (ρ+p) f s = ρ+P*s^2+p*(1-s^2)-2*f*s := by
  unfold angularProjection
  ring

theorem angular_projection_bound {Q T f s : ℝ} (hq : Q ≤ -2) (ht : T ≤ -2)
    (hf : 0 ≤ f) (lo : 0 ≤ s) (hi : s ≤ 1) : angularProjection Q T f s ≤ -2 := by
  have h : 0 ≤ 1-s^2 := by nlinarith
  unfold angularProjection
  have hk : 0 ≤ 2*f*s*(1-s) := by have := sub_nonneg.mpr hi; positivity
  linarith [mul_le_mul_of_nonneg_left hq (sq_nonneg s), mul_le_mul_of_nonneg_left ht h]

theorem radial_fit_horizon (ξ a b c d : ℝ) :
    radialProjection ξ a b c d 1 = -4*fitFlux ξ a b c d := by
  unfold radialProjection fitFlux
  ring

theorem maxwell_radial_2018 {z : ℝ} (lo : 0 ≤ z) (hi : z ≤ 1) :
    radialProjection (-1248) 81.80 65.38 (-942.18) 0 z ≤ -9*z := by
  have h := sub_nonneg.mpr hi
  rw [← sub_nonneg]
  have eq : -9*z - radialProjection (-1248) 81.80 65.38 (-942.18) 0 z =
      z*((818/5-9)*(1-z)^5+5*(3681/25-9)*z*(1-z)^4+
      10*(94891/750-9)*z^2*(1-z)^3+10*(74131/1000-9)*z^3*(1-z)^2+
      5*(14609/1250-9)*z^4*(1-z)+(14609/1500-9)*z^5) := by
    unfold radialProjection
    ring
  rw [eq]
  norm_num
  positivity

theorem maxwell_tangent_2018 {z : ℝ} (lo : 2/3 ≤ z) (hi : z ≤ 1) :
    tangentProjection (-1248) 81.80 (-770.42) 65.38 (-942.18) 0 z ≤ -2 := by
  let t := 3*z-2
  have ht : 0 ≤ t := by unfold t; linarith
  have hu : 0 ≤ 1-t := by unfold t; linarith
  rw [← sub_nonneg]
  have eq : -2 - tangentProjection (-1248) 81.80 (-770.42) 65.38 (-942.18) 0 z =
      (45130901/162000-2)*(1-t)^6+6*(47302541/162000-2)*t*(1-t)^5+
      15*(1894981/6480-2)*t^2*(1-t)^4+20*(44325103/162000-2)*t^3*(1-t)^3+
      15*(454247/2000-2)*t^4*(1-t)^2+6*(2550667/18000-2)*t^5*(1-t)+
      (14609/6000-2)*t^6 := by
    unfold tangentProjection radialProjection fitFlux t
    ring
  rw [eq]
  norm_num
  positivity

theorem maxwell_outward_cone_2018 {z s : ℝ} (lo : 2/3 ≤ z) (hi : z ≤ 1)
    (hs : 0 ≤ s) (hs' : s ≤ 1) :
    angularProjection (radialProjection (-1248) 81.80 65.38 (-942.18) 0 z)
      (tangentProjection (-1248) 81.80 (-770.42) 65.38 (-942.18) 0 z)
      (fitFlux (-1248) 81.80 65.38 (-942.18) 0) s ≤ -2 := by
  apply angular_projection_bound _ (maxwell_tangent_2018 lo hi) _ hs hs'
  · linarith [maxwell_radial_2018 (by linarith : 0 ≤ z) hi]
  · norm_num [fitFlux]

theorem inward_dust_projection {ρ : ℝ} (hr : 0 < ρ) :
    0 < ρ + ρ - 2*(-ρ) ∧ ρ + ρ - 2*ρ = 0 := by constructor <;> linarith

theorem defocusing_budget {initial integrated : ℝ} (hi : 0 < initial)
    (h : integrated ≤ 0) : 0 < initial-integrated := by linarith

theorem shell_exchange_formula {gap i o transfer : ℝ} (hg : 0 < gap)
    (dtr : (gap+2*o)*(gap-2*i) = gap*(gap+2*o-2*i-2*transfer)) :
    transfer = 2*o*i/gap := by
  rw [eq_div_iff hg.ne']
  linarith

theorem shell_escape_jump_iff {gap i o : ℝ} (hg : 0 < gap) (ho : 0 < o) :
    0 < o-2*o*i/gap ↔ 2*i < gap := by
  rw [sub_pos, div_lt_iff₀ hg, show 2*o*i = o*(2*i) by ring, mul_lt_mul_iff_of_pos_left ho]

theorem return_window_below_initial_radius {M m i e R : ℝ}
    (ledger : M = m+i+e) (loss : 0 < e) (trapped : R < 2*(m+i)) :
    R < 2*M := by linarith

theorem captured_late_ray_with_earlier_loss :
    ∃ M m i e R : ℝ, 0 < e ∧ 0 < i ∧ 0 < m ∧ M = m+i+e ∧
      2*m < R ∧ R < 2*(m+i) ∧ R < 2*M := by
  exact ⟨10, 8, 1, 1, 17, by norm_num⟩

theorem returned_fraction_leaves_loss {p t : ℝ} (hp : 0 < p) (ht : 0 < t) :
    (1-t)*p < p := by linarith [mul_pos hp ht]


open Filter Topology

theorem regular_positive_luminosity_defocus {α : Type*} {l : Filter α}
    {outgoing ingoing flux : α → ℝ} {limit : ℝ} (pos : 0 < limit)
    (regular : Tendsto outgoing l (𝓝 0)) (lum : Tendsto flux l (𝓝 limit))
    (balance : ∀ x, ingoing x = outgoing x - flux x) :
    ∀ᶠ x in l, ingoing x < 0 := by
  have neg : (0 : ℝ) - limit < 0 := by linarith
  filter_upwards [(regular.sub lum).eventually (gt_mem_nhds neg)] with x hx
  rw [balance]
  exact hx

end SubcriticalDM
