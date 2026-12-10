import SubcriticalDM.FriedrichsThreshold
import SubcriticalDM.ConfigurationSpace
import SubcriticalDM.RelativisticKinematics
import Mathlib.Analysis.Analytic.IsolatedZeros

/-! Algebraic and analytic channel tests. A zero of one on-shell row alone
does not entail an eigenstate in the domain of an infinite-dimensional operator. -/

noncomputable section

open Set Filter MeasureTheory

namespace SubcriticalDM

def channelRow (row state : ℝ × ℝ) : ℝ := row.1*state.1 + row.2*state.2

def AllChannelsDark (rows : Set (ℝ × ℝ)) (state : ℝ × ℝ) : Prop :=
  ∀ row ∈ rows, channelRow row state = 0

def twoLevelAction (bright dark mix : ℝ) (state : ℝ × ℝ) : ℝ × ℝ :=
  (bright*state.1 + mix*state.2, mix*state.1 + dark*state.2)

theorem bright_dark_model (bright dark g : ℝ) (hg : g ≠ 0) :
    AllChannelsDark {(g,0)} (0,1) ∧
      twoLevelAction bright dark 0 (0,1) = (0,dark) ∧
      channelRow (g,0) (1,0) ≠ 0 := by
  simp [AllChannelsDark, channelRow, twoLevelAction, hg]

theorem fixed_dark_state_persists_under_sector_preserving_changes (bright dark : ℝ)
    (rows : Set (ℝ × ℝ)) (h : ∀ row ∈ rows, row.2 = 0) :
    AllChannelsDark rows (0,1) ∧ twoLevelAction bright dark 0 (0,1) = (0,dark) := by
  constructor
  · intro row hr
    simp [channelRow,h row hr]
  · simp [twoLevelAction]

theorem no_dark_eigenvector_after_mixing {bright dark g mix e : ℝ}
    (hg : g ≠ 0) (hm : mix ≠ 0) (state : ℝ × ℝ)
    (hd : channelRow (g,0) state = 0)
    (he : twoLevelAction bright dark mix state = (e*state.1,e*state.2)) :
    state = (0,0) := by
  rcases state with ⟨a,b⟩
  have ha : a = 0 := (mul_eq_zero.mp (by simpa [channelRow] using hd)).resolve_left hg
  have hf := congrArg Prod.fst he
  have hb : b = 0 := (mul_eq_zero.mp (by simpa [twoLevelAction,ha] using hf)).resolve_left hm
  simp [ha,hb]

theorem independent_channels_kill_common_dark_state {g h : ℝ} (hg : g ≠ 0) (hh : h ≠ 0)
    {state : ℝ × ℝ} (first : channelRow (g,0) state = 0)
    (second : channelRow (0,h) state = 0) : state = (0,0) := by
  rcases state with ⟨a,b⟩
  have ha : a = 0 := (mul_eq_zero.mp (by simpa [channelRow] using first)).resolve_left hg
  have hb : b = 0 := (mul_eq_zero.mp (by simpa [channelRow] using second)).resolve_left hh
  simp [ha,hb]

theorem inclusive_nonnegative_channel_sum_zero {n : ℕ} (a : Fin n → ℝ) :
    (∑ i, (a i)^2) = 0 ↔ ∀ i, a i = 0 := by
  constructor
  · intro h i
    have hh := Finset.single_le_sum (f := fun i => (a i)^2)
      (fun i (_ : i ∈ Finset.univ) => sq_nonneg (a i)) (Finset.mem_univ i)
    rw [h] at hh
    exact pow_eq_zero (le_antisymm hh (sq_nonneg _))
  · intro h
    simp [h]

def embeddedBare (g node : ℝ) : ℝ := (1-g^2)*node+g^2

theorem embedded_tune_isolated {g node target : ℝ} (hg : g^2 ≠ 1)
    (ht : embeddedBare g node = embeddedBare g target) : node = target := by
  have hn : 1-g^2 ≠ 0 := sub_ne_zero.mpr (Ne.symm hg)
  have he : (1-g^2)*(node-target) = 0 := by unfold embeddedBare at ht; linear_combination ht
  exact sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_left hn)

theorem removable_node_equation (g wanted energy : ℝ) :
    (wanted-energy)*(-g*Real.exp (-energy/2)) =
      g*(energy-wanted)*Real.exp (-energy/2) := by ring

theorem tuned_node_norm (g : ℝ) :
    (∫ x, (-g*Real.exp (-x/2))^2 ∂positiveEnergyMeasure) = g^2 := by
  have he : (fun x : ℝ => (-g*Real.exp (-x/2))^2) =
      fun x => g^2 * Real.exp (-x) := by
    funext x
    rw [mul_pow, neg_sq, pow_two (Real.exp _), ← Real.exp_add,
      show -x/2 + -x/2 = -x by ring]
  have hg : (∫ x, Real.exp (-x) ∂positiveEnergyMeasure) = 1 := by
    simpa [positiveEnergyMeasure, Real.Gamma_one] using
      (Real.Gamma_eq_integral (by norm_num : (0:ℝ) < 1)).symm
  rw [he, integral_const_mul, hg, mul_one]

theorem tuned_node_discrete_equation (g wanted : ℝ) :
    embeddedBare g wanted +
      (∫ x, (g*(x-wanted)*Real.exp (-x/2))*(-g*Real.exp (-x/2))
        ∂positiveEnergyMeasure) = wanted := by
  have he : (fun x : ℝ => (g*(x-wanted)*Real.exp (-x/2))*(-g*Real.exp (-x/2))) =
      fun x => g^2 * (wanted*Real.exp (-x) - Real.exp (-x)*x) := by
    funext x
    have h : Real.exp (-x/2) * Real.exp (-x/2) = Real.exp (-x) := by
      rw [← Real.exp_add]
      congr 1
      ring
    linear_combination (g^2*(wanted-x))*h
  have h0 : Integrable (fun x : ℝ => Real.exp (-x)) positiveEnergyMeasure := by
    simpa [positiveEnergyMeasure] using Real.GammaIntegral_convergent (by norm_num : (0:ℝ) < 1)
  have h1 : Integrable (fun x : ℝ => Real.exp (-x)*x) positiveEnergyMeasure := by
    simpa only [positiveEnergyMeasure, show (2:ℝ)-1 = 1 by norm_num, Real.rpow_one] using
      Real.GammaIntegral_convergent (by norm_num : (0:ℝ) < 2)
  have hval0 : (∫ x, Real.exp (-x) ∂positiveEnergyMeasure) = 1 := by
    simpa [positiveEnergyMeasure, Real.Gamma_one] using
      (Real.Gamma_eq_integral (by norm_num : (0:ℝ) < 1)).symm
  have hval1 : (∫ x, Real.exp (-x)*x ∂positiveEnergyMeasure) = 1 := by
    have hg : Real.Gamma 2 = 1 := by
      rw [show (2:ℝ) = 1+1 by norm_num, Real.Gamma_add_one one_ne_zero, Real.Gamma_one, one_mul]
    simpa only [positiveEnergyMeasure, hg, show (2:ℝ)-1 = 1 by norm_num, Real.rpow_one] using
      (Real.Gamma_eq_integral (by norm_num : (0:ℝ) < 2)).symm
  rw [he, integral_const_mul, integral_sub (h0.const_mul _) h1,
    integral_const_mul, hval0, hval1]
  unfold embeddedBare
  ring

theorem node_alone_does_not_match_discrete_equation :
    ∃ node g wrongBare : ℝ, 0 < node ∧ 0 < g ∧
      g*(node-node)*Real.exp (-node/2) = 0 ∧ wrongBare ≠ embeddedBare g node := by
  refine ⟨2,1/2,3,by norm_num,by norm_num,?_⟩
  norm_num [embeddedBare]

theorem analytic_interval_zero_continues {f : ℝ → ℝ} {D : Set ℝ} {a b : ℝ}
    (hf : AnalyticOnNhd ℝ f D) (hc : IsPreconnected D)
    (hab : a < b) (hsub : Ioo a b ⊆ D) (hz : ∀ x ∈ Ioo a b, f x = 0) :
    ∀ x ∈ D, f x = 0 := by
  let m := (a+b)/2
  have hm : m ∈ Ioo a b := ⟨by dsimp [m]; linarith, by dsimp [m]; linarith⟩
  exact hf.eqOn_zero_of_preconnected_of_eventuallyEq_zero hc (hsub hm)
    (Filter.eventually_of_mem (Ioo_mem_nhds hm.1 hm.2) hz)

theorem real_below_gapless_edge_is_not_positive {edge gap : ℝ} (he : edge ≤ 0)
    (hg : 0 < gap) : edge-gap < 0 := by linarith

theorem positive_branch_between_two_defects {J : ℝ → ℝ} {edge bare : ℝ}
    (hEdge : 0 < edge) (hJ : Measurable J) (nn : ∀ x > 0, 0 ≤ J x)
    (hi : MeasureTheory.Integrable (fun x => J x/x) positiveEnergyMeasure) :
    (∃! a : ℝ, a ∈ Ioo 0 edge ∧ friedrichsDefect J edge bare a = 0) ↔
      friedrichsIntegral J edge < bare ∧ bare < edge + friedrichsIntegral J 0 := by
  have anti := friedrichs_defect_strictAnti edge bare hJ nn hi
  have rootIff := friedrichs_root_iff_strict_threshold edge bare hJ nn hi
  constructor
  · rintro ⟨a, ⟨ha',he⟩, _⟩
    constructor
    · have hhh := anti ha'.1.le hEdge.le ha'.2
      rw [he] at hhh
      unfold friedrichsDefect at hhh
      linarith
    · apply rootIff.mp
      refine ⟨a,⟨ha'.1,he⟩,?_⟩
      rintro b ⟨hb,hbe⟩
      exact anti.injOn hb.le ha'.1.le (hbe.trans he.symm)
  · rintro ⟨hl,hu⟩
    obtain ⟨a, ⟨ap,he⟩, _⟩ := rootIff.mpr hu
    have al : a < edge := by
      by_contra! h
      have hh := anti.antitoneOn hEdge.le ap.le h
      rw [he] at hh
      unfold friedrichsDefect at hh
      linarith
    refine ⟨a,⟨⟨ap,al⟩,he⟩,?_⟩
    rintro b ⟨hb,hbe⟩
    exact anti.injOn hb.1.le ap.le (hbe.trans he.symm)

inductive LocalizedStage where
  | stable | excited | daughter
  deriving DecidableEq

def fixedPostPulseStep (a b : LocalizedStage) : Prop :=
  a = .excited ∧ b = .daughter

def excitationPulse (a b : LocalizedStage) : Prop :=
  a = .stable ∧ b = .excited

def modelStageMass (a : LocalizedStage) : ℝ :=
  match a with
  | .stable => 1
  | .excited => 2
  | .daughter => 1/2

theorem fixed_dynamics_reactivation_returns_lower_mass :
    ¬ ConfigurationReach fixedPostPulseStep .stable .daughter ∧
      excitationPulse .stable .excited ∧
      ConfigurationReach fixedPostPulseStep .excited .daughter ∧
      0 < modelStageMass .daughter ∧
      modelStageMass .daughter < modelStageMass .stable := by
  refine ⟨?_,⟨rfl,rfl⟩,.next .start ⟨rfl,rfl⟩,by norm_num [modelStageMass],
    by norm_num [modelStageMass]⟩
  have hi : InvariantSector fixedPostPulseStep (· = .stable) := by
    intro x y h step
    exact False.elim (LocalizedStage.noConfusion (h.symm.trans step.1))
  intro hr
  exact LocalizedStage.noConfusion (reach_preserves_sector hi rfl hr)

theorem reactivation_example_energy_and_recoil :
    modelStageMass .stable * (modelStageMass .stable + 2*(3/2)) =
        (modelStageMass .excited)^2 ∧
    OnShellDaughter (modelStageMass .excited) (modelStageMass .daughter) 1 (15/16) (15/16) := by
  norm_num [modelStageMass, OnShellDaughter, restEnergy]

end SubcriticalDM
