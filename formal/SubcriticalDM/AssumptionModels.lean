import SubcriticalDM.Counterexamples
import SubcriticalDM.PopulationDynamics

noncomputable section

namespace SubcriticalDM

structure Couplings (State : Type*) where
  gravitational : State → Prop
  electromagneticallyTransparent : State → Prop

theorem maximal_stable_mass {Ch : Type*} {rate : ℝ → Ch → ℝ} {Mc : ℝ}
    (gate : ExactGate rate Mc) : Stable rate Mc ∧ ∀ M, Stable rate M → M ≤ Mc := by
  refine ⟨(stable_iff_subcritical gate).2 ⟨gate.1,le_rfl⟩,?_⟩
  exact fun M h => ((stable_iff_subcritical gate).1 h).2

theorem gate_allows_nongravitating_model :
    ∃ C : Couplings ℝ, ExactGate (fun M (_ : Unit) => hardRate 1 M) 1 ∧
      Stable (fun M (_ : Unit) => hardRate 1 M) (1/2) ∧ ¬ C.gravitational (1/2) := by
  have gate := hard_gate_model (Mc := (1:ℝ)) (by norm_num)
  exact ⟨⟨fun _ => False,fun _ => False⟩,gate,
    (stable_iff_subcritical gate).2 (by norm_num),not_false⟩

/-- The channel labels carry daughter mass and photon energy in c = 1 units.
Assign positive rate to the supported reduced-mass histories in this model. -/
def historyRate (M : ℝ) (channel : ℝ × ℝ) : ℝ := by
  classical
  exact if 0 < channel.1 ∧ (1/2)/M ≤ channel.2 ∧
    channel.1^2 = M^2 - 2*M*channel.2 then 1 else 0

theorem inverse_gap_history_gate : ExactGate historyRate 1 := by
  classical
  refine ⟨by norm_num, ?_, ?_⟩
  · intro M hM hcap ch
    have hnone : ¬ singleSupport (1/2) M := by
      rw [single_support_iff hM]
      nlinarith [mul_nonneg (sub_nonneg.mpr hcap) (show 0 ≤ M+1 by positivity)]
    exact if_neg fun h => hnone ⟨ch.2,ch.1,h⟩
  · intro M hM
    have hs : singleSupport (1/2) M := by
      rw [single_support_iff (by linarith : 0 < M)]
      nlinarith [mul_pos (sub_pos.mpr hM) (show 0 < M+1 by positivity)]
    obtain ⟨e,d,h⟩ := hs
    exact ⟨(d,e), by rw [historyRate,if_pos h]; norm_num⟩

theorem consistent_activation_with_positive_terminal :
    ∀ d : ℝ, 0 < d → d < 1 → ∃ M e : ℝ,
      1 < M ∧ 0 < historyRate M (d,e) ∧ Stable historyRate d := by
  classical
  intro d hd hlt
  obtain ⟨M,e,hM,_,_,he,hkin⟩ := arbitrary_positive_subcritical_daughter hd hlt
  refine ⟨M,e, hM, ?_, (stable_iff_subcritical inverse_gap_history_gate).2 ⟨hd,hlt.le⟩⟩
  rw [historyRate, if_pos (show 0 < d ∧ (1/2)/M ≤ e ∧ d^2 = M^2 - 2*M*e from
    ⟨hd,he,hkin⟩)]
  norm_num

/-- A time switch makes a channel identically zero after it is switched off. -/
def switchedRate (close time : ℝ) : ℝ := if time < close then 1 else 0

theorem finite_time_channel_closure (close : ℝ) :
    (∀ time < close, 0 < switchedRate close time) ∧
      ∀ time ≥ close, switchedRate close time = 0 := by
  constructor
  · intro time h
    simp [switchedRate,h]
  · intro time h
    simp [switchedRate,not_lt.mpr h]

/-- A positive exponential survival law can converge to zero while never
vanishing at finite time. This is separate from the switched channel. -/
theorem exponential_survival_is_positive :
    (∀ t : ℝ, 0 < Real.exp (-t)) ∧
      Filter.Tendsto (fun t : ℝ => Real.exp (-t)) Filter.atTop (nhds 0) := by
  exact ⟨fun t => Real.exp_pos _, Real.tendsto_exp_atBot.comp Filter.tendsto_neg_atTop_atBot⟩

theorem absorbed_energy_can_reactivate {Ch : Type*} {rate : ℝ → Ch → ℝ} {Mc M e : ℝ}
    (gate : ExactGate rate Mc) (stable : Stable rate M) (he : 0 ≤ e)
    (excites : Mc^2 < M*(M+2*e)) :
    ∃ ch, 0 < rate (Real.sqrt (M*(M+2*e))) ch := by
  have harg : 0 ≤ M*(M+2*e) := mul_nonneg stable.1.le (by linarith [stable.1])
  have hs := Real.sq_sqrt harg
  have hMc := gate.1
  apply gate.2.2
  by_contra! h
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0≤Mc+Real.sqrt (M*(M+2*e)) by positivity)]

theorem positive_average_does_not_exclude_small_transition :
    ∃ hi lo w budget : ℝ,
      0 < w ∧ w < 1 ∧ w*hi+(1-w)*lo>budget ∧ 0<lo ∧ lo≤budget := by
  exact ⟨4,1/2,1/2,1,by norm_num,by norm_num,by norm_num,by norm_num,by norm_num⟩

end SubcriticalDM
