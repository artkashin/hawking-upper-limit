import SubcriticalDM.Foundations

/-! All-channel stability and resource exclusion. Rates and admissibility
are independent of the kinematic equations. -/

noncomputable section

namespace SubcriticalDM

def Stable {Ch : Type*} (rate : ℝ → Ch → ℝ) (M : ℝ) : Prop :=
  0 < M ∧ ∀ ch, rate M ch = 0

def ExactGate {Ch : Type*} (rate : ℝ → Ch → ℝ) (Mc : ℝ) : Prop :=
  0 < Mc ∧ (∀ M, 0 < M → M ≤ Mc → ∀ ch, rate M ch = 0) ∧
    ∀ M, Mc < M → ∃ ch, 0 < rate M ch

theorem stable_iff_subcritical {Ch : Type*} {rate : ℝ → Ch → ℝ} {M Mc : ℝ}
    (gate : ExactGate rate Mc) : Stable rate M ↔ 0 < M ∧ M ≤ Mc := by
  constructor
  · rintro ⟨hp,hs⟩
    refine ⟨hp,?_⟩
    by_contra! h
    obtain ⟨ch,hch⟩ := gate.2.2 M h
    rw [hs ch] at hch
    exact (lt_irrefl _ hch)
  · rintro ⟨hp,hm⟩
    exact ⟨hp,gate.2.1 M hp hm⟩

def hardRate (Mc M : ℝ) : ℝ := if M ≤ Mc then 0 else 1

theorem hard_gate_model {Mc : ℝ} (h : 0 < Mc) :
    ExactGate (fun M (_ : Unit) => hardRate Mc M) Mc := by
  refine ⟨h,?_,?_⟩
  · intro M _ hm _
    simp [hardRate,hm]
  · intro M hm
    exact ⟨(),by simp [hardRate,not_le.mpr hm]⟩

def twoChannelRate (M : ℝ) (ch : Bool) : ℝ :=
  if ch then 1 else hardRate 1 M

theorem electromagnetic_silence_not_stable {M : ℝ} (h : M ≤ 1) :
    twoChannelRate M false = 0 ∧ ¬ Stable twoChannelRate M := by
  refine ⟨by simp [twoChannelRate,hardRate,h],?_⟩
  rintro ⟨_,hs⟩
  simpa [twoChannelRate] using hs true

theorem positive_rate_not_stable {Ch : Type*} {rate : ℝ → Ch → ℝ} {M : ℝ} {ch : Ch}
    (h : 0 < rate M ch) : ¬ Stable rate M := by
  rintro ⟨_,hs⟩
  exact (ne_of_gt h) (hs ch)

theorem arbitrarily_small_positive_suppression {ε : ℝ} (hε : 0 < ε) :
    ∃ M : ℝ, 0 < M ∧ 0 < 1/(1+M) ∧ 1/(1+M) < ε := by
  refine ⟨1/ε,by positivity,by positivity,?_⟩
  apply (div_lt_iff₀ (by positivity : 0<1+1/ε)).2
  have inv : ε * (1/ε) = 1 := by field_simp [ne_of_gt hε]
  nlinarith

structure History (State : Type*) where
  initial : State
  final : State
  required : ℝ
  producingRadiation : Prop

def ReducesMass {State : Type*} (mass : State → ℝ) (h : History State) : Prop :=
  mass h.final < mass h.initial

def Admissible {State : Type*} (available : State → ℝ) (h : History State) : Prop :=
  h.required ≤ available h.initial

theorem resource_floor_excludes {State : Type*} {mass available : State → ℝ}
    {s : State} {floor : ℝ}
    (hfloor : ∀ h : History State, h.initial=s → ReducesMass mass h → floor ≤ h.required)
    (hgap : available s < floor) :
    ¬ ∃ h : History State, h.initial=s ∧ ReducesMass mass h ∧ Admissible available h := by
  rintro ⟨h,hi,hr,ha⟩
  unfold Admissible at ha
  rw [hi] at ha
  exact (not_le_of_gt hgap) ((hfloor h hi hr).trans ha)

theorem high_typical_resource_allows_low_history :
    ∃ high low : History ℝ, high.initial=low.initial ∧
      ReducesMass id high ∧ ReducesMass id low ∧ high.required>high.initial ∧
      Admissible id low := by
  exact ⟨⟨1,1/2,2,True⟩,⟨1,1/2,1/2,True⟩,rfl,
    by norm_num [ReducesMass],by norm_num [ReducesMass],by norm_num,by norm_num [Admissible]⟩

theorem commuting_projection_iterate {V : Type*} {p f : V → V} (h : Function.Commute p f)
    {v : V} (hv : p v=v) (n : ℕ) : p ((f^[n]) v) = (f^[n]) v := by
  induction n with
  | zero => exact hv
  | succ n ih =>
    rw [Function.iterate_succ_apply', h, ih]

theorem outside_projection_unreachable {V : Type*} {p f : V → V} (h : Function.Commute p f)
    {v w : V} (hv : p v=v) (hw : p w≠w) (n : ℕ) : (f^[n]) v ≠ w := by
  intro heq
  have hh := commuting_projection_iterate h hv n
  exact hw (heq ▸ hh)

end SubcriticalDM
