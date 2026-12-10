import Init.Omega

set_option autoImplicit false

/-!
Phase 1 uses integer resource units and explicitly supplied transition relations.
Physical claims about the model, admissible histories, and amplitudes are hypotheses.
Product comparisons represent ratio bounds only when denominators are positive.
-/
namespace QuantumTransitionExclusion

structure Quantum where
  energy : Nat
  duration : Nat
  durationPositive : 0 < duration

structure Event where
  energy : Nat
  duration : Nat
  volume : Nat
  durationPositive : 0 < duration
  volumePositive : 0 < volume
  outgoing : List Quantum

def AllowsA (cap : Nat) (event : Event) : Prop :=
  ∀ quantum ∈ event.outgoing, quantum.energy ≤ cap

def AllowsB (cap : Nat) (event : Event) : Prop :=
  ∀ quantum ∈ event.outgoing, quantum.energy ≤ cap * quantum.duration

def AllowsC (cap : Nat) (event : Event) : Prop :=
  event.energy ≤ cap * event.duration

def AllowsD (cap : Nat) (event : Event) : Prop :=
  event.energy ≤ cap * (event.volume * event.duration)

structure Dynamics (State Amp : Type) where
  elementary : State → State → Prop
  required : State → State → Nat
  amplitude : State → State → Amp
  zero : Amp

def ExactGate {State Amp : Type} (model : Dynamics State Amp)
    (allows : State → State → Prop) : Prop :=
  ∀ {i f}, model.elementary i f → ¬ allows i f → model.amplitude i f = model.zero

def ExactMaximum {State Amp : Type} (model : Dynamics State Amp) (cap : Nat) : Prop :=
  ∀ {i f}, model.elementary i f → cap < model.required i f →
    model.amplitude i f = model.zero

def Enabled {State Amp : Type} (model : Dynamics State Amp) (i f : State) : Prop :=
  model.elementary i f ∧ model.amplitude i f ≠ model.zero

inductive Sequence {State : Type} (step : State → State → Prop) : State → State → Prop
  | refl (i : State) : Sequence step i i
  | cons {i j f : State} : step i j → Sequence step j f → Sequence step i f

theorem exactMaximumIsAnExactGate {State Amp : Type}
    {model : Dynamics State Amp} {cap : Nat} :
    ExactMaximum model cap ↔ ExactGate model (fun i f => model.required i f ≤ cap) := by
  constructor
  · intro postulate i f elementary fails
    exact postulate elementary (Nat.lt_of_not_ge fails)
  · intro gate i f elementary violates
    exact gate elementary (Nat.not_le_of_lt violates)

theorem excludedHasZeroAmplitude {State Amp : Type}
    {model : Dynamics State Amp} {cap : Nat} {i f : State}
    (postulate : ExactMaximum model cap)
    (elementary : model.elementary i f) (violates : cap < model.required i f) :
    model.amplitude i f = model.zero :=
  postulate elementary violates

theorem enabledHasResourceAtMostCap {State Amp : Type}
    {model : Dynamics State Amp} {cap : Nat} {i f : State}
    (postulate : ExactMaximum model cap) (enabled : Enabled model i f) :
    model.required i f ≤ cap := by
  apply Nat.le_of_not_gt
  intro violates
  exact enabled.2 (excludedHasZeroAmplitude postulate enabled.1 violates)

def NecessaryFloor {History : Type} (admissible : History → Prop)
    (resource : History → Nat) (floor : Nat) : Prop :=
  ∀ history, admissible history → floor ≤ resource history

theorem belowCapHistoryRulesOutAboveCapFloor {History : Type}
    {admissible : History → Prop} {resource : History → Nat} {floor cap : Nat}
    (floorSound : NecessaryFloor admissible resource floor)
    (witness : ∃ history, admissible history ∧ resource history ≤ cap) :
    floor ≤ cap := by
  obtain ⟨history, admissibleHistory, belowCap⟩ := witness
  exact Nat.le_trans (floorSound history admissibleHistory) belowCap

theorem representationIndependentGate {Left Right : Type}
    {representsLeft : Left → Prop} {representsRight : Right → Prop}
    {leftResource : Left → Nat} {rightResource : Right → Nat} {cap : Nat}
    (translate : Left → Right)
    (represented : ∀ l, representsLeft l → representsRight (translate l))
    (complete : ∀ r, representsRight r → ∃ l, representsLeft l ∧ translate l = r)
    (preservesResource : ∀ l, representsLeft l →
      leftResource l = rightResource (translate l)) :
    (∃ l, representsLeft l ∧ leftResource l ≤ cap) ↔
      (∃ r, representsRight r ∧ rightResource r ≤ cap) := by
  constructor
  · intro ⟨l, valid, allowed⟩
    exact ⟨translate l, represented l valid, preservesResource l valid ▸ allowed⟩
  · intro ⟨r, valid, allowed⟩
    obtain ⟨l, leftValid, same⟩ := complete r valid
    refine ⟨l, leftValid, ?_⟩
    rw [preservesResource l leftValid, same]
    exact allowed

def unitQuantum : Quantum := ⟨1, 1, by decide⟩

def pairEvent : Event := ⟨2, 1, 1, by decide, by decide, [unitQuantum, unitQuantum]⟩

theorem pairPassesAAndBButViolatesCAndD :
    AllowsA 1 pairEvent ∧ AllowsB 1 pairEvent ∧
      ¬ AllowsC 1 pairEvent ∧ ¬ AllowsD 1 pairEvent := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro q membership
    have same : q = unitQuantum := by
      simpa [pairEvent] using membership
    subst q
    decide
  · intro q membership
    have same : q = unitQuantum := by
      simpa [pairEvent] using membership
    subst q
    decide
  · change ¬ (2 ≤ 1)
    decide
  · change ¬ (2 ≤ 1)
    decide

theorem balancedNullPairConservesOneDimensionalMomentum (energy : Int) :
    energy + energy = 2 * energy ∧ energy + (-energy) = 0 ∧
      energy * energy - energy * energy = 0 ∧
      energy * energy - (-energy) * (-energy) = 0 := by
  refine ⟨by omega, by omega, by omega, ?_⟩
  rw [Int.neg_mul, Int.mul_neg, Int.neg_neg, Int.sub_self]

theorem commonDurationMakesCImplyB {cap : Nat} {event : Event}
    (eachEnergyAtMostTotal : ∀ q ∈ event.outgoing, q.energy ≤ event.energy)
    (commonDuration : ∀ q ∈ event.outgoing, q.duration = event.duration)
    (eventAllowed : AllowsC cap event) : AllowsB cap event := by
  intro q membership
  rw [commonDuration q membership]
  exact Nat.le_trans (eachEnergyAtMostTotal q membership) eventAllowed

theorem slowerHistoryPassesPowerGate {energy cap : Nat} (capPositive : 0 < cap) :
    ∃ duration : Nat, 0 < duration ∧ energy ≤ cap * duration := by
  have oneLeCap : 1 ≤ cap := capPositive
  refine ⟨energy + 1, by omega, ?_⟩
  calc
    energy ≤ 1 * (energy + 1) := by omega
    _ ≤ cap * (energy + 1) := Nat.mul_le_mul_right _ oneLeCap

theorem proportionalCrossingHasMassIndependentGate
    {releasePerMass durationPerMass cap mass : Nat} (positiveMass : 0 < mass) :
    cap * (durationPerMass * mass) < releasePerMass * mass ↔
      cap * durationPerMass < releasePerMass := by
  rw [← Nat.mul_assoc]
  constructor
  · intro violates
    apply Nat.lt_of_not_ge
    intro reversed
    exact (Nat.not_lt_of_ge (Nat.mul_le_mul_right mass reversed)) violates
  · intro violates
    exact Nat.mul_lt_mul_of_pos_right violates positiveMass

-- Normalized inverse-power model: fixed release and time proportional to mass.
-- The exact critical mass is assumed representable by the chosen integer units.
theorem criticalMassForFixedReleaseAndProportionalDuration
    {release cap durationPerMass criticalMass mass : Nat}
    (positiveCap : 0 < cap) (positiveDurationCoefficient : 0 < durationPerMass)
    (matchingScale : release = (cap * durationPerMass) * criticalMass) :
    cap * (durationPerMass * mass) < release ↔ mass < criticalMass := by
  rw [matchingScale, ← Nat.mul_assoc]
  have positiveCoefficient := Nat.mul_pos positiveCap positiveDurationCoefficient
  constructor
  · intro violates
    apply Nat.lt_of_not_ge
    intro reversed
    exact (Nat.not_lt_of_ge (Nat.mul_le_mul_left _ reversed)) violates
  · intro smaller
    exact Nat.mul_lt_mul_of_pos_left smaller positiveCoefficient

theorem inverseOrientationFollowsFromAntitoneResource {resource : Nat → Nat}
    {cap low high : Nat}
    (antitone : ∀ a b, a ≤ b → resource b ≤ resource a)
    (ordered : low ≤ high) (excludedHigh : cap < resource high) :
    cap < resource low :=
  Nat.lt_of_lt_of_le excludedHigh (antitone low high ordered)

theorem thresholdOrientationAtEquality {resource : Nat → Nat}
    {cap criticalMass mass : Nat} (atCap : resource criticalMass = cap) :
    ((∀ a b, a < b → resource b < resource a) →
      (cap < resource mass ↔ mass < criticalMass)) ∧
    ((∀ a b, a < b → resource a < resource b) →
      (cap < resource mass ↔ criticalMass < mass)) := by
  constructor
  · intro decreasing
    rw [← atCap]
    constructor
    · intro violation
      apply Nat.lt_of_not_ge
      intro reversed
      rcases Nat.eq_or_lt_of_le reversed with equal | smaller
      · exact (Nat.lt_irrefl _) (equal ▸ violation)
      · exact (Nat.not_lt_of_ge (Nat.le_of_lt (decreasing _ _ smaller))) violation
    · exact fun smaller => decreasing _ _ smaller
  · intro increasing
    rw [← atCap]
    constructor
    · intro violation
      apply Nat.lt_of_not_ge
      intro reversed
      rcases Nat.eq_or_lt_of_le reversed with equal | smaller
      · exact (Nat.lt_irrefl _) (equal ▸ violation)
      · exact (Nat.not_lt_of_ge (Nat.le_of_lt (increasing _ _ smaller))) violation
    · exact fun larger => increasing _ _ larger

theorem allChannelStability {State Amp : Type}
    {model : Dynamics State Amp} {cap : Nat} {sector : State → Prop} {i f : State}
    (postulate : ExactMaximum model cap)
    (exitsAboveCap : ∀ {a b}, sector a → model.elementary a b → ¬ sector b →
      cap < model.required a b)
    (startsInSector : sector i)
    (path : Sequence (Enabled model) i f) : sector f := by
  induction path with
  | refl => exact startsInSector
  | @cons a b final step tail propagate =>
    apply propagate
    by_cases inside : sector b
    · exact inside
    · exact False.elim (step.2 (postulate step.1 (exitsAboveCap startsInSector step.1 inside)))

inductive Level where
  | top | middle | ground
  deriving DecidableEq

def toyRequired : Level → Level → Nat
  | .top, .ground => 2
  | _, _ => 1

def toyAmplitude : Level → Level → Bool
  | .top, .middle | .middle, .ground => true
  | _, _ => false

def cascadeModel : Dynamics Level Bool where
  elementary := fun _ _ => True
  required := toyRequired
  amplitude := toyAmplitude
  zero := false

theorem cascadeObeysCap : ExactMaximum cascadeModel 1 := by
  intro i f _ violates
  cases i <;> cases f <;> simp [cascadeModel, toyRequired, toyAmplitude] at violates ⊢

theorem excludedDirectEdgeDoesNotExcludeCascade :
    ¬ Enabled cascadeModel .top .ground ∧
      Sequence (Enabled cascadeModel) .top .ground := by
  constructor
  · intro step
    exact step.2 (excludedHasZeroAmplitude cascadeObeysCap trivial (by decide))
  · have first : Enabled cascadeModel .top .middle := ⟨trivial, by decide⟩
    have second : Enabled cascadeModel .middle .ground := ⟨trivial, by decide⟩
    exact .cons first (.cons second (.refl Level.ground))

end QuantumTransitionExclusion
