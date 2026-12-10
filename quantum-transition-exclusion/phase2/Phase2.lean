import Phase1

set_option autoImplicit false

/-!
Theorems use abstract states, integer charges, and exact integer energy
bookkeeping. They constrain models of formation and survival. The actual
gravitational states, channel completeness, and matrix elements are inputs.
-/
namespace QuantumTransitionExclusion.Phase2

open QuantumTransitionExclusion

inductive Regime where
  | semiclassical | quantumGravity | elementary
  deriving DecidableEq

structure Particle where
  mass : Nat
  energy : Nat
  charge : Int
  massLeEnergy : mass ≤ energy

structure Production where
  parent : Particle
  parentAtRest : parent.energy = parent.mass
  remnant : Particle
  companions : List Particle
  energyConserved :
    parent.energy = remnant.energy + (companions.map Particle.energy).sum
  chargeConserved :
    parent.charge = remnant.charge + (companions.map Particle.charge).sum

theorem productionNeedsEnergyAboveSumOfRestMasses (event : Production) :
    event.remnant.mass + (event.companions.map Particle.mass).sum ≤
      event.parent.mass := by
  have cumulative : ∀ companions : List Particle,
      (companions.map Particle.mass).sum ≤ (companions.map Particle.energy).sum := by
    intro companions
    induction companions with
    | nil => exact Nat.le_refl 0
    | cons first tail lower =>
      simp only [List.map_cons, List.sum_cons]
      exact Nat.add_le_add first.massLeEnergy lower
  rw [← event.parentAtRest, event.energyConserved]
  exact Nat.add_le_add event.remnant.massLeEnergy (cumulative event.companions)

theorem positiveCompanionEnergyRequiresStrictMassOrdering (event : Production)
    (positive : 0 < (event.companions.map Particle.energy).sum) :
    event.remnant.mass < event.parent.mass := by
  rw [← event.parentAtRest, event.energyConserved]
  have atMost := event.remnant.massLeEnergy
  omega

theorem neutralParentWithNeutralCompanionsHasNeutralRemnant (event : Production)
    (neutral : event.parent.charge = 0)
    (companionsNeutral : (event.companions.map Particle.charge).sum = 0) :
    event.remnant.charge = 0 := by
  have balance := event.chargeConserved
  rw [neutral, companionsNeutral, Int.add_zero] at balance
  exact balance.symm

theorem totalWidthZeroRequiresEveryChannelZero {widths : List Nat}
    (zeroTotal : widths.sum = 0) :
    ∀ width ∈ widths, width = 0 := by
  induction widths with
  | nil => simp
  | cons first rest tail =>
    simp only [List.sum_cons] at zeroTotal
    intro width membership
    rcases List.mem_cons.mp membership with same | inRest
    · omega
    · exact tail (by omega) width inRest

theorem conservationAlongSequences {State Charge : Type}
    {step : State → State → Prop} (charge : State → Charge)
    (conserved : ∀ {i f}, step i f → charge i = charge f)
    {i f : State} (path : Sequence step i f) :
    charge i = charge f := by
  induction path with
  | refl => rfl
  | cons edge _ inductiveResult => exact (conserved edge).trans inductiveResult

theorem lightestInConservedSectorCannotLoseMass
    {State Charge : Type} {step : State → State → Prop} {i f : State}
    (charge : State → Charge) (mass : State → Nat)
    (conserved : ∀ {a b}, step a b → charge a = charge b)
    (lightest : ∀ state, charge state = charge i → mass i ≤ mass state)
    (path : Sequence step i f) :
    mass i ≤ mass f :=
  lightest f (conservationAlongSequences charge conserved path).symm

theorem formationAndConditionalSurvival {State Amp : Type}
    {model : Dynamics State Amp} {cap : Nat} {sector : State → Prop}
    {initial remnant : State}
    (formation : Enabled model initial remnant)
    (postulate : ExactMaximum model cap)
    (exitNeedsHighResource : ∀ {a b}, sector a → model.elementary a b → ¬ sector b →
      cap < model.required a b)
    (remnantInSector : sector remnant) :
    Enabled model initial remnant ∧
      ∀ final, Sequence (Enabled model) remnant final → sector final := by
  exact ⟨formation, fun _ path =>
    allChannelStability postulate exitNeedsHighResource remnantInSector path⟩

def sameReleaseFast : Event := ⟨4, 1, 1, by decide, by decide, []⟩
def sameReleaseSlow : Event := ⟨4, 4, 1, by decide, by decide, []⟩

theorem equalEnergyAndVolumeDoNotFixPowerGate :
    sameReleaseFast.energy = sameReleaseSlow.energy ∧
    sameReleaseFast.volume = sameReleaseSlow.volume ∧
    ¬ AllowsC 1 sameReleaseFast ∧ AllowsC 1 sameReleaseSlow := by
  refine ⟨rfl, rfl, ?_, ?_⟩
  · change ¬ (4 ≤ 1)
    decide
  · change 4 ≤ 4
    decide

inductive Endpoint where
  | parent | remnant | dispersed
  deriving DecidableEq

def toyEnabled : Endpoint → Endpoint → Prop
  | .parent, .remnant => True
  | _, _ => False

theorem stableButInaccessibleFromAnotherPreparation :
    Sequence toyEnabled .parent .remnant ∧
    (∀ final, Sequence toyEnabled .remnant final → final = .remnant) ∧
    ¬ Sequence toyEnabled .dispersed .remnant := by
  have stays {source : Endpoint}
      (noEdge : ∀ final, ¬ toyEnabled source final) {final : Endpoint}
      (path : Sequence toyEnabled source final) : final = source := by
    cases path with
    | refl => rfl
    | cons edge _ => exact (noEdge _ edge).elim
  have captureEdge : toyEnabled Endpoint.parent Endpoint.remnant := trivial
  refine ⟨.cons captureEdge (.refl Endpoint.remnant), ?_, ?_⟩
  · intro final path
    exact stays (source := .remnant) (fun _ impossible => impossible) path
  · intro path
    have wrong := stays (source := .dispersed) (fun _ impossible => impossible) path
    cases wrong

def StepClosed {State : Type} (step : State → State → Prop)
    (sector : State → Prop) : Prop :=
  ∀ {i f}, sector i → step i f → sector f

def PathClosed {State : Type} (step : State → State → Prop)
    (sector : State → Prop) : Prop :=
  ∀ {i f}, sector i → Sequence step i f → sector f

theorem pathClosureIffStepClosure {State : Type}
    {step : State → State → Prop} {sector : State → Prop} :
    PathClosed step sector ↔ StepClosed step sector := by
  constructor
  · intro invariant i f inside edge
    exact invariant inside (.cons edge (.refl f))
  · intro closed i f inside path
    induction path with
    | refl => exact inside
    | cons edge _ propagate => exact propagate (closed inside edge)

theorem noDecayPathIffInvariantBarrier {State : Type}
    {step : State → State → Prop} {initial decay : State} :
    (¬ Sequence step initial decay) ↔
      ∃ sector : State → Prop, sector initial ∧ ¬ sector decay ∧
        StepClosed step sector := by
  constructor
  · intro noPath
    refine ⟨fun state => ¬ Sequence step state decay, noPath, ?_, ?_⟩
    · intro stays
      exact stays (.refl decay)
    · intro i f cannotDecay edge route
      exact cannotDecay (.cons edge route)
  · intro ⟨sector, starts, outside, closed⟩ path
    have remains : ∀ {i f}, sector i → Sequence step i f → sector f := by
      intro i f inside chain
      induction chain with
      | refl => exact inside
      | cons edge _ propagate => exact propagate (closed inside edge)
    exact outside (remains starts path)

theorem missingDirectEdgeDoesNotRuleOutDecayPath :
    ¬ Enabled cascadeModel .top .ground ∧
      Sequence (Enabled cascadeModel) .top .ground :=
  excludedDirectEdgeDoesNotExcludeCascade

-- The same abstract label type can carry either relation, even when it models
-- a continuum. This statement does not assert the existence of physical states.
theorem identicalMassLabelSpaceSupportsDifferentConnectivity {Mass : Type}
    (initial final : Mass) (different : initial ≠ final) :
    (∃ point : Mass, point = final) ∧
      (¬ Sequence (fun a b : Mass => a = b) initial final) ∧
      Sequence (fun _ _ : Mass => True) initial final := by
  refine ⟨⟨final, rfl⟩, ?_, .cons trivial (.refl final)⟩
  intro path
  exact different (conservationAlongSequences (fun mass => mass) (fun edge => edge) path)

def SupportsChannel (incomingEnergy threshold : Nat) (couples : Prop) : Prop :=
  threshold < incomingEnergy ∧ couples

theorem sameChannelLawSupportsDifferentRegimes {early late threshold : Nat}
    {couples : Prop} (nonzeroCoupling : couples)
    (earlyBelow : early ≤ threshold) (lateAbove : threshold < late) :
    ¬ SupportsChannel early threshold couples ∧ SupportsChannel late threshold couples := by
  exact ⟨fun earlyChannel => Nat.not_lt_of_ge earlyBelow earlyChannel.1,
    ⟨lateAbove, nonzeroCoupling⟩⟩

theorem matchingPowerLawExponentsCancel
    {releaseScale clockScale cap mass exponent : Nat} (positiveMass : 0 < mass) :
    cap * (clockScale * mass^exponent) < releaseScale * mass^exponent ↔
      cap * clockScale < releaseScale :=
  proportionalCrossingHasMassIndependentGate (Nat.pow_pos positiveMass)

theorem powerScalingOrientationAtMatchingCap
    {power : Nat → Nat} {cap criticalMass mass : Nat} (atCap : power criticalMass = cap) :
    ((∀ a b, a < b → power b < power a) → (cap < power mass ↔ mass < criticalMass)) ∧
    ((∀ a b, a < b → power a < power b) → (cap < power mass ↔ criticalMass < mass)) :=
  thresholdOrientationAtEquality atCap

end QuantumTransitionExclusion.Phase2
