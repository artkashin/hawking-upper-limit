import Phase2

set_option autoImplicit false

/-!
Phase 3 checks finite charge and energy ledgers and exact transition predicates.
Masses, couplings, channel existence and the resource law are external inputs.
-/
namespace QuantumTransitionExclusion.Phase3

open QuantumTransitionExclusion
open QuantumTransitionExclusion.Phase2

def WithinParity (oddParticles : Nat) : Prop := oddParticles % 2 = 0

theorem singleOddAndEvenCompanionsCannotBeProduced {companions : Nat}
    (even : WithinParity companions) : ¬ WithinParity (1 + companions) := by
  unfold WithinParity at *
  omega

theorem pairAndEvenCompanionsPreserveParity {companions : Nat}
    (even : WithinParity companions) : WithinParity (2 + companions) := by
  unfold WithinParity at *
  omega

structure PairBudget where
  parent : Nat
  remnant : Nat
  firstEnergy : Nat
  secondEnergy : Nat
  accompanyingEnergy : Nat
  firstOnShell : remnant ≤ firstEnergy
  secondOnShell : remnant ≤ secondEnergy
  balance : parent = firstEnergy + secondEnergy + accompanyingEnergy

theorem pairRequiresTwiceRestMass (event : PairBudget) :
    2 * event.remnant ≤ event.parent := by
  have first := event.firstOnShell
  have second := event.secondOnShell
  have total := event.balance
  omega

theorem positiveExtraEnergyRequiresStrictPairThreshold (event : PairBudget)
    (extra : 0 < event.accompanyingEnergy) : 2 * event.remnant < event.parent := by
  have first := event.firstOnShell
  have second := event.secondOnShell
  have total := event.balance
  omega

theorem thresholdLeavesNoExcessEnergy (event : PairBudget)
    (threshold : event.parent = 2 * event.remnant) :
    event.firstEnergy = event.remnant ∧ event.secondEnergy = event.remnant ∧
      event.accompanyingEnergy = 0 := by
  have first := event.firstOnShell
  have second := event.secondOnShell
  have total := event.balance
  omega

theorem isolatedLightestSectorSurvivesAllMassLosingPaths
    {State Charge : Type} {step : State → State → Prop} {source target : State}
    (charge : State → Charge) (mass : State → Nat)
    (conserved : ∀ {i f}, step i f → charge i = charge f)
    (lightest : ∀ state, charge state = charge source → mass source ≤ mass state)
    (losesMass : mass target < mass source) :
    ¬ Sequence step source target := by
  intro path
  have bound := lightestInConservedSectorCannotLoseMass charge mass conserved lightest path
  exact Nat.not_lt_of_ge bound losesMass

theorem nonzeroMixedWidthWhenBothFactorsPositive {bright coupling : Nat}
    (brightPositive : 0 < bright) (mixingPositive : 0 < coupling) :
    0 < bright * coupling := Nat.mul_pos brightPositive mixingPositive

theorem mixedWidthZeroOnlyAtZeroMixing {bright coupling : Nat}
    (brightPositive : 0 < bright) : bright * coupling = 0 ↔ coupling = 0 := by
  constructor
  · intro zeroWidth
    by_cases zero : coupling = 0
    · exact zero
    · have couplingPositive : 0 < coupling := by omega
      have positive := nonzeroMixedWidthWhenBothFactorsPositive brightPositive couplingPositive
      omega
  · intro zero
    simp [zero]

theorem pairBudgetPermitsButDoesNotGuaranteeFormation :
    ∃ event : PairBudget, 2 * event.remnant < event.parent ∧
      WithinParity 2 ∧
      ¬ (fun _ _ : Bool => False) false true := by
  let event : PairBudget := ⟨7, 3, 3, 3, 1, by decide, by decide, by decide⟩
  refine ⟨event, ?_, ?_, fun impossible => impossible⟩
  · exact positiveExtraEnergyRequiresStrictPairThreshold event (by decide)
  · change 2 % 2 = 0
    decide

theorem sameEnergyAndClockGiveSamePowerDecision {cap : Nat} {first second : Event}
    (energy : first.energy = second.energy) (clock : first.duration = second.duration) :
    AllowsC cap first ↔ AllowsC cap second := by
  simp only [AllowsC, energy, clock]

theorem observedChannelRefutesAssignedCap
    {State Amp : Type} {model : Dynamics State Amp} {cap : Nat} {i f : State}
    (observed : Enabled model i f) (above : cap < model.required i f) :
    ¬ ExactMaximum model cap := by
  intro postulate
  exact observed.2 (excludedHasZeroAmplitude postulate observed.1 above)

end QuantumTransitionExclusion.Phase3
