import Phase3

set_option autoImplicit false

/-!
Theorems concern the discrete parity, mass and partial-wave ledgers.
Continuum mode equations and thermal factors are handled in the report.
-/
namespace QuantumTransitionExclusion.Phase4

open QuantumTransitionExclusion.Phase2
open QuantumTransitionExclusion.Phase3

theorem pairPreparationAndPairDecaysKeepEvenParity (pairs precursorsThatDecay : Nat) :
    WithinParity (2 * pairs + 2 * precursorsThatDecay) := by
  unfold WithinParity
  omega

theorem finitePrecursorBudgetLimitsRemnants {direct precursors decays : Nat}
    (available : decays ≤ precursors) :
    direct + 2 * decays ≤ direct + 2 * precursors := by omega

theorem equalPrecursorMassExcludesPositiveRemainder (event : Production)
    (equalMass : event.parent.mass = event.remnant.mass) :
    (event.companions.map Particle.energy).sum = 0 := by
  have atRest := event.parentAtRest
  have total := event.energyConserved
  have onShell := event.remnant.massLeEnergy
  omega

theorem positiveRestEnergyCompanionRequiresHeavierParent (event : Production)
    (positive : 0 < (event.companions.map Particle.mass).sum) :
    event.remnant.mass < event.parent.mass := by
  have budget := productionNeedsEnergyAboveSumOfRestMasses event
  omega

def angularWeight : Nat → Nat
  | 0 => 0
  | n + 1 => angularWeight n + (2 * n + 1)

theorem angularWeightIsSquare (count : Nat) :
    angularWeight count = count * count := by
  induction count with
  | zero => rfl
  | succ n ih =>
    simp only [angularWeight, ih,
      Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one]
    omega

def transmittedWeight (weight : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => transmittedWeight weight n + weight n

theorem summedTransmissionHasAngularCap {weight : Nat → Nat}
    (modeCap : ∀ l, weight l ≤ 2 * l + 1) (count : Nat) :
    transmittedWeight weight count ≤ angularWeight count := by
  induction count with
  | zero => exact Nat.le_refl 0
  | succ n previous =>
    exact Nat.add_le_add previous (modeCap n)

theorem finitePartialWavesRemainBounded {weight : Nat → Nat}
    (modeCap : ∀ l, weight l ≤ 2 * l + 1) (lastMode : Nat) :
    transmittedWeight weight (lastMode + 1) ≤ (lastMode + 1)^2 := by
  have cap := summedTransmissionHasAngularCap modeCap (lastMode + 1)
  rw [angularWeightIsSquare] at cap
  simpa [Nat.pow_succ] using cap

end QuantumTransitionExclusion.Phase4
