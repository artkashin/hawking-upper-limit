import Phase4

set_option autoImplicit false

/-!
Theorems use discrete energy ledgers and exact integer amplitude identities.
Continuum analyticity, scattering normalization, and the GR shell are derived
and tested separately in the report.
-/
namespace QuantumTransitionExclusion.Phase5

open QuantumTransitionExclusion.Phase2
open QuantumTransitionExclusion.Phase3

theorem finitePacketBelowThresholdCannotProducePair {maximum remnantMass : Nat}
    (cutoff : maximum < 2 * remnantMass) (event : PairBudget)
    (massMatches : event.remnant = remnantMass) (supported : event.parent ≤ maximum) :
    False := by
  have required := pairRequiresTwiceRestMass event
  omega

theorem onShellPrecursorAndPositiveResidueRequireAdditionalMass (event : Production)
    (residue : 0 < (event.companions.map Particle.mass).sum) :
    event.remnant.mass < event.parent.mass :=
  QuantumTransitionExclusion.Phase4.positiveRestEnergyCompanionRequiresHeavierParent
    event residue

theorem outgoingPairRecoilNeedsEnergyAboveThreshold (event : PairBudget)
    (recoil : event.remnant < event.firstEnergy) :
    2 * event.remnant < event.parent := by
  have ledger := event.balance
  have second := event.secondOnShell
  omega

theorem oddAndEvenOutboundCannotShareEvenIncomingParity {odd even : Nat}
    (oddLabel : odd % 2 = 1) (evenLabel : WithinParity even) :
    ¬ WithinParity (odd + even) := by
  unfold WithinParity at *
  omega

def pairNumeratorImaginaryTwice (direct pairLoss radiationLoss : Int) : Int :=
  direct * (pairLoss * pairLoss + radiationLoss * radiationLoss) -
    pairLoss * (direct * pairLoss)

theorem sharedPairTermCancels (direct pairLoss radiationLoss : Int) :
    pairNumeratorImaginaryTwice direct pairLoss radiationLoss =
      direct * (radiationLoss * radiationLoss) := by
  have same : pairLoss * (direct * pairLoss) = direct * (pairLoss * pairLoss) := by
    rw [← Int.mul_assoc, Int.mul_comm pairLoss direct, Int.mul_assoc]
  unfold pairNumeratorImaginaryTwice
  rw [Int.mul_add, same]
  omega

theorem openIndependentLossLiftsExactCancellation
    {direct pairLoss radiationLoss : Int}
    (directPositive : 0 < direct) (radiationPositive : 0 < radiationLoss) :
    0 < pairNumeratorImaginaryTwice direct pairLoss radiationLoss := by
  rw [sharedPairTermCancels]
  exact Int.mul_pos directPositive (Int.mul_pos radiationPositive radiationPositive)

theorem closedIndependentLossAllowsImaginaryCancellation (direct pairLoss : Int) :
    pairNumeratorImaginaryTwice direct pairLoss 0 = 0 := by
  rw [sharedPairTermCancels]
  simp

end QuantumTransitionExclusion.Phase5
