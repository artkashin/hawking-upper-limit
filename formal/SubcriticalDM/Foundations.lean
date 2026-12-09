import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Real.Pi.Bounds
import Mathlib.Tactic

/-! Common real-valued definitions. Constants and physical constraints are
given as theorem parameters or data, with no global physical axioms. -/

noncomputable section

namespace SubcriticalDM

def restEnergy (M c : ℝ) : ℝ := M * c ^ 2
def schwarzschildRadius (G M c : ℝ) : ℝ := 2 * G * M / c ^ 2
def photonEnergy (h c wavelength : ℝ) : ℝ := h * c / wavelength
def planckMass (hbar c G : ℝ) : ℝ := Real.sqrt (hbar * c / G)

theorem restEnergy_pos {M c : ℝ} (hM : 0 < M) (hc : 0 < c) :
    0 < restEnergy M c := by unfold restEnergy; positivity

theorem schwarzschildRadius_pos {G M c : ℝ} (hG : 0 < G) (hM : 0 < M) (hc : 0 < c) :
    0 < schwarzschildRadius G M c := by unfold schwarzschildRadius; positivity

theorem photonEnergy_pos {h c wave : ℝ} (hh : 0 < h) (hc : 0 < c) (hWave : 0 < wave) :
    0 < photonEnergy h c wave := by unfold photonEnergy; positivity

end SubcriticalDM
