import SubcriticalDM.MassMoments
import Mathlib.Probability.Distributions.Poisson

/-! Scale comparisons assume the field formulas; the field derivation is
separate. The zero-count calculation is for an existing Mathlib Poisson law. -/

noncomputable section

namespace SubcriticalDM

def holtsmarkScale (A G I : ℝ) : ℝ := A * G * I ^ (2/3:ℝ)
def tidalScale (B G ρ : ℝ) : ℝ := B * G * ρ
def covarianceScale (K G I : ℝ) : ℝ := K * G^2 * I

theorem holtsmark_rescale {A G I a : ℝ} (hI : 0 ≤ I) (ha : 0 ≤ a) :
    holtsmarkScale A G (a*I) = a^(2/3:ℝ) * holtsmarkScale A G I := by
  unfold holtsmarkScale
  rw [Real.mul_rpow ha hI]
  ring

theorem linear_tidal_density (B G ρ a : ℝ) :
    tidalScale B G (a*ρ) = a*tidalScale B G ρ := by unfold tidalScale; ring

theorem quadratic_gravity_covariance (K G I a : ℝ) :
    covarianceScale K (a*G) I = a^2*covarianceScale K G I := by
  unfold covarianceScale
  ring

theorem poisson_zero_mass (r : NNReal) :
    ProbabilityTheory.poissonPMFReal r 0 = Real.exp (-(r:ℝ)) := by
  simp [ProbabilityTheory.poissonPMFReal]

end SubcriticalDM
