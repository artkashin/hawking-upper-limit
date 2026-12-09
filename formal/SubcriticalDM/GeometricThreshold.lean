import SubcriticalDM.RelativisticKinematics

noncomputable section

namespace SubcriticalDM

def gapNumerator (hbar c G η : ℝ) : ℝ := Real.pi * hbar * c / (η * G)
def minPhotonEnergy (hbar c G η M : ℝ) : ℝ := Real.pi*hbar*c^3/(η*G*M)

theorem geometric_minimum {G M c hbar η wave : ℝ}
    (hG : 0 < G) (hM : 0 < M) (hc : 0 < c) (hh : 0 < hbar) (hη : 0 < η) (hWave : 0 < wave) :
    wave ≤ η * schwarzschildRadius G M c ↔
      minPhotonEnergy hbar c G η M ≤ photonEnergy (2*Real.pi*hbar) c wave := by
  have hbound : 0 < η * schwarzschildRadius G M c :=
    mul_pos hη (schwarzschildRadius_pos hG hM hc)
  have hnormal : minPhotonEnergy hbar c G η M =
      (2*Real.pi*hbar)*c/(η * schwarzschildRadius G M c) := by
    unfold minPhotonEnergy schwarzschildRadius
    field_simp [ne_of_gt hG,ne_of_gt hM,ne_of_gt hc,ne_of_gt hη]
    ring
  rw [hnormal]
  unfold photonEnergy
  rw [div_le_div_iff₀ hbound hWave]
  exact ⟨fun h => mul_le_mul_of_nonneg_left h (by positivity),
    fun h => le_of_mul_le_mul_left h (by positivity : 0<(2*Real.pi*hbar)*c)⟩

theorem geometric_gap_units {hbar c G η M : ℝ} (hc : c ≠ 0) (hG : G ≠ 0)
    (hη : η ≠ 0) (hM : M ≠ 0) :
    minPhotonEnergy hbar c G η M / c^2 = gapNumerator hbar c G η / M := by
  unfold minPhotonEnergy gapNumerator
  field_simp
  ring

def singleSupport (a M : ℝ) : Prop :=
  ∃ e d : ℝ, 0 < d ∧ a/M ≤ e ∧ d^2 = M^2-2*M*e

def balancedSupport (a M : ℝ) : Prop :=
  ∃ e d : ℝ, 0 < d ∧ a/M ≤ e ∧ d+e=M

theorem single_support_iff {a M : ℝ} (hM : 0 < M) :
    singleSupport a M ↔ 2*a < M^2 := by
  constructor
  · rintro ⟨e,d,hd,he,hrel⟩
    have h1 := (div_le_iff₀ hM).1 he
    nlinarith [sq_pos_of_pos hd]
  · intro h
    have hs : 0 ≤ M^2-2*a := by linarith
    refine ⟨a/M,Real.sqrt (M^2-2*a),Real.sqrt_pos.2 (by linarith),le_rfl,?_⟩
    rw [Real.sq_sqrt hs]
    field_simp; ring

theorem balanced_support_iff {a M : ℝ} (hM : 0 < M) :
    balancedSupport a M ↔ a < M^2 := by
  constructor
  · rintro ⟨e,d,hd,he,hrel⟩
    have h1 := (div_le_iff₀ hM).1 he
    nlinarith [mul_pos hd hM, congrArg (fun x : ℝ => x*M) hrel]
  · intro h
    refine ⟨a/M,M-a/M,sub_pos.mpr ((div_lt_iff₀ hM).2 (by nlinarith)),le_rfl,by ring⟩

theorem square_threshold {b M : ℝ} (hb : 0 ≤ b) (hM : 0 < M) :
    b < M^2 ↔ Real.sqrt b < M := by
  have hs := Real.sq_sqrt hb
  constructor <;> intro h
  · by_contra! hbad
    nlinarith [mul_nonneg (sub_nonneg.mpr hbad) (show 0 ≤ Real.sqrt b+M by positivity)]
  · nlinarith [mul_pos (sub_pos.mpr h) (show 0 < M+Real.sqrt b by positivity)]

theorem geometric_single_critical {hbar c G η : ℝ} (hη : 0 < η) :
    Real.sqrt (2*gapNumerator hbar c G η) =
      Real.sqrt (2*Real.pi/η) * planckMass hbar c G := by
  unfold gapNumerator planckMass
  rw [← Real.sqrt_mul (by positivity : 0 ≤ 2*Real.pi/η)]
  congr 1
  ring

theorem geometric_balanced_critical {hbar c G η : ℝ} (hη : 0 < η) :
    Real.sqrt (gapNumerator hbar c G η) =
      Real.sqrt (Real.pi/η) * planckMass hbar c G := by
  unfold gapNumerator planckMass
  rw [← Real.sqrt_mul (by positivity : 0 ≤ Real.pi/η)]
  congr 1
  ring

theorem geometric_single_supported {hbar c G η M : ℝ} (hh : 0 < hbar)
    (hc : 0 < c) (hG : 0 < G) (hη : 0 < η) (hM : 0 < M) :
    singleSupport (gapNumerator hbar c G η) M ↔
      Real.sqrt (2*Real.pi/η) * planckMass hbar c G < M := by
  rw [← geometric_single_critical (hbar := hbar) (c := c) (G := G) hη, single_support_iff hM]
  apply square_threshold _ hM
  unfold gapNumerator
  positivity

theorem geometric_balanced_supported {hbar c G η M : ℝ} (hh : 0 < hbar)
    (hc : 0 < c) (hG : 0 < G) (hη : 0 < η) (hM : 0 < M) :
    balancedSupport (gapNumerator hbar c G η) M ↔
      Real.sqrt (Real.pi/η) * planckMass hbar c G < M := by
  rw [← geometric_balanced_critical (hbar := hbar) (c := c) (G := G) hη, balanced_support_iff hM]
  apply square_threshold _ hM
  unfold gapNumerator
  positivity

theorem single_boundary_requires_zero {a M e d : ℝ} (hM : 0 < M)
    (hb : M^2 = 2*a) (he : a/M ≤ e) (h : d^2 = M^2-2*M*e) : d = 0 := by
  have h1 := (div_le_iff₀ hM).1 he
  have h2 : d^2=0 := by nlinarith [sq_nonneg d]
  exact pow_eq_zero h2

theorem balanced_boundary_requires_zero {a M e d : ℝ} (hM : 0 < M)
    (hb : M^2 = a) (he : a/M ≤ e) (hd : 0 ≤ d) (h : d+e=M) : d = 0 := by
  have h1 := (div_le_iff₀ hM).1 he
  have h2 : d*M=0 := by nlinarith [mul_nonneg hd hM.le]
  exact (mul_eq_zero.mp h2).resolve_right (ne_of_gt hM)

end SubcriticalDM
