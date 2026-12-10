import SubcriticalDM.TransitionSystems

/-! Conditional resource laws. A candidate history is selected independently
of its resource cost. The inequalities impose a budget only afterwards. -/
noncomputable section

namespace SubcriticalDM

def AvailableCreation (B q x : ℝ) : ℝ := B * x ^ q
def RequiredCreation (A p x : ℝ) : ℝ := A * x ^ (-p)
def PowerBoundary (A B p q : ℝ) : ℝ := (A / B) ^ ((p + q)⁻¹)

theorem power_budget_iff {A B p q x : ℝ} (hB : 0 < B) (hx : 0 < x) :
    RequiredCreation A p x < AvailableCreation B q x ↔ A / B < x ^ (p + q) := by
  unfold RequiredCreation AvailableCreation
  have hp := Real.rpow_pos_of_pos hx p
  rw [Real.rpow_neg hx.le, ← div_eq_mul_inv, div_lt_iff₀ hp, div_lt_iff₀ hB,
    Real.rpow_add hx p q]
  rw [show B * x ^ q * x ^ p = x ^ p * x ^ q * B by ring]

theorem power_boundary_value {A B p q : ℝ} (hA : 0 < A) (hB : 0 < B)
    (h : p + q ≠ 0) : PowerBoundary A B p q ^ (p + q) = A / B := by
  unfold PowerBoundary
  rw [← Real.rpow_mul (by positivity), inv_mul_cancel₀ h, Real.rpow_one]

theorem power_activation_increasing {A B p q x : ℝ} (hA : 0 < A) (hB : 0 < B)
    (hx : 0 < x) (h : 0 < p + q) :
    RequiredCreation A p x < AvailableCreation B q x ↔ PowerBoundary A B p q < x := by
  rw [power_budget_iff hB hx, ← power_boundary_value hA hB (ne_of_gt h)]
  exact Real.rpow_lt_rpow_iff (by unfold PowerBoundary; positivity) hx.le h

theorem power_activation_decreasing {A B p q x : ℝ} (hA : 0 < A) (hB : 0 < B)
    (hx : 0 < x) (h : p + q < 0) :
    RequiredCreation A p x < AvailableCreation B q x ↔ x < PowerBoundary A B p q := by
  have hp : 0 < PowerBoundary A B p q := by unfold PowerBoundary; positivity
  rw [power_budget_iff hB hx, ← power_boundary_value hA hB (ne_of_lt h)]
  constructor
  · intro hlt
    by_contra! hle
    rcases eq_or_lt_of_le hle with heq | hh
    · rw [heq] at hlt
      exact (lt_irrefl _) hlt
    · exact (not_lt_of_gt (Real.rpow_lt_rpow_of_exponent_neg hp hh h)) hlt
  · exact fun hlt => Real.rpow_lt_rpow_of_exponent_neg hx hlt h

theorem power_activation_constant {A B p q x : ℝ} (hB : 0 < B)
    (hx : 0 < x) (h : p + q = 0) :
    RequiredCreation A p x < AvailableCreation B q x ↔ A < B := by
  rw [power_budget_iff hB hx, h, Real.rpow_zero, div_lt_iff₀ hB, one_mul]

theorem power_boundary_unique {A B p q x : ℝ} (hA : 0 < A) (hB : 0 < B)
    (hx : 0 < x) (h : 0 < p + q) (crossing : x ^ (p + q) = A / B) :
    x = PowerBoundary A B p q := by
  have hp : 0 < PowerBoundary A B p q := by unfold PowerBoundary; positivity
  rcases lt_trichotomy x (PowerBoundary A B p q) with hlt | heq | hgt
  · have hh := Real.rpow_lt_rpow hx.le hlt h
    rw [crossing, power_boundary_value hA hB (ne_of_gt h)] at hh
    exact (lt_irrefl _) hh |>.elim
  · exact heq
  · have hh := Real.rpow_lt_rpow hp.le hgt h
    rw [crossing, power_boundary_value hA hB (ne_of_gt h)] at hh
    exact (lt_irrefl _) hh |>.elim

def creationEnergy (A hbar G M c : ℝ) : ℝ := A * hbar * c^3 / (G*M)
def hawkingTime (G M c : ℝ) : ℝ := 4 * G * M / c^3

theorem creation_energy_budget_iff {A hbar G M c : ℝ} (hG : 0 < G)
    (hM : 0 < M) (hc : 0 < c) (hbar_pos : 0 < hbar) (hA : 0 < A) :
    creationEnergy A hbar G M c < restEnergy M c ↔
      Real.sqrt A * planckMass hbar c G < M := by
  have harg : 0 ≤ A * (hbar*c/G) := by positivity
  have h0 : M^2 * (G*c^2) = M*c^2 * (G*M) := by ring
  have h1 : (A*(hbar*c/G)) * (G*c^2) = A*hbar*c^3 := by
    field_simp [ne_of_gt hG]
    ring
  have hmul : (A*(hbar*c/G)) * (G*c^2) < M^2 * (G*c^2) ↔ A*(hbar*c/G) < M^2 :=
    mul_lt_mul_right (show 0 < G*c^2 by positivity)
  unfold creationEnergy restEnergy planckMass
  rw [div_lt_iff₀ (mul_pos hG hM), ← h1, ← h0, hmul, ← Real.sqrt_mul hA.le]
  exact (Real.sqrt_lt' hM).symm

theorem creation_energy_boundary {A hbar G c : ℝ} (hG : 0 < G) (hc : 0 < c)
    (hh : 0 < hbar) (hA : 0 < A) :
    let M := Real.sqrt A * planckMass hbar c G
    creationEnergy A hbar G M c = restEnergy M c := by
  dsimp
  let M := Real.sqrt A * planckMass hbar c G
  have hm : 0 < M := by unfold M planckMass; positivity
  have hms : M^2 = A*(hbar*c/G) := by
    unfold M planckMass
    rw [mul_pow,Real.sq_sqrt hA.le,Real.sq_sqrt (by positivity)]
  change creationEnergy A hbar G M c = restEnergy M c
  unfold creationEnergy restEnergy
  apply (div_eq_iff (ne_of_gt (mul_pos hG hm))).2
  calc
    A*hbar*c^3 = (A*(hbar*c/G))*(G*c^2) := by
      field_simp [ne_of_gt hG]
      ring
    _ = M*c^2*(G*M) := by rw [← hms]; ring

theorem hawking_action_identity {G M c : ℝ} (hc : c ≠ 0) :
    restEnergy M c * hawkingTime G M c = 4*G*M^2/c := by
  unfold restEnergy hawkingTime
  field_simp
  ring

theorem hawking_action_planck_units {hbar G M c : ℝ} (hG : 0 < G)
    (hc : 0 < c) (hh : 0 < hbar) :
    restEnergy M c * hawkingTime G M c / hbar = 4 * (M / planckMass hbar c G)^2 := by
  rw [hawking_action_identity (ne_of_gt hc),div_pow]
  unfold planckMass
  rw [Real.sq_sqrt (by positivity)]
  field_simp [ne_of_gt hG,ne_of_gt hc,ne_of_gt hh]
  ring

def StrictAffordable {H : Type*} (candidate : H → Prop) (cost : H → ℝ) (budget : ℝ) :
    Prop := ∃ h, candidate h ∧ cost h < budget

def NecessaryFloor {H : Type*} (candidate : H → Prop) (cost : H → ℝ) (floor : ℝ) :
    Prop := ∀ h, candidate h → floor ≤ cost h

def ApproachedFloor {H : Type*} (candidate : H → Prop) (cost : H → ℝ) (floor : ℝ) :
    Prop := ∀ δ > 0, StrictAffordable candidate cost (floor + δ)

theorem candidate_cost_glb {H : Type*} {candidate : H → Prop} {cost : H → ℝ} {floor : ℝ}
    (hfloor : NecessaryFloor candidate cost floor) (hnear : ApproachedFloor candidate cost floor) :
    IsGLB {r : ℝ | ∃ h, candidate h ∧ cost h = r} floor := by
  constructor
  · intro r hr
    obtain ⟨h,hc,rfl⟩ := hr
    exact hfloor h hc
  · intro b hb
    by_contra! hlt
    obtain ⟨h,hc,small⟩ := hnear (b-floor) (sub_pos.mpr hlt)
    have hbound : b ≤ cost h := hb (show ∃ a, candidate a ∧ cost a = cost h from ⟨h,hc,rfl⟩)
    linarith

theorem universal_floor_strict_exclusion {H : Type*} {candidate : H → Prop} {cost : H → ℝ}
    {floor budget : ℝ} (hfloor : NecessaryFloor candidate cost floor) (hle : budget ≤ floor) :
    ¬ StrictAffordable candidate cost budget := by
  rintro ⟨h,hist,hbudget⟩
  exact (not_lt_of_ge (hle.trans (hfloor h hist))) hbudget

theorem strict_budget_iff_floor {H : Type*} {candidate : H → Prop} {cost : H → ℝ}
    {floor budget : ℝ} (hfloor : NecessaryFloor candidate cost floor)
    (hnear : ApproachedFloor candidate cost floor) :
    StrictAffordable candidate cost budget ↔ floor < budget := by
  constructor
  · rintro ⟨h,hist,ha⟩
    exact (hfloor h hist).trans_lt ha
  · intro h
    obtain ⟨hist,hc,hl⟩ := hnear (budget-floor) (sub_pos.mpr h)
    exact ⟨hist,hc,by linarith⟩

theorem nonstrict_budget_requires_boundary_analysis {H : Type*} {candidate : H → Prop}
    {cost : H → ℝ} {floor : ℝ} (hfloor : NecessaryFloor candidate cost floor) :
    (∃ h, candidate h ∧ cost h ≤ floor) ↔ ∃ h, candidate h ∧ cost h = floor := by
  constructor
  · rintro ⟨h,hc,ha⟩
    exact ⟨h,hc,ha.antisymm (hfloor h hc)⟩
  · rintro ⟨h,hc,rfl⟩
    exact ⟨h,hc,le_rfl⟩

theorem necessary_floor_limits_all_channels {H Ch : Type*} {allowed : Ch → H → Prop}
    {cost : H → ℝ} {budget floor : ℝ}
    (universal : NecessaryFloor (fun h => ∃ ch, allowed ch h) cost floor) (hle : budget ≤ floor) :
    ∀ ch, ¬ StrictAffordable (allowed ch) cost budget := by
  intro ch
  exact universal_floor_strict_exclusion (fun h hh => universal h ⟨ch,hh⟩) hle

end SubcriticalDM
