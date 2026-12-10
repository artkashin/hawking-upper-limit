import SubcriticalDM.TransitionSystems
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-! A typed configuration and reachability framework. The physical laws and
the dynamics are supplied by the caller. -/

namespace SubcriticalDM

structure GeometryState (Manifold Metric ClassicalField QuantumState Boundary : Type*) where
  manifold : Manifold
  metric : Metric
  fields : ClassicalField
  state : QuantumState
  boundary : Boundary

structure ConfigurationLaws (X : Type*) where
  constraints : X → Prop
  equations : X → Prop
  boundaryConditions : X → Prop

def PhysicalConfiguration {X : Type*} (laws : ConfigurationLaws X) (x : X) : Prop :=
  laws.constraints x ∧ laws.equations x ∧ laws.boundaryConditions x

def PhysicalStep {X : Type*} (laws : ConfigurationLaws X) (step : X → X → Prop)
    (x y : X) : Prop :=
  PhysicalConfiguration laws x ∧ step x y ∧ PhysicalConfiguration laws y

inductive ConfigurationReach {X : Type*} (step : X → X → Prop) (x : X) : X → Prop
  | start : ConfigurationReach step x x
  | next {y z : X} : ConfigurationReach step x y → step y z → ConfigurationReach step x z

def InvariantSector {X : Type*} (step : X → X → Prop) (sector : X → Prop) : Prop :=
  ∀ x y, sector x → step x y → sector y

def ReducingRadiation {X : Type*} (mass : X → ℝ) (radiative : X → Prop)
    (x y : X) : Prop := radiative y ∧ mass y < mass x

def ConfigurationStable {X : Type*} (step : X → X → Prop) (mass : X → ℝ)
    (radiative : X → Prop) (x : X) : Prop :=
  ¬ ∃ y, ConfigurationReach step x y ∧ ReducingRadiation mass radiative x y

theorem reach_preserves_sector {X : Type*} {step : X → X → Prop} {sector : X → Prop}
    (preserves : InvariantSector step sector) {x y : X} (hx : sector x)
    (reach : ConfigurationReach step x y) : sector y := by
  induction reach with
  | start => exact hx
  | next _ h ih => exact preserves _ _ ih h

theorem physical_reach_admissible {X : Type*} {laws : ConfigurationLaws X} {step : X → X → Prop}
    {x y : X} (hx : PhysicalConfiguration laws x)
    (reach : ConfigurationReach (PhysicalStep laws step) x y) : PhysicalConfiguration laws y :=
  reach_preserves_sector (fun _ _ _ edge => edge.2.2) hx reach

theorem conserved_label_sector {X Label : Type*} (step : X → X → Prop)
    (label : X → Label) (value : Label) (conserves : ∀ x y, step x y → label x = label y) :
    InvariantSector step (fun x => label x = value) :=
  fun _ _ hx edge => (conserves _ _ edge).symm.trans hx

theorem invariant_sector_excludes_radiation {X : Type*} {step : X → X → Prop}
    {sector radiative : X → Prop} {mass : X → ℝ} {x : X}
    (hx : sector x) (hi : InvariantSector step sector)
    (disjoint : ∀ y, sector y → ¬ ReducingRadiation mass radiative x y) :
    ConfigurationStable step mass radiative x := by
  rintro ⟨y, hr, hrad⟩
  exact disjoint y (reach_preserves_sector hi hx hr) hrad

theorem configuration_path_can_leave_and_return {X : Type*} {step : X → X → Prop} {x y z : X}
    (first : step x y) (second : step y z) : ConfigurationReach step x z :=
  .next (.next .start first) second

theorem admissibility_does_not_imply_accessibility :
    ∃ (laws : ConfigurationLaws Bool) (step : Bool → Bool → Prop),
      PhysicalConfiguration laws false ∧ PhysicalConfiguration laws true ∧
        ¬ ConfigurationReach (PhysicalStep laws step) false true := by
  let laws : ConfigurationLaws Bool := ⟨fun _ => True, fun _ => True, fun _ => True⟩
  let step : Bool → Bool → Prop := fun _ _ => False
  refine ⟨laws, step, ⟨trivial,trivial,trivial⟩, ⟨trivial,trivial,trivial⟩, ?_⟩
  intro h
  have invariant : InvariantSector (PhysicalStep laws step) (fun x => x = false) :=
    fun _ _ _ edge => False.elim edge.2.1
  have hf : true = false := reach_preserves_sector invariant rfl h
  contradiction

theorem same_charge_can_reach_radiation :
    ∃ (step : Bool → Bool → Prop) (charge : Bool → ℤ) (mass : Bool → ℝ),
      charge false = 1 ∧ (∀ x y, step x y → charge x = charge y) ∧
        ¬ ConfigurationStable step mass (· = true) false := by
  let step : Bool → Bool → Prop := fun x y => x = false ∧ y = true
  let mass : Bool → ℝ := fun x => if x then 1 else 2
  exact ⟨step, fun _ => 1, mass, rfl, fun _ _ _ => rfl,
    fun stable => stable ⟨true, .next .start ⟨rfl,rfl⟩, rfl, by norm_num [mass]⟩⟩

theorem lower_mass_can_exist_in_another_sector :
    ∃ (step : Bool → Bool → Prop) (mass : Bool → ℝ),
      ReducingRadiation mass (· = true) false true ∧
      ConfigurationStable step mass (· = true) false := by
  let step : Bool → Bool → Prop := (· = ·)
  let mass : Bool → ℝ := fun x => if x then 1 else 2
  refine ⟨step, mass, ⟨rfl, by norm_num [mass]⟩, ?_⟩
  apply invariant_sector_excludes_radiation (sector := fun x => x = false) rfl
  · intro x y heq edge
    exact edge.symm.trans heq
  · intro y h
    subst y
    simp [ReducingRadiation]

theorem external_step_can_break_spontaneous_protection :
    ∃ (spontaneous driven : Bool → Bool → Prop),
      InvariantSector spontaneous (· = false) ∧
      ¬ ConfigurationReach spontaneous false true ∧ ConfigurationReach driven false true := by
  let spontaneous : Bool → Bool → Prop := (· = ·)
  have hi : InvariantSector spontaneous (· = false) := fun _ _ h edge => edge.symm.trans h
  exact ⟨spontaneous, fun _ _ => True, hi,
    fun h => Bool.noConfusion (reach_preserves_sector hi rfl h),
    .next .start trivial⟩

/-- This countermodel uses different classical and quantum transition laws. -/
theorem classical_disconnection_does_not_fix_quantum_coupling :
    ∃ (step : Bool → Bool → Prop) (amplitude : Bool → Bool → ℝ),
      ¬ ConfigurationReach step false true ∧ 0 < (amplitude false true)^2 := by
  let step : Bool → Bool → Prop := (· = ·)
  have hi : InvariantSector step (· = false) := fun _ _ h edge => edge.symm.trans h
  refine ⟨step, fun x y => if x = y then Real.cos 1 else Real.sin 1, ?_, ?_⟩
  · intro h
    exact Bool.noConfusion (reach_preserves_sector hi rfl h)
  · simp only [Bool.false_eq_true, if_false]
    exact sq_pos_of_pos (Real.sin_pos_of_pos_of_lt_pi (by norm_num) (by linarith [Real.pi_gt_three]))

def StrictLocalEnergyMinimum (energy : ℝ → ℝ) (x : ℝ) : Prop :=
  ∃ radius > 0, ∀ y, y ≠ x → |y - x| < radius → energy x < energy y

theorem strict_local_minimum_can_have_lower_state :
    ∃ energy : ℝ → ℝ, StrictLocalEnergyMinimum energy 0 ∧ energy 1 < energy 0 := by
  let energy : ℝ → ℝ := fun x => x^2 * (1 - 2*x)
  refine ⟨energy, ⟨1/4, by norm_num, ?_⟩, by norm_num [energy]⟩
  intro y hne hclose
  rw [sub_zero, abs_lt] at hclose
  have h : 0 < y^2 * (1-2*y) := mul_pos (sq_pos_of_ne_zero hne) (by linarith [hclose.2])
  simpa [energy] using h

end SubcriticalDM
