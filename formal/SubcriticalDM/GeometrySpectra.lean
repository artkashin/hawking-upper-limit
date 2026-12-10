import SubcriticalDM.ConfigurationSpace
import SubcriticalDM.CreationResource

/-! Algebraic consequences of explicit spectral models. No PDE spectrum or
Einstein evolution is inferred from these definitions. -/

noncomputable section

namespace SubcriticalDM

def dirichletFrequency (length : ℝ) (index : ℕ) : ℝ :=
  (index + 1 : ℝ) * Real.pi / length

def CavityEmission (length energy : ℝ) : Prop :=
  ∃ index : ℕ, dirichletFrequency length index ≤ energy

theorem cavity_lowest_mode (L : ℝ) :
    dirichletFrequency L 0 = Real.pi / L := by simp [dirichletFrequency]

theorem cavity_channel_iff_ground_mode_fits {L E : ℝ} (hL : 0 < L) :
    CavityEmission L E ↔ Real.pi/L ≤ E := by
  constructor
  · rintro ⟨index,hfit⟩
    apply le_trans _ hfit
    unfold dirichletFrequency
    apply (div_le_div_iff_of_pos_right hL).2
    have h : 0 ≤ (index:ℝ) * Real.pi := by positivity
    nlinarith
  · intro h
    exact ⟨0, by simpa only [cavity_lowest_mode] using h⟩

theorem cavity_length_crossing {L E : ℝ} (hL : 0 < L) (hE : 0 < E) :
    CavityEmission L E ↔ Real.pi/E ≤ L := by
  rw [cavity_channel_iff_ground_mode_fits hL, div_le_iff₀ hL, div_le_iff₀ hE, mul_comm E]

theorem positive_spectral_gap_still_allows_channel {L : ℝ} (hL : 0 < L) :
    0 < dirichletFrequency L 0 ∧ CavityEmission L (dirichletFrequency L 0) := by
  exact ⟨by rw [cavity_lowest_mode]; exact div_pos Real.pi_pos hL, ⟨0,le_rfl⟩⟩

theorem positive_mode_without_coupling_gives_zero {L E : ℝ} (h : CavityEmission L E)
    (amplitude : ℕ → ℝ) (decoupled : ∀ i, amplitude i = 0) :
    CavityEmission L E ∧ ∀ i, (amplitude i)^2 = 0 := by
  exact ⟨h, fun i => by simp [decoupled i]⟩

def PropagatingMode (μ ω : ℝ) : Prop :=
  ∃ k : ℝ, 0 < k ∧ k^2 + μ^2 = ω^2

theorem dispersion_propagating_iff {μ ω : ℝ} (hμ : 0 ≤ μ) (hω : 0 < ω) :
    PropagatingMode μ ω ↔ μ < ω := by
  constructor
  · rintro ⟨k,hk,hdisp⟩
    by_contra! h
    nlinarith [sq_pos_of_pos hk, mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ μ+ω by positivity)]
  · intro h
    have hsq : 0 < ω^2-μ^2 := by
      nlinarith [mul_pos (sub_pos.mpr h) (show 0 < ω+μ by positivity)]
    exact ⟨Real.sqrt (ω^2-μ^2), Real.sqrt_pos.2 hsq, by rw [Real.sq_sqrt hsq.le]; ring⟩

theorem positive_frequency_massless_bypass {ω : ℝ} (hω : 0 < ω) :
    PropagatingMode 0 ω :=
  (dispersion_propagating_iff (by norm_num) hω).2 hω

theorem no_flux_mode_at_massive_threshold {μ : ℝ} (hμ : 0 < μ) :
    ¬ PropagatingMode μ μ := fun h =>
  (lt_irrefl _) ((dispersion_propagating_iff hμ.le hμ).1 h)

def drivenFlux (A μ ω : ℝ) : ℝ :=
  (A^2 / 2) * ω * Real.sqrt (ω^2 - μ^2)

theorem driven_flux_continuous (A μ : ℝ) : Continuous (drivenFlux A μ) := by
  unfold drivenFlux
  exact (continuous_const.mul continuous_id).mul
    (Real.continuous_sqrt.comp ((continuous_id.pow _).sub continuous_const))

theorem driven_flux_zero_below {A μ ω : ℝ} (hω : 0 ≤ ω) (hle : ω ≤ μ) :
    drivenFlux A μ ω = 0 := by
  unfold drivenFlux
  have hn : ω^2-μ^2 ≤ 0 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hle) (show 0 ≤ μ+ω by linarith)]
  simp [Real.sqrt_eq_zero_of_nonpos hn]

theorem driven_flux_positive_iff {A μ ω : ℝ} (hA : A ≠ 0) (hμ : 0 ≤ μ)
    (hω : 0 < ω) : 0 < drivenFlux A μ ω ↔ PropagatingMode μ ω := by
  rw [dispersion_propagating_iff hμ hω]
  constructor
  · intro h
    by_contra! hle
    rw [driven_flux_zero_below hω.le hle] at h
    exact (lt_irrefl _) h
  · intro h
    unfold drivenFlux
    have hsq : 0 < ω^2-μ^2 := by
      nlinarith [mul_pos (sub_pos.mpr h) (show 0 < ω+μ by positivity)]
    exact mul_pos (mul_pos (div_pos (sq_pos_of_ne_zero hA) (by norm_num)) hω) (Real.sqrt_pos.2 hsq)

/-- Both states are present at every parameter. Only the connecting edge is tested. -/
def WaveguideStep (μ ω : ℝ) (x y : Bool) : Prop :=
  x = false ∧ y = true ∧ PropagatingMode μ ω

theorem waveguide_reachability_crossing {μ ω : ℝ} (hμ : 0 ≤ μ) (hω : 0 < ω) :
    ConfigurationReach (WaveguideStep μ ω) false true ↔ μ < ω := by
  rw [← dispersion_propagating_iff hμ hω]
  constructor
  · intro reach
    by_contra hnone
    have hi : InvariantSector (WaveguideStep μ ω) (· = false) :=
      fun _ _ _ edge => False.elim (hnone edge.2.2)
    exact Bool.noConfusion (reach_preserves_sector hi rfl reach)
  · intro h
    exact .next .start ⟨rfl,rfl,h⟩

theorem opening_after_frequency_change {μ before after : ℝ}
    (hμ : 0 ≤ μ) (hb : 0 < before) (closed : before ≤ μ) (opened : μ < after) :
    ¬ ConfigurationReach (WaveguideStep μ before) false true ∧
        ConfigurationReach (WaveguideStep μ after) false true := by
  rw [waveguide_reachability_crossing hμ hb, waveguide_reachability_crossing hμ (hμ.trans_lt opened)]
  exact ⟨not_lt_of_ge closed,opened⟩

def schwarzschildLapse (rH r : ℝ) : ℝ := 1 - rH/r
def maxwellRadialPotential (angular rH r : ℝ) : ℝ :=
  angular * schwarzschildLapse rH r / r^2

theorem schwarzschild_lapse_rescaling {rH x : ℝ} (h : rH ≠ 0) (hx : x ≠ 0) :
    schwarzschildLapse rH (rH*x) = 1 - 1/x := by
  unfold schwarzschildLapse
  field_simp
  ring

theorem schwarzschild_maxwell_rescaling {angular rH x : ℝ} (h : rH ≠ 0) (hx : x ≠ 0) :
    rH^2 * maxwellRadialPotential angular rH (rH*x) =
      angular * (1-1/x)/x^2 := by
  unfold maxwellRadialPotential
  rw [schwarzschild_lapse_rescaling h hx]
  field_simp
  ring

theorem horizon_sign_on_radial_null_equation {rH r : ℝ} (hr : 0 < r) :
    (0 < schwarzschildLapse rH r / 2 ↔ rH < r) ∧
    (schwarzschildLapse rH r / 2 = 0 ↔ r = rH) := by
  unfold schwarzschildLapse
  constructor
  · rw [div_pos_iff_of_pos_right (by norm_num : (0:ℝ) < 2), sub_pos,
      div_lt_iff₀ hr, one_mul]
  · rw [div_eq_zero_iff, sub_eq_zero, or_iff_left (by norm_num : (2:ℝ) ≠ 0)]
    constructor
    · intro he
      have hh := (eq_div_iff (ne_of_gt hr)).1 he
      simpa using hh
    · intro he
      subst r
      exact (div_self (ne_of_gt hr)).symm

theorem scaled_frequency_realizable_at_every_radius {ν c rH : ℝ} (hν : 0 < ν)
    (hc : 0 < c) (hr : 0 < rH) :
    ∃ ω : ℝ, 0 < ω ∧ ω*rH/c = ν := by
  refine ⟨ν*c/rH,by positivity,?_⟩
  field_simp [ne_of_gt hr, ne_of_gt hc]

def pitchforkVelocity (parameter amplitude : ℝ) : ℝ := parameter*amplitude - amplitude^3
def pitchforkEnergy (parameter amplitude : ℝ) : ℝ := amplitude^4/4 - parameter*amplitude^2/2

theorem nonzero_equilibrium_iff_square {p a : ℝ} (ha : a ≠ 0) :
    pitchforkVelocity p a = 0 ↔ a^2 = p := by
  unfold pitchforkVelocity
  rw [show p*a-a^3 = a*(p-a^2) by ring,mul_eq_zero,or_iff_right ha,sub_eq_zero,eq_comm]

theorem pitchfork_nonzero_equilibria {p : ℝ} :
    (∃ x : ℝ, x ≠ 0 ∧ pitchforkVelocity p x = 0) ↔ 0 < p := by
  constructor
  · rintro ⟨x,hx,he⟩
    rw [← (nonzero_equilibrium_iff_square hx).1 he]
    exact sq_pos_of_ne_zero hx
  · intro h
    have hx := Real.sqrt_pos.2 h
    exact ⟨Real.sqrt p, ne_of_gt hx,
      (nonzero_equilibrium_iff_square (ne_of_gt hx)).2 (Real.sq_sqrt h.le)⟩

theorem pitchfork_origin_stable_energy {p : ℝ} (hp : p ≤ 0) (a : ℝ) :
    pitchforkEnergy p 0 ≤ pitchforkEnergy p a := by
  unfold pitchforkEnergy
  nlinarith [sq_nonneg (a^2),mul_nonneg (neg_nonneg.mpr hp) (sq_nonneg a)]

theorem pitchfork_origin_linearization {p a : ℝ} (ha : a^2 = p) :
    p - 3*a^2 = -2*p := by linarith

theorem pitchfork_broken_branch_lowers_energy {p : ℝ} (hp : 0 < p) :
    pitchforkEnergy p (Real.sqrt p) < pitchforkEnergy p 0 := by
  unfold pitchforkEnergy
  rw [show (Real.sqrt p)^4 = ((Real.sqrt p)^2)^2 by ring, Real.sq_sqrt hp.le]
  nlinarith [sq_pos_of_pos hp]

def gaussianBindingEnergy (a b radius : ℝ) : ℝ := a/radius^2-b/radius

theorem gaussian_binding_energy_square {a b R : ℝ} (ha : a ≠ 0) (hR : R ≠ 0) :
    gaussianBindingEnergy a b R + b^2/(4*a) =
      a*(1/R-b/(2*a))^2 := by
  unfold gaussianBindingEnergy
  field_simp
  ring

theorem gaussian_binding_minimum {a b R : ℝ} (ha : 0 < a) (hb : 0 < b) (hR : 0 < R) :
    gaussianBindingEnergy a b (2*a/b) ≤ gaussianBindingEnergy a b R := by
  have hcrit : 0 < 2*a/b := by positivity
  have e := gaussian_binding_energy_square (ne_of_gt ha) (ne_of_gt hR) (b := b)
  have ecrit := gaussian_binding_energy_square (ne_of_gt ha) (ne_of_gt hcrit) (b := b)
  have heq : 1/(2*a/b)-b/(2*a) = 0 := by
    field_simp [ne_of_gt ha, ne_of_gt hb]
  rw [heq] at ecrit
  nlinarith [mul_nonneg ha.le (sq_nonneg (1/R-b/(2*a)))]

theorem self_gravity_dilation_virial {T W : ℝ} (hT : 0 < T) (hW : W < 0) :
    let scale := -W/(2*T)
    0 < scale ∧ 2*(scale^2*T)+scale*W = 0 := by
  dsimp
  constructor
  · exact div_pos (neg_pos.mpr hW) (by positivity)
  · field_simp [ne_of_gt hT]
    ring

/-- For an exponential on the half-line, a positive decay constant must
satisfy its Robin boundary condition. The corresponding eigenvalue is -decay². -/
def RobinBoundMode (boundary eigenvalue : ℝ) : Prop :=
  ∃ decay : ℝ, 0 < decay ∧ -decay = boundary ∧ eigenvalue = -decay^2

theorem robin_bound_mode_iff {boundary eigenvalue : ℝ} :
    RobinBoundMode boundary eigenvalue ↔ boundary < 0 ∧ eigenvalue = -boundary^2 := by
  constructor
  · rintro ⟨decay, hpos, rfl, he⟩
    exact ⟨neg_lt_zero.mpr hpos, by simpa using he⟩
  · rintro ⟨h, rfl⟩
    exact ⟨-boundary, neg_pos.mpr h, neg_neg _, by ring⟩

theorem robin_no_normalizable_exponential_at_edge {eigenvalue : ℝ} :
    ¬ RobinBoundMode 0 eigenvalue := by simp [robin_bound_mode_iff]

theorem strict_budget_excludes_reachable_radiation {X H : Type*}
    {step : X → X → Prop} {mass : X → ℝ} {radiative : X → Prop} {x : X}
    {candidate : H → Prop} {cost : H → ℝ} {floor budget : ℝ}
    (hfloor : NecessaryFloor candidate cost floor) (hle : budget ≤ floor)
    (link : ∀ y, ConfigurationReach step x y → ReducingRadiation mass radiative x y →
        StrictAffordable candidate cost budget) :
    ConfigurationStable step mass radiative x := by
  rintro ⟨y,hr,hf⟩
  exact universal_floor_strict_exclusion hfloor hle (link y hr hf)

end SubcriticalDM
