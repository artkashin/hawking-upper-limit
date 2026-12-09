import SubcriticalDM.RelativisticKinematics

noncomputable section

namespace SubcriticalDM

def CMRemnant (E Q p : ℝ) : ℝ := Real.sqrt ((E-Q)^2-p^2)

theorem cm_remnant_invariant {E Q p : ℝ} (h : 0 ≤ (E-Q)^2-p^2) :
    (CMRemnant E Q p)^2=(E-Q)^2-p^2 := Real.sq_sqrt h

def mergerStep {α : Type*} (input output : List α) : Prop :=
  ∃ (a b : α) (rest products : List α),
    input=a::b::rest ∧ output=products++rest ∧ products.length ≤ 1

theorem merger_strict_count_loss {α : Type*} {input output : List α}
    (h : mergerStep input output) : output.length < input.length := by
  obtain ⟨a,b,rest,products,rfl,rfl,hp⟩ := h
  simp only [List.length_append,List.length_cons]
  omega

theorem no_merging_fixed_population {α : Type*} {x : List α} : ¬ mergerStep x x := by
  intro h
  exact (Nat.lt_irrefl _) (merger_strict_count_loss h)

theorem balanced_mergers_can_straddle (Mc : ℝ) (hc : 0 < Mc) :
    ∃ b₁ b₂ above below : ℝ, 0<b₁ ∧ b₁<Mc ∧ 0<b₂ ∧ b₂<Mc ∧
      0<below ∧ below<Mc ∧ Mc<above ∧
      below = CMRemnant (b₁+b₂) (Mc/2) 0 ∧
      above = CMRemnant (b₁+b₂) (Mc/4) 0 := by
  -- Pick a slightly unequal pair so the two losses straddle the activation mass.
  have h₀ : 0 ≤ (3*Mc/4+2*Mc/3)-Mc/2 := by linarith
  have h₁ : 0 ≤ (3*Mc/4+2*Mc/3)-Mc/4 := by linarith
  refine ⟨3*Mc/4,2*Mc/3,7*Mc/6,11*Mc/12,by positivity,by linarith,
    by positivity,by linarith,by positivity,by linarith,by linarith,?_,?_⟩
  · unfold CMRemnant
    rw [zero_pow (by decide : (2:ℕ)≠0),sub_zero,Real.sqrt_sq h₀]
    ring
  · unfold CMRemnant
    rw [zero_pow (by decide : (2:ℕ)≠0),sub_zero,Real.sqrt_sq h₁]
    ring

end SubcriticalDM
