import Std

/- Local order argument. T indexes advanced time, A labels outgoing rays,
   B is the ordered codomain of the two expansions. -/
namespace Phase24
variable {T A B : Type} [LT T] [LT A] [LT B]

theorem doubleCross (h : T → A) (out inn : A → T → B) (zero : B)
    (u : A) (l m r : T) (lm : l < m) (mr : m < r)
    (hl : h l < u) (hm : u < h m) (hr : h r < u)
    (marginal : ∀ t, out (h t) t = zero)
    (outer : ∀ t x y, x < y → out y t < out x t)
    (future : ∀ t, inn u t < zero)
    (ivt : ∀ x y, x < y →
      (out u x < zero ∧ zero < out u y ∨ zero < out u x ∧ out u y < zero) →
      ∃ z, x < z ∧ z < y ∧ out u z = zero) :
    out u l < zero ∧ zero < out u m ∧ out u r < zero ∧ inn u r < zero ∧
    ∃ s t, l < s ∧ s < m ∧ m < t ∧ t < r ∧ out u s = zero ∧ out u t = zero := by
  have L := outer l _ _ hl
  have M := outer m _ _ hm
  have R := outer r _ _ hr
  rw [marginal] at L M R
  obtain ⟨s, ls, sm, es⟩ := ivt l m lm (.inl ⟨L, M⟩)
  obtain ⟨t, mt, tr, et⟩ := ivt m r mr (.inr ⟨M, R⟩)
  exact ⟨L, M, R, future r, s, t, ls, sm, mt, tr, es, et⟩

-- h(v)=v has no return. A ray above a parabolic maximum stays trapped.
theorem monotone (u v w : Int) (pos : 0 < v - u) (later : v < w) :
    0 < w - u := by omega

theorem above (u v : Int) (positive : 0 < u) : -(v*v) - u < 0 := by
  have h : 0 ≤ v*v := by
    by_cases hv : 0 ≤ v
    · exact Int.mul_nonneg hv hv
    · have hneg : 0 ≤ -v := by omega
      simpa only [Int.neg_mul_neg] using Int.mul_nonneg hneg hneg
  omega

-- Identical three samples admit opposite signs at a fourth.
theorem continuation :
    ∃ f g : Nat → Int, f 0 = -1 ∧ f 1 = 1 ∧ f 2 = -1 ∧
      (∀ i, i ≤ 2 → f i = g i) ∧ f 3 < 0 ∧ 0 < g 3 := by
  let f := fun i : Nat => if i = 1 then (1 : Int) else -1
  refine ⟨f, fun i => if i ≤ 2 then f i else 1, rfl, rfl, rfl, ?_, by decide, by decide⟩
  intro i hi
  simp [hi]

#print axioms doubleCross
#print axioms monotone
#print axioms above
#print axioms continuation
end Phase24
