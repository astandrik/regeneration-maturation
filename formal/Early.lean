import Std

namespace Early

/-- s lists recorded (maturation,death) ages for maturers only.
    x counts early deaths through b and y counts them strictly before c.
    The assumption x ≤ y encodes the shared early-death restriction. -/
theorem longRecord (s : List (Nat × Nat)) (a b c j k x y : Nat)
    (xle : x ≤ y)
    (e : k ≤ s.countP (fun z => decide (z.1 ≤ b)) + x)
    (hi : s.countP (fun z => decide (z.1 ≤ b)) ≤ j)
    (lo : j ≤ s.countP (fun z => decide (z.1 ≤ a)))
    (d : s.countP (fun z => decide (z.2 < c)) + y < k) :
    ∃ z ∈ s, z.1 ≤ a ∧ c ≤ z.2 := by
  apply Classical.byContradiction
  intro h
  have aux : s.countP (fun z => decide (z.1 ≤ a)) ≤
      s.countP (fun z => decide (z.2 < c)) := by
    apply List.countP_mono_left
    intro z hz hm
    apply decide_eq_true
    have left := of_decide_eq_true hm
    exact Nat.lt_of_not_ge (fun right => h ⟨z,hz,left,right⟩)
  omega

/-- Shift both HE-02 calendars by any common number of days. -/
theorem anyPhase (offset x y : Nat)
    (a : 291 % 7 = offset % 7 ∨ 291 % 7 = (offset+4) % 7)
    (b : x % 7 = offset % 7 ∨ x % 7 = (offset+4) % 7)
    (c : y % 7 = offset % 7 ∨ y % 7 = (offset+4) % 7) :
    x+y ≠ 885 := by
  omega

end Early
