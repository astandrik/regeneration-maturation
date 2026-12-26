import Balance

example (x a b h r : Rat) (hh : 0 ≤ h) (hr : 0 ≤ r) :
    (∀ z : Rat, -h ≤ z → z ≤ h →
      ∀ t : Rat, -r ≤ t → t ≤ r →
        ∃ y : Rat, -a < y ∧ y < b ∧ x+z+y = t) ↔
    r+h < a-x ∧ r+h < b+x :=
  Balance.robust x a b h r hh hr

example (upperH upperC e : Rat) (h : 0 < upperH) (k : 0 < upperC) :
    (∃ h c : Rat, 0 ≤ h ∧ h < upperH ∧ 0 ≤ c ∧ c < upperC ∧ h-c=e) ↔
      -upperC < e ∧ e < upperH :=
  Balance.lagDiff upperH upperC e h k

#print axioms Balance.robust
#print axioms Balance.lagDiff
