import Early

example (s : List (Nat × Nat)) (a b c j k x y : Nat)
    (xle : x ≤ y)
    (e : k ≤ s.countP (fun z => decide (z.1 ≤ b)) + x)
    (hi : s.countP (fun z => decide (z.1 ≤ b)) ≤ j)
    (lo : j ≤ s.countP (fun z => decide (z.1 ≤ a)))
    (d : s.countP (fun z => decide (z.2 < c)) + y < k) :
    ∃ z ∈ s, z.1 ≤ a ∧ c ≤ z.2 :=
  Early.longRecord s a b c j k x y xle e hi lo d

example (offset x y : Nat)
    (a : 291 % 7 = offset % 7 ∨ 291 % 7 = (offset+4) % 7)
    (b : x % 7 = offset % 7 ∨ x % 7 = (offset+4) % 7)
    (c : y % 7 = offset % 7 ∨ y % 7 = (offset+4) % 7) :
    x+y ≠ 885 :=
  Early.anyPhase offset x y a b c

#print axioms Early.longRecord
#print axioms Early.anyPhase
