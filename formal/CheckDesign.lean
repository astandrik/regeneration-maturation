import Design
open Design

example (dl du ml mu r : Rat) (hr : 0 ≤ r) :
    (∃ z : Rat, ∀ w : Rat, -r ≤ w → w ≤ r →
      dl < z+w ∧ z+w < du ∧ ml < z-w ∧ z-w < mu) ↔
    2*r < du-dl ∧ 2*r < mu-ml ∧ 2*r < du-ml ∧ 2*r < mu-dl :=
  commonCenter dl du ml mu r hr

example (dl du ml mu r : Rat) (hr : 0 ≤ r) :
    (∃ z : Rat, dl < z ∧ z < du ∧ ∀ w : Rat, -r ≤ w → w ≤ r →
      ml < z-w ∧ z-w < mu) ↔
    dl < du ∧ 2*r < mu-ml ∧ r < du-ml ∧ r < mu-dl :=
  fixedClock dl du ml mu r hr

example (L W V r : Rat) (a : L < -r) (b : r < L + W)
    (c : V < W) (h : 2*r < V) :
    ∃ z : Rat, 0 < z ∧ z < W-V ∧ L+z < -r ∧ r < L+z+V :=
  keepOpen L W V r a b c h

example (S : Type) (E : S → S → Prop) (W : S → Rat) (r : Rat)
    (loss : ∀ s t, E s t → W t < W s) (k : Nat) (s : S) (L : Rat)
    (a : L < -r) (b : r < L+W s) :
    game E W r k s L ↔ cover E W r k s :=
  costEquivalence S E W r loss k s L a b

#print axioms Design.commonCenter
#print axioms Design.fixedClock
#print axioms Design.keepOpen
#print axioms Design.costEquivalence
