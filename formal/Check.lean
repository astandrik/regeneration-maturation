import Visit
open StageCheck

-- Explicit types are fixed separately from the proof file.
example (n : Nat) (F : Nat → Nat)
    (hb : ∀ t, F t ≤ n) (hm : ∀ s t, s ≤ t → F s ≤ F t) (he : ∃ t, F t = n) :
    ∃ q : Nat → Nat, ∀ k, 0 < k → k ≤ n → ∀ t, q k ≤ t ↔ k ≤ F t :=
  quantiles n F hb hm he

example (n : Nat) (F G q r : Nat → Nat) (d : Nat)
    (hF : ∀ t, F t ≤ n) (hG : ∀ t, G t ≤ n)
    (hq : ∀ k, 0 < k → k ≤ n → ∀ t, q k ≤ t ↔ k ≤ F t)
    (hr : ∀ k, 0 < k → k ≤ n → ∀ t, r k ≤ t ↔ k ≤ G t) :
    (∀ t, F t ≤ G (t+d)) ↔ (∀ k, 0 < k → k ≤ n → r k ≤ q k+d) :=
  shifted n F G q r d hF hG hq hr

example (I : Type) (n : Nat) (F : I → Nat → Nat) (E : I → I → Nat → Prop)
    (hb : ∀ i t, F i t ≤ n)
    (hm : ∀ i s t, s ≤ t → F i s ≤ F i t)
    (he : ∀ i, ∃ t, F i t = n) :
    (∀ i j d, E i j d → ∀ t, F i t ≤ F j (t+d)) ↔
      ∃ q : I → Nat → Nat,
        (∀ i k, 0 < k → k ≤ n → ∀ t, q i k ≤ t ↔ k ≤ F i t) ∧
        (∀ i j d, E i j d → ∀ k, 0 < k → k ≤ n → q j k ≤ q i k+d) :=
  simultaneous I n F E hb hm he

example (u v c : Int) :
    v-u ≤ c ↔ ∀ k : Int, k ≤ v → k-c ≤ u := threshold u v c

example (a b c d p q : Int) (hp : 0 ≤ p) (ho : p ≤ q) :
    (∃ t : Int, c < t ∧ t ≤ d ∧ ∀ w : Int, p ≤ w → w ≤ q →
      a < t-w ∧ t-w ≤ b) ↔ max c (a+q) < min d (b+p) :=
  sameDeath a b c d p q hp ho

example (a b c d p q : Int) (hp : 0 ≤ p) (ho : p ≤ q) :
    (∃ m : Int, a < m ∧ m ≤ b ∧ ∀ w : Int, p ≤ w → w ≤ q →
      c < m+w ∧ m+w ≤ d) ↔ max a (c-p) < min b (d-q) :=
  sameTransition a b c d p q hp ho

example (a b c d p q : Int) (hp : 0 ≤ p) (ho : p ≤ q) :
    ((∃ t : Int, c < t ∧ t ≤ d ∧ ∀ w : Int, p ≤ w → w ≤ q →
       a < t-w ∧ t-w ≤ b) ∧
     (∃ m : Int, a < m ∧ m ≤ b ∧ ∀ w : Int, p ≤ w → w ≤ q →
       c < m+w ∧ m+w ≤ d)) ↔
      c-b < p ∧ q < d-a ∧ q-p < min (b-a) (d-c) :=
  eitherClock a b c d p q hp ho

example (x y : Nat) (hx : x % 7 = 0 ∨ x % 7 = 4)
    (hy : y % 7 = 0 ∨ y % 7 = 4) : x+y ≠ 885 :=
  incompatible x y hx hy

#print axioms StageCheck.quantiles
#print axioms StageCheck.shifted
#print axioms StageCheck.simultaneous
#print axioms StageCheck.threshold
#print axioms StageCheck.sameDeath
#print axioms StageCheck.sameTransition
#print axioms StageCheck.eitherClock
#print axioms StageCheck.incompatible
