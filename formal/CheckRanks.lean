import Ranks

example (e a b c d p q : Rat)
    (he : e ≤ a) (hf : e ≤ c) (ha : a ≤ b) (hb : c ≤ d) (hc : a ≤ d)
    (hp : 0 ≤ p) (hq : 0 ≤ q) :
    let fits := fun (u v j t : Rat) =>
      a ≤ u ∧ u ≤ b ∧ c ≤ v ∧ v ≤ d ∧ u ≤ v ∧
      e ≤ j ∧ j ≤ t ∧ 0 ≤ u-j ∧ u-j ≤ p ∧ 0 ≤ v-t ∧ v-t ≤ q
    let f := max e (a-p)
    let g := min b d
    fits a d f d ∧ fits g (max g c) g (max g (c-q)) ∧
      fits a (max a c) f (max f (max a c-q)) :=
  Ranks.corners e a b c d p q he hf ha hb hc hp hq

example (e a b c d p q u v j t : Rat)
    (w : a ≤ u ∧ u ≤ b ∧ c ≤ v ∧ v ≤ d ∧ u ≤ v ∧
      e ≤ j ∧ j ≤ t ∧ 0 ≤ u-j ∧ u-j ≤ p ∧ 0 ≤ v-t ∧ v-t ≤ q) :
    let f := max e (a-p)
    let g := min b d
    max f (max a c-q) ≤ t ∧ t ≤ d ∧
      ∀ r : Rat, 0 ≤ r → r ≤ 1 →
        f-r*d ≤ j-r*t ∧ j-r*t ≤ g-r*max g (c-q) :=
  Ranks.bound e a b c d p q u v j t w

example (r e b j t : Rat) (hr : 0 ≤ r) (hu : r ≤ 1)
    (h : e ≤ j) (k : j ≤ t) (f : t ≤ b) :
    e-r*b ≤ j-r*t ∧ j-r*t ≤ b-r*b :=
  Ranks.missing r e b j t hr hu h k f

#print axioms Ranks.corners
#print axioms Ranks.bound
#print axioms Ranks.missing
