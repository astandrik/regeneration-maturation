import Std

/-!
A single sorted rank. First observed exit u, observed death v, underlying
exit j and underlying death t. The nonnegative lag caps p and q may differ.
The code below proves the pointwise steps. The manuscript shows how to
combine ranks and arms, handle unknown sample sizes and check denominators.
-/

namespace Ranks

def Fits (e a b c d p q u v j t : Rat) : Prop :=
  a ≤ u ∧ u ≤ b ∧ c ≤ v ∧ v ≤ d ∧ u ≤ v ∧
  e ≤ j ∧ j ≤ t ∧ 0 ≤ u-j ∧ u-j ≤ p ∧ 0 ≤ v-t ∧ v-t ≤ q

theorem corners (e a b c d p q : Rat)
    (he : e ≤ a) (hf : e ≤ c) (ha : a ≤ b) (hb : c ≤ d) (hc : a ≤ d)
    (hp : 0 ≤ p) (hq : 0 ≤ q) :
    let fits := Fits e a b c d p q
    let f := max e (a-p)
    let g := min b d
    fits a d f d ∧ fits g (max g c) g (max g (c-q)) ∧
      fits a (max a c) f (max f (max a c-q)) := by
  simp only [Fits, Rat.min_def, Rat.max_def]
  grind

theorem bound (e a b c d p q u v j t : Rat)
    (w : Fits e a b c d p q u v j t) :
    let f := max e (a-p)
    let g := min b d
    max f (max a c-q) ≤ t ∧ t ≤ d ∧
      ∀ r : Rat, 0 ≤ r → r ≤ 1 →
        f-r*d ≤ j-r*t ∧ j-r*t ≤ g-r*max g (c-q) := by
  unfold Fits at w
  have early : max e (a-p) ≤ j := by grind
  have late : j ≤ min b d := by grind
  have tv : t ≤ d := by grind
  refine ⟨by grind, tv, ?_⟩
  intro r hr hu
  have scale := Rat.mul_le_mul_of_nonneg_left tv hr
  have cap := Rat.mul_le_mul_of_nonneg_left (show c-q ≤ t by grind) hr
  have slope := Rat.mul_nonneg (a:=1-r) (b:=min b d-j) (by grind) (by grind)
  have baseline := Rat.mul_le_mul_of_nonneg_left (show j ≤ t by grind) hr
  constructor
  · grind
  · rw [Rat.max_def]
    split <;> grind

theorem missing (r e b j t : Rat) (hr : 0 ≤ r) (hu : r ≤ 1)
    (h : e ≤ j) (k : j ≤ t) (f : t ≤ b) :
    e-r*b ≤ j-r*t ∧ j-r*t ≤ b-r*b := by
  have small := Rat.mul_le_mul_of_nonneg_left f hr
  have large := Rat.mul_le_mul_of_nonneg_left (show j ≤ t from k) hr
  have slope := Rat.mul_nonneg (a:=1-r) (b:=b-j) (by grind) (by grind)
  grind
end Ranks
