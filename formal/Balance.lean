import Std

namespace Balance

/-- A signed perturbation of size h may be fixed before the remaining clock is chosen. -/
theorem robust (x a b h r : Rat) (hh : 0 ≤ h) (hr : 0 ≤ r) :
    (∀ z : Rat, -h ≤ z → z ≤ h →
      ∀ target : Rat, -r ≤ target → target ≤ r →
        ∃ y : Rat, -a < y ∧ y < b ∧ x+z+y = target) ↔
    r+h < a-x ∧ r+h < b+x := by
  constructor
  · intro f
    obtain ⟨u,hu⟩ := f h (by grind) (by grind) (-r) (by grind) (by grind)
    obtain ⟨v,hv⟩ := f (-h) (by grind) (by grind) r (by grind) (by grind)
    grind
  · intro enough z hz0 hz1 target ht0 ht1
    exact ⟨target-x-z,by grind⟩

/-- Range of the difference of two average lags with nonattained upper limits.
    Choosing the positive and negative parts realizes each interior value. -/
theorem lagDiff (b c w : Rat) (hb : 0 < b) (hc : 0 < c) :
    (∃ u v : Rat, 0 ≤ u ∧ u < b ∧ 0 ≤ v ∧ v < c ∧ u-v=w) ↔ -c < w ∧ w < b := by
  constructor
  · rintro ⟨u,v,h⟩
    grind
  · intro within
    rcases (@Rat.le_total 0 w) with h|h
    · exact ⟨w,0,by grind⟩
    · exact ⟨0,-w,by grind⟩

end Balance
