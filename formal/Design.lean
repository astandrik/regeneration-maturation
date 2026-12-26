import Std

/-!
Open rational intervals. For a fixed paired table, let (dl,du) and (ml,mu)
be the ranges of the two contrasts on separate clocks. Their difference is
the contrast of durations. The query game below lets the adversary return
interior answers. This suffices for the lower bound in the article.
-/
namespace Design

private theorem inner (a b c d : Rat)
    (h : a < c) (i : a < d) (j : b < c) (k : b < d) :
    ∃ z : Rat, a < z ∧ b < z ∧ z < c ∧ z < d := by
  rcases (@Rat.le_total a b) with ha | ha <;> rcases (@Rat.le_total c d) with hb | hb
  · exact ⟨(b+c)/2, by grind⟩
  · exact ⟨(b+d)/2, by grind⟩
  · exact ⟨(a+c)/2, by grind⟩
  · exact ⟨(a+d)/2, by grind⟩

/-- One joint center from which either clock can vary while the other stays put. -/
theorem commonCenter (dl du ml mu r : Rat) (hr : 0 ≤ r) :
    (∃ z : Rat, ∀ w : Rat, -r ≤ w → w ≤ r →
      dl < z+w ∧ z+w < du ∧ ml < z-w ∧ z-w < mu) ↔
    2*r < du-dl ∧ 2*r < mu-ml ∧ 2*r < du-ml ∧ 2*r < mu-dl := by
  constructor
  · rintro ⟨z,h⟩
    have e := h r (by grind) (by grind)
    have f := h (-r) (by grind) (by grind)
    grind
  · rintro ⟨_,_,_,_⟩
    obtain ⟨z, h⟩ := inner (dl+r) (ml+r) (du-r) (mu-r)
      (by grind) (by grind) (by grind) (by grind)
    refine ⟨z, ?_⟩
    intro w hw ht
    grind

/-- The first clock alone is to be fixed for contrasts of either sign. -/
theorem fixedClock (dl du ml mu r : Rat) (hr : 0 ≤ r) :
    (∃ z : Rat, dl < z ∧ z < du ∧ ∀ w : Rat, -r ≤ w → w ≤ r →
      ml < z-w ∧ z-w < mu) ↔
    dl < du ∧ 2*r < mu-ml ∧ r < du-ml ∧ r < mu-dl := by
  constructor
  · rintro ⟨z,_,_,h⟩
    have e := h r (by grind) (by grind)
    have f := h (-r) (by grind) (by grind)
    grind
  · rintro ⟨_,_,_,_⟩
    obtain ⟨z, h⟩ := inner dl (ml+r) du (mu-r)
      (by grind) (by grind) (by grind) (by grind)
    refine ⟨z, by grind, by grind, ?_⟩
    intro w hw ht
    grind

/-- With more than twice the separation remaining, a reply can keep both signs. -/
theorem keepOpen (L W V r : Rat) (a : L < -r) (b : r < L+W)
    (c : V < W) (h : 2*r < V) :
    ∃ z : Rat, 0 < z ∧ z < W-V ∧ L+z < -r ∧ r < L+z+V := by
  obtain ⟨z,hz⟩ := inner 0 (r-L-V) (W-V) (-r-L)
    (by grind) (by grind) (by grind) (by grind)
  exact ⟨z,by grind⟩

variable {S : Type}

/-- An open residual interval does not contain both -r and r. -/
def safe (W : S → Rat) (r : Rat) (s : S) (L : Rat) : Prop :=
  -r ≤ L ∨ L + W s ≤ r

/-- Fixed choice path to width at most twice the separation. -/
def cover (E : S → S → Prop) (W : S → Rat) (r : Rat) : Nat → S → Prop
  | 0, s => W s ≤ 2*r
  | n+1, s => W s ≤ 2*r ∨ ∃ t, E s t ∧ cover E W r n t

/-- A query can be chosen after previous answers. Reply z can be any interior value
of the newly revealed block's signed contribution above its infimum. -/
def game (E : S → S → Prop) (W : S → Rat) (r : Rat) : Nat → S → Rat → Prop
  | 0, s, L => safe W r s L
  | n+1, s, L => safe W r s L ∨
      ∃ t, E s t ∧ ∀ z : Rat, 0 < z → z < W s-W t → game E W r n t (L+z)

private theorem fixedWins (E : S → S → Prop) (W : S → Rat) (r : Rat)
    (k : Nat) (s : S) (L : Rat) (h : cover E W r k s) : game E W r k s L := by
  induction k generalizing s L with
  | zero =>
    rw [cover] at h
    rw [game, safe]
    grind
  | succ k ih =>
    rw [cover] at h
    rw [game]
    rcases h with small | ⟨t,edge,rest⟩
    · left
      unfold safe
      grind
    · exact Or.inr ⟨t,edge,fun z _ _ ↦ ih t (L+z) rest⟩

private theorem adaptiveNeeds (E : S → S → Prop) (W : S → Rat) (r : Rat)
    (loss : ∀ s t, E s t → W t < W s)
    (k : Nat) (s : S) (L : Rat) (a : L < -r) (b : r < L+W s)
    (h : game E W r k s L) : cover E W r k s := by
  induction k generalizing s L with
  | zero =>
    rw [game,safe] at h
    grind
  | succ k ih =>
    rw [game,safe] at h
    rw [cover]
    rcases h with stop | ⟨t,edge,after⟩
    · grind
    · right
      refine ⟨t,edge,?_⟩
      by_cases small : W t ≤ 2*r
      · cases k with
        | zero => exact small
        | succ n =>
          rw [cover]
          exact Or.inl small
      · obtain ⟨z,z0,z1,lo,hi⟩ := keepOpen L (W s) (W t) r a b (loss s t edge) (by grind)
        exact ih t (L+z) lo hi (after z z0 z1)

/-- No benefit of adaptive state choices for this interior-answer game. -/
theorem costEquivalence (S : Type) (E : S → S → Prop) (W : S → Rat) (r : Rat)
    (loss : ∀ s t, E s t → W t < W s) (k : Nat) (s : S) (L : Rat)
    (a : L < -r) (b : r < L+W s) :
    game E W r k s L ↔ cover E W r k s :=
  ⟨adaptiveNeeds E W r loss k s L a b, fixedWins E W r k s L⟩

end Design
