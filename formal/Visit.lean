import Std

/-!
Discrete lemmas used for the count construction and the ambiguity of observation clocks.
A cumulative count includes all events at the given date. A visit interval is open on
the left and closed on the right. One may change the integer unit to a half day.
-/

namespace StageCheck

private theorem firstHit (F : Nat → Nat) (k : Nat)
    (mono : ∀ s t, s ≤ t → F s ≤ F t) (endDay : Nat) (enough : k ≤ F endDay) :
    ∃ d : Nat, ∀ t, d ≤ t ↔ k ≤ F t := by
  induction endDay with
  | zero =>
    refine ⟨0, fun t ↦ ⟨fun _ ↦ Nat.le_trans enough (mono 0 t (Nat.zero_le t)),
      fun _ ↦ Nat.zero_le t⟩⟩
  | succ u ih =>
    by_cases prev : k ≤ F u
    · exact ih prev
    · refine ⟨u+1, fun t ↦ ⟨fun h ↦ Nat.le_trans enough (mono (u+1) t h), ?_⟩⟩
      intro h
      by_cases step : t ≤ u
      · exact False.elim (prev (Nat.le_trans h (mono t u step)))
      · omega

/-- Each positive rank at most the terminal count has an inverse date. -/
theorem quantiles (n : Nat) (F : Nat → Nat)
    (_hb : ∀ t, F t ≤ n) (hm : ∀ s t, s ≤ t → F s ≤ F t) (he : ∃ t, F t = n) :
    ∃ q : Nat → Nat, ∀ k, 0 < k → k ≤ n → ∀ t, q k ≤ t ↔ k ≤ F t := by
  obtain ⟨T, hT⟩ := he
  have inv : ∀ k, ∃ d : Nat, k ≤ n → ∀ t, d ≤ t ↔ k ≤ F t := by
    intro k
    by_cases hk : k ≤ n
    · have h : k ≤ F T := by omega
      obtain ⟨d, hd⟩ := firstHit F k hm T h
      exact ⟨d, fun _ ↦ hd⟩
    · exact ⟨0, fun h ↦ False.elim (hk h)⟩
  exact ⟨fun k ↦ Classical.choose (inv k),
    fun k _ hn ↦ Classical.choose_spec (inv k) hn⟩

/-- A shift restriction on inverse dates is exactly a comparison of counts. -/
theorem shifted (n : Nat) (F G q r : Nat → Nat) (d : Nat)
    (hF : ∀ t, F t ≤ n) (_hG : ∀ t, G t ≤ n)
    (hq : ∀ k, 0 < k → k ≤ n → ∀ t, q k ≤ t ↔ k ≤ F t)
    (hr : ∀ k, 0 < k → k ≤ n → ∀ t, r k ≤ t ↔ k ≤ G t) :
    (∀ t, F t ≤ G (t+d)) ↔ (∀ k, 0 < k → k ≤ n → r k ≤ q k+d) := by
  constructor
  · intro h k hk hn
    have h₁ := (hq k hk hn (q k)).mp (Nat.le_refl _)
    exact (hr k hk hn _).mpr (Nat.le_trans h₁ (h _))
  · intro h t
    by_cases hk : 0 < F t
    · have h₁ := (hq (F t) hk (hF t) t).mpr (Nat.le_refl _)
      have h₂ := h (F t) hk (hF t)
      exact (hr (F t) hk (hF t) (t+d)).mp (by omega)
    · omega

/-- One rank alignment works for every edge, including cycles and ties. -/
theorem simultaneous (I : Type) (n : Nat) (F : I → Nat → Nat) (E : I → I → Nat → Prop)
    (hb : ∀ i t, F i t ≤ n)
    (hm : ∀ i s t, s ≤ t → F i s ≤ F i t)
    (he : ∀ i, ∃ t, F i t = n) :
    (∀ i j d, E i j d → ∀ t, F i t ≤ F j (t+d)) ↔
      ∃ q : I → Nat → Nat,
        (∀ i k, 0 < k → k ≤ n → ∀ t, q i k ≤ t ↔ k ≤ F i t) ∧
        (∀ i j d, E i j d → ∀ k, 0 < k → k ≤ n → q j k ≤ q i k+d) := by
  constructor
  · intro edges
    have e := fun i ↦ quantiles n (F i) (hb i) (hm i) (he i)
    let q := fun i ↦ Classical.choose (e i)
    have hq : ∀ i k, 0 < k → k ≤ n → ∀ t, q i k ≤ t ↔ k ≤ F i t :=
      fun i ↦ Classical.choose_spec (e i)
    refine ⟨q,hq,?_⟩
    intro i j d hij
    exact (shifted n (F i) (F j) (q i) (q j) d (hb i) (hb j) (hq i) (hq j)).mp
      (edges i j d hij)
  · rintro ⟨q,hq,h⟩ i j d hij
    exact (shifted n (F i) (F j) (q i) (q j) d (hb i) (hb j) (hq i) (hq j)).mpr
      (h i j d hij)

/-- Single-arc characterization by implications of thresholds, including negative levels. -/
theorem threshold (u v c : Int) :
    v-u ≤ c ↔ ∀ k : Int, k ≤ v → k-c ≤ u := by
  constructor
  · intro k z hz
    omega
  · intro h
    have := h v (Int.le_refl v)
    omega

/-- Fix the death date, allowing every post-transition integer duration from p through q. -/
theorem sameDeath (a b c d p q : Int) (_hp : 0 ≤ p) (ho : p ≤ q) :
    (∃ t : Int, c < t ∧ t ≤ d ∧ ∀ w : Int, p ≤ w → w ≤ q →
      a < t-w ∧ t-w ≤ b) ↔ max c (a+q) < min d (b+p) := by
  constructor
  · rintro ⟨t,_,_,h⟩
    have := h p (Int.le_refl _) ho
    have hq := h q ho (Int.le_refl _)
    omega
  · intro h
    refine ⟨min d (b+p),by omega,by omega,?_⟩
    intro w hw hx
    omega

/-- Fix the transition date under the same convention. -/
theorem sameTransition (a b c d p q : Int) (_hp : 0 ≤ p) (ho : p ≤ q) :
    (∃ m : Int, a < m ∧ m ≤ b ∧ ∀ w : Int, p ≤ w → w ≤ q →
      c < m+w ∧ m+w ≤ d) ↔ max a (c-p) < min b (d-q) := by
  constructor
  · rintro ⟨m,_,_,h⟩
    have := h p (Int.le_refl _) ho
    have hq := h q ho (Int.le_refl _)
    omega
  · intro h
    refine ⟨min b (d-q),by omega,by omega,?_⟩
    intro w hw hx
    omega

/-- Separate constructions can fix either clock exactly under the stated width criterion. -/
theorem eitherClock (a b c d p q : Int) (hp : 0 ≤ p) (ho : p ≤ q) :
    ((∃ t : Int, c < t ∧ t ≤ d ∧ ∀ w : Int, p ≤ w → w ≤ q →
       a < t-w ∧ t-w ≤ b) ∧
     (∃ m : Int, a < m ∧ m ≤ b ∧ ∀ w : Int, p ≤ w → w ≤ q →
       c < m+w ∧ m+w ≤ d)) ↔
      c-b < p ∧ q < d-a ∧ q-p < min (b-a) (d-c) := by
  rw [sameDeath a b c d p q hp ho, sameTransition a b c d p q hp ho]
  omega

/-- Two middle observations on the specified weekday grid cannot sum to 885 days. -/
theorem incompatible (x y : Nat) (hx : x % 7 = 0 ∨ x % 7 = 4)
    (hy : y % 7 = 0 ∨ y % 7 = 4) : x+y ≠ 885 := by
  omega

end StageCheck
