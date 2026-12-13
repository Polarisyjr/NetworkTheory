import M171_Certificate

namespace Route1.Threshold

open Certificate Finset Classical
noncomputable section

variable {V E : Type} [Fintype V] [Fintype E] {G : Network V E} {x : E → ℝ}
    {F R A : ℝ}

def level (p : V → ℝ) (s : V) (R : ℝ) (i : ℕ) := p s - i*R

omit [Fintype E] in
theorem gap (p : V → ℝ) (s : V) (pos : 0 < R) :
    ∃ i < Fintype.card V, ∀ v, p v < level p s R i →
      p v < level p s R i - R := by
  by_contra! h
  let n := Fintype.card V
  have existsV (i : Fin n) : ∃ v, p v < level p s R i.val ∧
      level p s R i.val - R ≤ p v := h i i.isLt
  choose v hv using existsV
  have sep (i j : Fin n) (lt : i < j) : p (v j) < p (v i) := by
    have step : (i.val:ℝ)+1 ≤ j.val := by exact_mod_cast (show i.val+1 ≤ j.val from lt)
    have a := (hv i).2
    have b := (hv j).1
    unfold level at *
    nlinarith [mul_le_mul_of_nonneg_right step pos.le]
  have inj : Function.Injective v := by
    intro i j eq
    rcases lt_trichotomy i j with lt|same|lt
    · exact (ne_of_gt (sep i j lt) (congrArg p eq)).elim
    · exact same
    exact (ne_of_lt (sep j i lt) (congrArg p eq)).elim
  have outside : s ∉ univ.image v := by
    intro mem
    obtain ⟨i,_,eq⟩ := mem_image.mp mem
    have a := (hv i).1
    rw [eq] at a
    unfold level at a
    linarith [show 0 ≤ (i.val:ℝ)*R by positivity]
  have count := card_le_univ (insert s (univ.image v))
  rw [card_insert_of_not_mem outside,card_image_of_injective _ inj,card_univ,
    Fintype.card_fin] at count
  exact Nat.not_succ_le_self n count

-- Complementarity is needed only on the two actual choices, after
-- restoring the unperturbed supplies. Artificial arcs carry no flow.
structure Dual (G : Network V E) (x : E → ℝ) (F : ℝ) (p : V → ℝ) (R A : ℝ) where
  right : E → ℝ
  ret : ℝ
  tail : ∀ e, p (G.a e) - right e ≤ 2*A+R
  head : ∀ e, p (G.b e) - right e ≤ 2*A+R
  used : ∀ e, 0 < x e → 2*A ≤ p (G.a e) - right e
  free : ∀ e, x e < G.u e → 2*A ≤ p (G.b e) - right e
  back : p G.t - ret ≤ A+R
  slack : F < ∑ e, G.u e → 2*A ≤ p G.s - ret

variable {p : V → ℝ}

omit [Fintype V] in
theorem residual (z : Dual G x F p R A) (e : E) :
    (x e < G.u e → p (G.a e) - p (G.b e) ≤ R) ∧
    (0 < x e → p (G.b e) - p (G.a e) ≤ R) := by
  constructor
  · intro h
    linarith [z.tail e,z.free e h]
  intro h
  linarith [z.head e,z.used e h]

omit [Fintype V] in
theorem full (f : Flow G x F) (enough : ∑ e, G.u e ≤ F) :
    Cut G {G.s} ∧ F = cap G {G.s} := by
  have s : Cut G {G.s} := by simp [Cut,G.distinct.symm]
  refine ⟨s, le_antisymm (weak f s) (le_trans ?_ enough)⟩
  apply sum_le_sum
  intro e _
  split
  · exact le_rfl
  exact (f.box e).1.trans (f.box e).2

def read (G : Network V E) (p : V → ℝ) (R : ℝ) (i : ℕ) : Finset V :=
  if level p G.s R i ≤ p G.t then {G.s}
  else univ.filter (fun v => level p G.s R i ≤ p v)

theorem extract (f : Flow G x F) (z : Dual G x F p R A) (pos : 0 < R)
    (wide : Fintype.card V * R < A-R)
    (i : ℕ) (hi : i < Fintype.card V)
    (empty : ∀ v, p v < level p G.s R i → p v < level p G.s R i - R) :
    Cut G (read G p R i) ∧ F = cap G (read G p R i) := by
  let l := level p G.s R i
  unfold read
  split
  · rename_i ht
    apply full f
    by_contra! h
    have lt : (i:ℝ) < Fintype.card V := by exact_mod_cast hi
    unfold level at ht
    linarith [mul_lt_mul_of_pos_right lt pos,z.back,z.slack h]
  rename_i ht
  let S := univ.filter (fun v => l ≤ p v)
  have mem (v) : v ∈ S ↔ l ≤ p v := by simp [S]
  have cut : Cut G S := by
    constructor
    · rw [mem]
      unfold l level
      exact sub_le_self _ (by positivity)
    exact mt (mem _).mp ht
  have below (v) (no : v ∉ S) : p v < l-R :=
    empty _ (lt_of_not_ge (mt (mem v).mpr no))
  refine ⟨cut,saturated f cut ?_ ?_⟩
  · intro e a b
    apply le_antisymm (f.box e).2
    by_contra! lt
    linarith [(mem _).mp a,below _ b,(residual z e).1 lt]
  intro e b a
  apply le_antisymm _ (f.box e).1
  by_contra! lt
  linarith [(mem _).mp b,below _ a,(residual z e).2 lt]

-- Raw, possibly infeasible potentials. A support arc can be loose by
-- L, and any arc can violate feasibility by B. Shift right witnesses
-- only in the proof. The original left labels do not change.
def widen (right : E → ℝ) (ret L B : ℝ)
    (tail : ∀ e, p (G.a e) - right e ≤ 2*A+R+B)
    (head : ∀ e, p (G.b e) - right e ≤ 2*A+R+B)
    (used : ∀ e, 0 < x e → 2*A-L ≤ p (G.a e) - right e)
    (free : ∀ e, x e < G.u e → 2*A-L ≤ p (G.b e) - right e)
    (back : p G.t - ret ≤ A+R+B)
    (slack : F < ∑ e, G.u e → 2*A-L ≤ p G.s - ret) :
    Dual G x F p (R+B+L) A where
  right e := right e-L
  ret := ret-L
  tail e := by dsimp only; linarith [tail e]
  head e := by dsimp only; linarith [head e]
  used e h := by dsimp only; linarith [used e h]
  free e h := by dsimp only; linarith [free e h]
  back := by linarith
  slack h := by linarith [slack h]

theorem early {n N D : ℕ} (extra : n+2 ≤ N) (mass : 3 ≤ D) (pos : 0 < R)
    (eq : A = 1+R*((N:ℝ)-1)*D) : n*(2*R) < A-2*R := by
  have h : (n:ℝ)+2 ≤ N := by exact_mod_cast extra
  have d : (3:ℝ) ≤ D := by exact_mod_cast mass
  have w : 0 ≤ R*((N:ℝ)-1) := mul_nonneg pos.le (by linarith [Nat.cast_nonneg (α := ℝ) n])
  nlinarith [mul_le_mul_of_nonneg_left h pos.le,mul_le_mul_of_nonneg_left d w,w]

theorem scale {n N D : ℕ} (extra : n+2 ≤ N) (mass : 1 ≤ D)
    (pos : 0 < R) (eq : A = 1+R*((N:ℝ)-1)*D) :
    n*R < A-R := by
  have h : (n:ℝ)+2 ≤ N := by exact_mod_cast extra
  have d : (1:ℝ) ≤ D := by exact_mod_cast mass
  have w : 0 ≤ R*((N:ℝ)-1) := mul_nonneg pos.le (by linarith [Nat.cast_nonneg (α := ℝ) n])
  nlinarith [mul_le_mul_of_nonneg_left h pos.le,mul_le_mul_of_nonneg_left d w]

end
end Route1.Threshold
