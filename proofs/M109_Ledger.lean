import Mathlib.Tactic

namespace Route1.Ledger

variable {V : Type} [Fintype V]

structure Frame (V : Type) [Fintype V] (level : V → ℕ) (cap : V → ℝ) (θ : ℝ) where
  edge : V → V → ℝ
  buf : V → ℝ
  owe : V → ℝ
  pos : ∀ u v, 0 ≤ edge u v
  down : ∀ u v, edge u v ≠ 0 → level u < level v
  stable : ∀ v, 0 ≤ buf v ∧ buf v ≤ θ
  equation : ∀ v, owe v = buf v + ∑ u, edge u v * owe u
  room : ∀ v, θ + ∑ u, edge u v * cap u ≤ cap v

variable {level : V → ℕ} {cap : V → ℝ} {θ : ℝ}

omit [Fintype V] in
theorem forward (level : V → ℕ) (P : V → Prop)
    (h : ∀ v, (∀ u, level u < level v → P u) → P v) : ∀ v, P v := by
  have aux (k : ℕ) : ∀ v, level v < k → P v := by
    induction k with
    | zero => intro v hv; omega
    | succ k ih =>
      intro v hv
      exact h v fun u hu => ih u (by omega)
  exact fun v => aux (level v + 1) v (by omega)

theorem bounded (A : Frame V level cap θ) (v : V) :
    0 ≤ A.owe v ∧ A.owe v ≤ cap v := by
  refine forward level (fun i => 0 ≤ A.owe i ∧ A.owe i ≤ cap i) ?_ v
  intro i ih
  rw [A.equation i]
  constructor
  · apply add_nonneg (A.stable i).1
    apply Finset.sum_nonneg
    intro j _
    by_cases e : A.edge j i = 0
    · simp [e]
    exact mul_nonneg (A.pos j i) (ih j (A.down j i e)).1
  · apply le_trans _ (A.room i)
    apply add_le_add (A.stable i).2
    apply Finset.sum_le_sum
    intro j _
    by_cases e : A.edge j i = 0
    · simp [e]
    exact mul_le_mul_of_nonneg_left (ih j (A.down j i e)).2 (A.pos j i)

-- Retire all lost weight first, flush using 'keep', then add new wires.
structure Event (A B : Frame V level cap θ) where
  keep : V → V → ℝ
  keep0 : ∀ u v, 0 ≤ keep u v
  old : ∀ u v, keep u v ≤ A.edge u v
  fresh : ∀ u v, keep u v ≤ B.edge u v
  ideal : V → ℝ
  sent : V → ℝ
  src : V → ℝ
  extra : V → ℝ
  substochastic : ∀ u, ∑ v, keep u v ≤ 1
  sent0 : ∀ v, 0 ≤ sent v
  input0 : ∀ v, 0 ≤ src v + extra v
  cover : ∀ v, ∑ u, (A.edge u v - keep u v) * cap u ≤ extra v
  calcIdeal : ∀ v, ideal v = src v + ∑ u, keep u v * ideal u
  balance : ∀ v, B.buf v + sent v =
    A.buf v + src v + extra v + ∑ u, keep u v * sent u

variable {A B : Frame V level cap θ}

theorem step (E : Event A B) (v : V) :
    A.owe v + E.ideal v ≤ B.owe v + E.sent v := by
  refine forward level (fun i => A.owe i + E.ideal i ≤ B.owe i + E.sent i) ?_ v
  intro i ih
  have h (j : V) :
      A.edge j i * A.owe j + E.keep j i * E.ideal j ≤
      B.edge j i * B.owe j + E.keep j i * E.sent j +
        (A.edge j i - E.keep j i) * cap j := by
    have h₁ := mul_le_mul_of_nonneg_left (bounded A j).2 (sub_nonneg.mpr (E.old j i))
    have h₂ := mul_le_mul_of_nonneg_right (E.fresh j i) (bounded B j).1
    have h₃ : E.keep j i * (A.owe j + E.ideal j) ≤ E.keep j i * (B.owe j + E.sent j) := by
      by_cases e : A.edge j i = 0
      · have hz := le_antisymm ((E.old j i).trans e.le) (E.keep0 j i)
        simp [hz]
      exact mul_le_mul_of_nonneg_left (ih j (A.down j i e)) (E.keep0 j i)
    linarith
  have H := Finset.sum_le_sum (s := Finset.univ) (fun j _ => h j)
  simp only [Finset.sum_add_distrib] at H
  linarith only [A.equation i, B.equation i, E.balance i, E.calcIdeal i, E.cover i, H]

def paid (E : Event A B) := ∑ v, (E.src v + E.extra v)

def stored (L : ℝ) (A : Frame V level cap θ) := ∑ v, (L - level v)*A.buf v

theorem one_cost (E : Event A B) (L : ℝ) (hl : ∀ v, (level v : ℝ)+1 ≤ L) :
    stored L B + ∑ v, E.sent v ≤ stored L A + L*paid E := by
  have out (u : V) :
      ∑ v, (L - level v)*(E.keep u v * E.sent u) ≤ ((L - level u)-1)*E.sent u := by
    have h (v : V) :
        (L - level v)*(E.keep u v * E.sent u) ≤ ((L - level u)-1)*E.sent u * E.keep u v := by
      by_cases e : A.edge u v = 0
      · have hz := le_antisymm ((E.old u v).trans e.le) (E.keep0 u v)
        simp [hz]
      have hlt : (level u : ℝ)+1 ≤ level v := by exact_mod_cast A.down u v e
      have hnm := mul_nonneg (E.keep0 u v) (E.sent0 u)
      linarith [mul_le_mul_of_nonneg_right hlt hnm]
    apply le_trans (Finset.sum_le_sum fun v _ => h v)
    rw [← Finset.mul_sum]
    exact mul_le_of_le_one_right
      (mul_nonneg (by linarith [hl u]) (E.sent0 u)) (E.substochastic u)
  have inv (v : V) : (L - level v)*B.buf v + (L - level v)*E.sent v ≤
      (L - level v)*A.buf v + L*(E.src v + E.extra v) +
      ∑ u, (L - level v)*(E.keep u v*E.sent u) := by
    rw [← Finset.mul_sum]
    linarith [congrArg (fun t : ℝ => (L - level v)*t) (E.balance v),
      mul_nonneg (Nat.cast_nonneg (α := ℝ) (level v)) (E.input0 v)]
  have ho := Finset.sum_le_sum (s := Finset.univ) (fun u _ => out u)
  have hi := Finset.sum_le_sum (s := Finset.univ) (fun v _ => inv v)
  simp only [Finset.sum_add_distrib] at hi
  rw [Finset.sum_comm] at ho
  simp only [sub_mul, Finset.sum_sub_distrib, one_mul] at ho hi
  unfold stored paid
  simp only [sub_mul, Finset.sum_sub_distrib, Finset.mul_sum, mul_add, Finset.sum_add_distrib]
  simp only [mul_add, Finset.sum_add_distrib] at hi
  linarith only [ho, hi]

inductive History (level : V → ℕ) (cap : V → ℝ) (θ : ℝ) :
    Frame V level cap θ → Frame V level cap θ → (V → ℝ) → (V → ℝ) → ℝ → Prop
  | empty (A) : History level cap θ A A 0 0 0
  | extend {A B C I S x} (prev : History level cap θ A B I S x) (E : Event B C) :
      History level cap θ A C (I + E.ideal) (S + E.sent) (x + paid E)

theorem interval {x : ℝ} {I S : V → ℝ} (H : History level cap θ A B I S x) (v : V) :
    I v ≤ S v + cap v := by
  suffices h : A.owe v + I v ≤ B.owe v + S v by
    linarith [(bounded A v).1, (bounded B v).2]
  induction H with
  | empty => simp
  | extend prev E ih =>
    simp only [Pi.add_apply]
    linarith [step E v]

theorem total {x : ℝ} {I S : V → ℝ} (H : History level cap θ A B I S x)
    (L : ℝ) (hl : ∀ v, (level v : ℝ)+1 ≤ L) :
    stored L B + ∑ v, S v ≤ stored L A + L*x := by
  induction H with
  | empty => simp
  | extend prev E ih =>
    simp only [Pi.add_apply, Finset.sum_add_distrib]
    linarith [one_cost E L hl]

end Route1.Ledger
