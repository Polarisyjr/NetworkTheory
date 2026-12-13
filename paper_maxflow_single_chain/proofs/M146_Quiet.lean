import M102_Shift
import M125_Bank
import M145_Forest

namespace Route1.Quiet

open Coarea Forest Bank
noncomputable section

variable {V E : Type} [Fintype V] [Fintype E]

-- x is the comparison potential minus the current potential.
-- d includes the objective multiplier already. The per-edge bound follows
-- from nonnegative optimal slack and the multiplicative cache tolerance.
structure Input (V E : Type) [Fintype V] [Fintype E] where
  a : E → V
  b : E → V
  w : E → ℝ
  h : E → ℝ
  x : V → ℝ
  d : V → ℝ
  g : V → ℝ
  J : ℝ
  cost : ∀ e, 0 ≤ h e ∧ h e ≤ w e ∧ w e ≤ 2*h e
  edge : ∀ e, h e * (x (a e)-x (b e)) ≤ 16/15
  adjoint : ∀ y, dot g y = dot d y - ∑ e, h e * (y (a e)-y (b e))
  nonempty : 1 ≤ (Fintype.card E : ℝ)

variable (I : Input V E)

def W := (Fintype.card E : ℝ) + tv I.a I.b I.h I.x

theorem size : 1 ≤ W I := by
  have u : 0 ≤ tv I.a I.b I.h I.x :=
    Finset.sum_nonneg fun i _ => mul_nonneg (I.cost i).1 (abs_nonneg _)
  exact I.nonempty.trans (le_add_of_nonneg_right u)

theorem start : tv I.a I.b I.w I.x ≤ 2*W I := by
  unfold W tv
  rw [mul_add, Finset.mul_sum]
  refine le_trans ?_ (le_add_of_nonneg_left (by positivity))
  apply Finset.sum_le_sum
  intro e _
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (I.cost e).2.2 (abs_nonneg _)

theorem gradient :
    dot I.d I.x + tv I.a I.b I.h I.x - 3*(Fintype.card E : ℝ) ≤ dot I.g I.x := by
  have single (e) : I.h e * |I.x (I.a e) - I.x (I.b e)| +
      I.h e * (I.x (I.a e) - I.x (I.b e)) ≤ 3 := by
    rcases le_total (I.x (I.b e)) (I.x (I.a e)) with h|h
    · rw [abs_of_nonneg (sub_nonneg.mpr h)]
      linarith [I.edge e]
    rw [abs_of_nonpos (sub_nonpos.mpr h), mul_neg]
    linarith
  have z := Finset.sum_le_sum (s := Finset.univ) (fun e _ => single e)
  rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at z
  rw [I.adjoint]
  unfold tv
  linarith

structure Remote (I : Input V E) (b err : ℝ) : Prop where
  bits : 4 ≤ b
  lower : -1 ≤ dot I.d I.x
  bound : err ≤ dot I.d I.x + (32*b+1)*(Fintype.card E : ℝ) + 2*tv I.a I.b I.h I.x
  high : 48*b*(Fintype.card E : ℝ) < err

theorem far {b err : ℝ} (h : Remote I b err) : W I/2 ≤ dot I.g I.x := by
  apply Shift.witness _ _ _ _ I.nonempty h.lower _ (gradient I)
  exact le_of_not_gt fun t =>
    not_le_of_gt h.high (Shift.early _ _ _ _ _ I.nonempty h.bits h.lower t h.bound)

-- A bottom-up list of bank cells, built by appending successively deeper
-- layers. Only the forest tests are used here. The terminal test comes later.
inductive Prefix (I : Input V E) : Chain → (V → V) → ℝ → Prop
  | top : Prefix I [] id 0
  | step {s p t} (before : Prefix I s p t)
      (F : Layer V) (locked : Frozen F I.a I.b I.w p) (c : Cell) (u : ℝ)
      (change : loss F I.x ≤ c.h+u)
      (test : ∀ k, |I.J * dot I.g (ind (side F k) ∘ p)| ≤ F.price k) :
      Prefix I (c::s) (F.root ∘ p) (t+u)

theorem project {s p t} (chain : Prefix I s p t) :
    Trace (W I) s (tv I.a I.b I.w (I.x ∘ p))
      (I.J * dot I.g I.x - I.J * dot I.g (I.x ∘ p)) t := by
  induction chain with
  | top =>
    rw [Function.comp_id, sub_self]
    exact Trace.start _ (start I)
  | @step s p t _ F f c u change test ih =>
    have hw (e : E) : 0 ≤ I.w e := (I.cost e).1.trans (I.cost e).2.1
    have z := Trace.step ih c _ u _ _ change (load F I.a I.b I.w p f hw I.x)
      (score F p I.g I.J test I.x)
    rw [sub_add_sub_cancel] at z
    exact z

-- The exact terminal cut test and the upper sparsifier bound have already
-- been combined. Only finitely many cuts, no test on arbitrary real vectors.
def EndTest (p : V → V) := ∀ S : Set V,
  |I.J * dot I.g (ind S ∘ p)| ≤ 2*tv I.a I.b I.w (ind S ∘ p)

theorem debit_nonpos {s p t b err P} (chain : Prefix I s p t)
    (endtest : EndTest I p) (change : t ≤ W I) (remote : Remote I b err)
    (hp : 0 ≤ P) (hj : 24*(1+2*P)^s.length ≤ I.J) :
    debit (1+2*P) (3*P) (W I) s ≤ 0 := by
  have test := dual p I.g I.a I.b I.w I.J 2 endtest I.x
  exact expensive (by linarith) (size I) (by positivity) (project I chain) change
    (far I remote) (by linarith [le_abs_self (I.J * dot I.g (I.x ∘ p))])
    ((threshold _ hp _).trans hj)

theorem one_failure {s p t b err P e z} (chain : Prefix I s p t)
    (endtest : EndTest I p) (change : t ≤ W I) (remote : Remote I b err)
    (hp : 0 ≤ P) (hj : 24*(1+2*P)^s.length ≤ I.J) (he : 0 ≤ e)
    (event : Toss (1+2*P) (3*P) (W I) e s z) :
    z ≤ bank (1+2*P) s + fee (1+2*P) s.length * e := by
  have hr : 1 ≤ 1+2*P := by linarith
  have q := debit_nonpos I chain endtest change remote hp hj
  linarith [toss hr he event, mul_nonpos_of_nonneg_of_nonpos (bounds hr s).1 q]

-- Input edges of the displayed graph are physical names. Different outcomes
-- can assign different prices to those same edge IDs, even if cells coincide.
theorem draw_moment {s p t P} (chain : Prefix I s p t)
    (change : t ≤ W I) (hp : 0 ≤ P)
    {A : Type} [Fintype A] (a b : A → V) (w : A → ℝ)
    (dom : ∀ S : Set V, tv a b w (ind S) ≤ 2*tv I.a I.b I.w (ind S ∘ p))
    (L : Law Cell) (bill : Fin L.n → A → ℝ)
    (prices : ∀ i, (L.x i).h ≤ tv a b (bill i) I.x)
    (rows : ∀ e, (∑ i, L.w i * bill i e) ≤ P/2*w e) :
    expect L Cell.h ≤ 3*P*W I + ((1+2*P)-1)/2*mass s := by
  have average : expect L Cell.h ≤ P/2 * tv a b w I.x := by
    calc
      _ ≤ ∑ i, L.w i * tv a b (bill i) I.x := Finset.sum_le_sum fun i _ =>
        mul_le_mul_of_nonneg_left (prices i) (L.pos i)
      _ = ∑ e, (∑ i, L.w i * bill i e) * |I.x (a e) - I.x (b e)| := by
        simp only [tv, Finset.mul_sum, Finset.sum_mul, mul_assoc]
        rw [Finset.sum_comm]
      _ ≤ _ := by
        unfold tv
        rw [Finset.mul_sum]
        apply Finset.sum_le_sum
        intro e _
        rw [← mul_assoc]
        exact mul_le_mul_of_nonneg_right (rows e) (abs_nonneg _)
  have approx : tv a b w I.x ≤ 2 * tv I.a I.b I.w (I.x ∘ p) :=
    comparison a b w (p ∘ I.a) (p ∘ I.b) I.w 2 dom I.x
  apply moment hp change (trace (project I chain)).1 _ rfl
  linarith [mul_le_mul_of_nonneg_left approx hp]

end
end Route1.Quiet
