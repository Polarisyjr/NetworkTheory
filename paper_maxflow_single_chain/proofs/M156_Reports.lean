import M117_Blocks
import M137_Attempt
import M155_Marks

namespace Route1.Reports

open Marks Attempt Finset

noncomputable section

def hit (x y : ℤ) (r j : ℕ) : ℝ :=
  if (x+j)/r = (y+j)/r then 0 else 1

theorem row (x y : ℤ) (r : ℕ) (pos : 0 < r) :
    ∑ j ∈ range r, hit x y r j ≤ |(x : ℝ)-y| := by
  have upper (a b : ℤ) (h : a ≤ b) :
      ∑ j ∈ range r, hit b a r j ≤ (b : ℝ)-a := by
    let d := (b-a).toNat
    have eq : (d : ℤ) = b-a := Int.toNat_of_nonneg (by omega)
    have hr := Blocks.reports a r d pos
    rw [show a+(d : ℤ) = b by omega, eq] at hr
    have u := Int.cast_le (R := ℝ) |>.mpr hr
    push_cast at u
    exact u
  rcases le_total y x with h|h
  · exact (upper _ _ h).trans (le_abs_self _)
  have eq (j) : hit x y r j = hit y x r j := by simp [hit,eq_comm]
  simp_rw [eq]
  rw [abs_sub_comm]
  exact (upper _ _ h).trans (le_abs_self _)

-- The marginal law is enough. Different edges may see the same shift.
theorem marginal {n r : ℕ} (p : Fin n → ℝ) (j : Fin n → ℕ)
    (inside : ∀ i, j i < r)
    (fair : ∀ l < r, (∑ i, if j i = l then p i else 0)*r = 1)
    (f : ℕ → ℝ) :
    (∑ i, p i*f (j i))*r = ∑ l ∈ range r, f l := by
  calc
    _ = (∑ i, ∑ l ∈ range r, (if j i = l then p i else 0)*f l)*r := by
      simp [ite_mul,inside]
    _ = _ := by
      rw [sum_comm, sum_mul]
      apply sum_congr rfl
      intro l hl
      rw [← sum_mul, mul_right_comm, fair l (mem_range.mp hl), one_mul]

-- V is a disjoint union of one copy per nonempty queried weight class.
-- E contains only eligible real IDs. For a monochrome class, mark one
-- representative per part and use silent probes to model a skipped query.
structure Block (V E : Type) [Fintype E] (n t : ℕ) (h τ : ℝ) where
  F : V → V → Prop
  a : E → V
  b : E → V
  c : Fin n → V → ℤ
  q : List V
  reps : ∀ v, ∃ u ∈ q, Lift.Reach F u v
  out : Fin n → List E
  steps : Fin n → ℕ
  run : ∀ i, Sweep F a b (c i) Set.univ q (out i) (steps i)
  p : Fin n → ℝ
  pos : ∀ i, 0 ≤ p i
  total : ∑ i, p i = 1
  x : E → ℤ
  y : E → ℤ
  r : E → ℕ
  shift : Fin n → E → ℕ
  align : ∀ i e, c i (a e) = c i (b e) ↔
    (x e+shift i e)/r e = (y e+shift i e)/r e
  inside : ∀ i e, shift i e < r e
  fair : ∀ e l, l < r e → (∑ i, if shift i e = l then p i else 0)*r e = 1
  width : ∀ e, 0 < r e
  w : E → ℝ
  weight : ∀ e, 0 ≤ w e
  size : ∀ e, τ ≤ 4*h*w e*r e
  delta : ℕ → E → ℝ
  net : ∀ e, (x e : ℝ)-y e = ∑ l ∈ range t, delta l e
  step : ∀ l < t, ∑ e, w e*|delta l e| ≤ 32*τ

variable {V E : Type} [Fintype E] {n t : ℕ} {h τ : ℝ}
variable (B : Block V E n t h τ)

theorem count (i : Fin n) :
    ((B.out i).length : ℝ) = ∑ e, hit (B.x e) (B.y e) (B.r e) (B.shift i e) := by
  classical
  obtain ⟨nd,all,_⟩ := exact_output _ _ _ _ (B.run i) (begin_query _ _ _ _ _ _ B.reps)
  have eq : (B.out i).toFinset = univ.filter (fun e => B.c i (B.a e) ≠ B.c i (B.b e)) := by
    ext e
    simp [all]
  rw [← List.toFinset_card_of_nodup nd, eq, ← sum_boole]
  apply sum_congr rfl
  intro e _
  simp [hit,B.align]

theorem per_edge (hh : 0 ≤ h) (e : E) :
    τ * (∑ i, B.p i * hit (B.x e) (B.y e) (B.r e) (B.shift i e)) ≤
      4*h * (B.w e * |(B.x e : ℝ)-B.y e|) := by
  let f := hit (B.x e) (B.y e) (B.r e)
  have a := marginal B.p (fun i => B.shift i e) (fun i => B.inside i e) (B.fair e) f
  have b := a.le.trans (row (B.x e) (B.y e) (B.r e) (B.width e))
  have nn : 0 ≤ ∑ i, B.p i*f (B.shift i e) := by
    apply sum_nonneg
    intro i _
    apply mul_nonneg (B.pos i)
    unfold f hit
    split <;> norm_num
  have w := B.weight e
  unfold f at b nn
  linarith only [mul_le_mul_of_nonneg_right (B.size e) nn,
    mul_le_mul_of_nonneg_left b (show 0 ≤ 4*h*B.w e by positivity)]

theorem average (hh : 0 ≤ h) (ht : 0 < τ) :
    ∑ i, B.p i * (B.out i).length ≤ 128*h*t := by
  have bound := Lift.block_cost B.delta B.w B.weight (fun _ => 32*τ) t B.step
  rw [sum_const, card_range, nsmul_eq_mul] at bound
  simp_rw [← B.net] at bound
  have a := sum_le_sum (s := univ) (fun e _ => per_edge B hh e)
  rw [← mul_sum, ← mul_sum, sum_comm] at a
  simp_rw [count B, mul_sum]
  apply le_of_mul_le_mul_left _ ht
  linarith only [a,mul_le_mul_of_nonneg_left bound (show 0 ≤ 4*h by positivity)]

theorem ledger (hh : 0 ≤ h) (ht : 0 < τ) (remaining : ℝ) (later : Fin n → ℝ)
    (next : ∀ i, Ledger (remaining-128*h*t) (later i)) :
    Ledger remaining (∑ i, B.p i*((B.out i).length+later i)) :=
  Ledger.draw _ _ _ B.p (fun i => (B.out i).length) later
    B.pos B.total (average B hh ht) next

end
end Route1.Reports
