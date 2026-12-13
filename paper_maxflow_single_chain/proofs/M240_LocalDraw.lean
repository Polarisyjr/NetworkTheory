import M239_Accounts

namespace Route1.LocalDraw
open Finset Accounts Bank Phase
open scoped NNReal
noncomputable section
variable {h n : ℕ} (B : Budget) (x : State h)

theorem linear (p z y : Fin n → ℝ) (pos : ∀ i, 0 ≤ p i) (total : ∑ i, p i = 1)
    {a b t : ℝ} (unit : 0 ≤ b) (avg : ∑ i, p i*z i ≤ t)
    (row : ∀ i, y i ≤ a+b*(z i-t)) :
    ∑ i, p i*y i ≤ a := by
  calc
    _ ≤ ∑ i, p i*(a+b*(z i-t)) :=
      sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (row i) (pos i)
    _ = a+b*((∑ i, p i*z i)-t) := by
      simp_rw [mul_add,mul_left_comm (p _) b]
      rw [sum_add_distrib,← sum_mul,total,one_mul,← mul_sum]
      simp_rw [mul_sub]
      rw [sum_sub_distrib,
        ← sum_mul,total,one_mul]
      ring
    _ ≤ _ := add_le_of_nonpos_right (mul_nonpos_of_nonneg_of_nonpos unit (sub_nonpos.mpr avg))

def after (q : Mode) := {x with mode := q}
def mark (k : ℕ) (bad : Bool) : State h :=
  {x with calls := k, mode := if bad then .lost else x.mode}
def charge (j : Fin h) (z : ℕ) : State h :=
  {x with hits := x.hits+z, pending := Function.update x.pending j 0}

theorem coin {w : ℝ≥0} {k c s} (atCoin : x.mode = .climb w k (c::s)) :
    (1-c.p)*score B (after x (.self w k c s)) +
      c.p*score B (after x (.climb w (k+1) s)) ≤ score B x := by
  have a := mul_le_mul_of_nonneg_left
    (Reserve.pop B.hp B.he w.property k c s) B.clock.le
  simp only [score,risk,after,reports,atCoin,value]
  convert add_le_add_left a (B.base+B.hit*reports x+B.cap*(x.events*toll B+x.calls/(B.N:ℝ)^8)) using 1 <;> unfold reports <;> ring_nf <;> ac_rfl

theorem sample {w : ℝ≥0} {k c s} (atDraw : x.mode = .self w k c s)
    (L : Law Cell) (ok : Fresh.Round B.P w s c L) :
    ∑ i, L.w i*score B (after x (.build k (L.x i::s))) ≤ score B x := by
  apply linear L.w (fun i => Reserve.fill B.P B.e k (L.x i::s)) _ L.pos L.total
    B.clock.le (Reserve.redraw B.hp k c s L ok.double ok.bound)
  intro i
  simp only [score,risk,after,reports,atDraw,value]
  exact le_of_eq (by ring)

theorem static {k} (room : x.calls = k+1) (p : Fin n → ℝ) (bad : Fin n → Bool)
    (pos : ∀ i, 0 ≤ p i) (total : ∑ i, p i = 1) {z : ℝ}
    (law : StaticCalls.Item B.N z) (error : ∑ i, p i*(if bad i then 1 else 0) ≤ z) :
    ∑ i, p i*score B (mark x k (bad i)) ≤ score B x := by
  apply linear p (fun i => if bad i then 1 else 0) _ pos total B.clock.le
    (error.trans (StaticCalls.item B.large law))
  intro i
  have v : value B.P B.e (if bad i then .lost else x.mode) ≤
      value B.P B.e x.mode+(if bad i then 1 else 0) := by
    split
    · exact le_add_of_nonneg_left (Phase.nonneg B.hp B.he x.mode)
    simp
  have u := mul_le_mul_of_nonneg_left v B.clock.le
  simp only [score,mark,reports,risk,room,Nat.cast_succ,add_div]
  linarith only [u]

theorem close {V E : Type} [Fintype E] {τ : ℝ}
    (j : Fin h) (G : Reports.Block V E n (2^j.val) h τ)
    (pos : 0 < τ) (full : x.pending j = 2^j.val) :
    ∑ i, G.p i*score B (charge x j (G.out i).length) ≤ score B x := by
  apply linear G.p (fun i => ((G.out i).length:ℝ)) _ G.pos G.total B.unit
    (Reports.average G (by positivity) pos)
  intro i
  have u := WindowBudget.consume x.free x.pending j
  rw [full] at u
  simp only [score,reports,risk,charge,← u,Nat.cast_add,Nat.cast_pow,Nat.cast_ofNat]
  exact le_of_eq (by ring)

end
end Route1.LocalDraw
