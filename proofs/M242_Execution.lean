import M241_Experiment

namespace Route1.Execution
open Finset Phase Accounts LocalDraw Experiment Bank
open scoped NNReal
noncomputable section
variable {h : ℕ}

-- One tree carries all random choices. A deterministic action changes
-- the proof state only, and an uncharged draw can reveal other data.
inductive Valid (B : Budget) (tie : ℝ) : State h → Tree → Prop
  | stop {x o} (ok : Ended B x o tie) : Valid B tie x (.leaf o)
  | broken {x : State h} {o : Out} (lost : x.mode = .lost) (cap : o.work ≤ B.cap) :
      Valid B tie x (.leaf o)
  | mix {x n} (p : Fin n → ℝ) (pos : ∀ i, 0 ≤ p i) (all : ∑ i, p i = 1)
      (t : Fin n → Tree) (run : ∀ i, Valid B tie x (t i)) : Valid B tie x (.draw p pos all t)
  | phase {x : State h} {q u t} (move : Shift B.P B.e B.d x.mode q u)
      (room : u ≤ x.events) (run : Valid B tie {x with mode := q, events := x.events-u} t) :
      Valid B tie x t
  | coin {x : State h} {w : ℝ≥0} {k c s l r} (atCoin : x.mode = .climb w k (c::s))
      (self : Valid B tie (after x (.self w k c s)) l)
      (pass : Valid B tie (after x (.climb w (k+1) s)) r) :
      Valid B tie x (.toss c l r)
  | sample {x : State h} {w : ℝ≥0} {k c s} (atDraw : x.mode = .self w k c s)
      (L : Law Cell) (ok : Fresh.Round B.P w s c L)
      (t : Fin L.n → Tree) (run : ∀ i, Valid B tie (after x (.build k (L.x i::s))) (t i)) :
      Valid B tie x (.draw L.w L.pos L.total t)
  | call {x : State h} {k n z} (room : x.calls = k+1) (p : Fin n → ℝ) (bad : Fin n → Bool)
      (pos : ∀ i, 0 ≤ p i) (total : ∑ i, p i = 1)
      (law : StaticCalls.Item B.N z) (error : ∑ i, p i*(if bad i then 1 else 0) ≤ z)
      (t : Fin n → Tree) (run : ∀ i, Valid B tie (mark x k (bad i)) (t i)) :
      Valid B tie x (.draw p pos total t)
  | tick {x : State h} {k t} (room : x.free = k+1)
      (run : Valid B tie {x with free := k, pending := fun j => x.pending j+1} t) :
      Valid B tie x t
  | read {x : State h} {t} (run : Valid B tie {x with pending := fun _ : Fin h => 0} t) :
      Valid B tie x t
  | close {x : State h} {V E : Type} [Fintype E] {n : ℕ} {τ : ℝ}
      (j : Fin h) (G : Reports.Block V E n (2^j.val) h τ)
      (pos : 0 < τ) (full : x.pending j = 2^j.val)
      (t : Fin n → Tree) (run : ∀ i, Valid B tie (charge x j (G.out i).length) (t i)) :
      Valid B tie x (.draw G.p G.pos G.total t)

variable {B : Budget} {tie : ℝ} {x : State h} {T : Tree}

theorem coupled (pos : 0 ≤ tie) (path : Valid B tie x T) :
    avg (grade B tie) T ≤ score B x := by
  induction path with
  | stop ok => exact good ok
  | broken lost cap => exact bad lost cap pos
  | @mix x n p hp total t _ ih =>
    rw [avg]
    exact (sum_le_sum (s := univ) (fun i _ => mul_le_mul_of_nonneg_left
      (ih i) (hp i))).trans (by rw [← sum_mul,total,one_mul])
  | phase move room _ ih => exact ih.trans (shift B _ move room)
  | @coin x w k c s l r eq _ _ left right =>
    rw [avg]
    exact (add_le_add (mul_le_mul_of_nonneg_left left (sub_nonneg.mpr c.p1))
      (mul_le_mul_of_nonneg_left right c.p0)).trans (LocalDraw.coin B x eq)
  | sample eq L ok _ _ ih =>
    rw [avg]
    exact (sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (ih i) (L.pos i)).trans
      (LocalDraw.sample B _ eq L ok)
  | call room p lost hp total law error _ _ ih =>
    rw [avg]
    exact (sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (ih i) (hp i)).trans
      (LocalDraw.static B _ room p lost hp total law error)
  | tick room _ ih => exact ih.trans_eq (step B _ _ room)
  | read _ ih => exact ih.trans (Accounts.read B _)
  | close j G hp full _ _ ih =>
    rw [avg]
    exact (sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (ih i) (G.pos i)).trans
      (LocalDraw.close B _ j G hp full)

end
end Route1.Execution
