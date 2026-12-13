import M249_FlatLaw

namespace Route1.Used
open Classical Finset Bank Phase Accounts LocalDraw Experiment Execution
noncomputable section

def flag (b : Bool) : ℝ := if b then 1 else 0

variable {A : Type} {h k : ℕ} {B : Budget} {tie : ℝ} {x : State h}

-- A fixed finite draw may be cut short. Use full tapes and let
-- different tapes lead to the same interrupted computation.
theorem call (room : x.calls = k+1) (L : Law A) (bad : A → Bool)
    {z : ℝ} (law : StaticCalls.Item B.N z)
    (bound : Bank.expect L (fun y => flag (bad y)) ≤ z)
    (used : Fin L.n → Bool) (t : Fin L.n → Tree)
    (next : ∀ i, Valid B tie (mark x k (used i && bad (L.x i))) (t i)) :
    Valid B tie x (.draw L.w L.pos L.total t) := by
  refine Valid.call room L.w (fun i => used i && bad (L.x i)) L.pos L.total law ?_ t next
  apply le_trans _ bound
  apply sum_le_sum
  intro i _
  apply mul_le_mul_of_nonneg_left _ (L.pos i)
  change flag (used i && bad (L.x i)) ≤ flag (bad (L.x i))
  cases used i <;> cases bad (L.x i) <;> norm_num [flag]

variable {V E : Type} [Fintype E] {p δ D b u : ℝ}

def block (hp : 0 < p) (one : p ≤ 1) (E : Type) [Fintype E] : Law (E → Bool) :=
  FlatLaw.list (Coins.weight p) (Coins.nonneg hp.le one) (Coins.total E p) id

def onEvent (q : Prop) : Bool := decide q

theorem prob (hp : 0 < p) (one : p ≤ 1) (P : (E → Bool) → Prop) :
    Bank.expect (block hp one E) (fun y => flag (onEvent (P y))) = Coins.prob p P := by
  rw [block,FlatLaw.sum]
  simp [flag,onEvent,Coins.prob]

theorem edges [Fintype V] (room : x.calls = k+1)
    (G : Orders.Scheme V E D)
    (hp : 0 < p) (one : p ≤ 1) (hd : 0 < δ) (small : δ ≤ 1)
    (hh : 0 ≤ u) (need : 65536*u*b ≤ p*δ^2*D)
    (vn : Fintype.card V ≤ B.N) (bits : (B.N:ℝ) ≤ Real.exp u)
    (used : Fin (block hp one E).n → Bool)
    (t : Fin (block hp one E).n → Tree)
    (next : ∀ i, Valid B tie (mark x k (used i &&
      onEvent (¬Orders.Good G B.N p δ b ((block hp one E).x i)))) (t i)) :
    Valid B tie x (.draw _ (block hp one E).pos (block hp one E).total t) :=
  call room (block hp one E) (fun y => onEvent (¬Orders.Good G B.N p δ b y))
    (.sample G hp one hd small hh need vn bits)
    (prob hp one (fun y => ¬Orders.Good G B.N p δ b y)).le used t next

end
end Route1.Used
