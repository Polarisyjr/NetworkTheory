import M153_FlatChain

namespace Route1.Projection
open Finset Classical Flat FlatChain
noncomputable section

variable {V E : Type}

-- Give every incoming lifetime a fresh identity. Its endpoints and
-- weight are fixed. The identity itself distinguishes parallel edges.
structure Life (V : Type) where
  u : V
  v : V
  first : ℕ
  stop : ℕ

def atTime (e : Life V) (r : ℕ → V → V) (t : ℕ) : Option (V × V) :=
  if e.first ≤ t ∧ t < e.stop ∧ r t e.u ≠ r t e.v then
    some (r t e.u, r t e.v) else none

def edit {A : Type} (x y : Option A) : ℕ :=
  if x = y then 0 else (if x = none then 0 else 1) + (if y = none then 0 else 1)

def change (r : ℕ → V → V) (v : V) (i : ℕ) : ℕ :=
  if r i v = r (i+1) v then 0 else 1

theorem still (e : Life V) (r : ℕ → V → V) (i : ℕ)
    (start : e.first ≠ i+1) (stop : e.stop ≠ i+1)
    (u : r i e.u = r (i+1) e.u) (v : r i e.v = r (i+1) e.v) :
    atTime e r i = atTime e r (i+1) := by
  unfold atTime
  simp only [u,v,show e.first ≤ i ↔ e.first ≤ i+1 by omega,
    show i < e.stop ↔ i+1 < e.stop by omega]

theorem step (e : Life V) (r : ℕ → V → V) (i : ℕ) :
    edit (atTime e r i) (atTime e r (i+1)) ≤
      (if e.first = i+1 then 1 else 0) + (if e.stop = i+1 then 1 else 0) +
        2*change r e.u i + 2*change r e.v i := by
  by_cases a : e.first = i+1
  · have z : atTime e r i = none := by simp [atTime,a]
    rw [z,if_pos a]
    unfold edit
    simp only [if_true]
    split_ifs <;> omega
  by_cases b : e.stop = i+1
  · have z : atTime e r (i+1) = none := by simp [atTime,b]
    rw [z,if_pos b]
    unfold edit
    simp only [if_true]
    split_ifs <;> omega
  have small : edit (atTime e r i) (atTime e r (i+1)) ≤ 2 := by
    unfold edit
    split_ifs <;> omega
  by_cases u : r i e.u = r (i+1) e.u
  · by_cases v : r i e.v = r (i+1) e.v
    · simp [still e r i a b u v,edit]
    simpa [change,u,v,a,b] using small
  rw [show change r e.u i = 1 by simp [change,u]]
  omega

theorem ends (k T : ℕ) :
    (∑ i ∈ range T, if k = i+1 then 1 else 0 : ℕ) ≤ 1 := by
  cases k with
  | zero => simp
  | succ k => simp; split <;> simp

def cost (e : Life V) (r : ℕ → V → V) (T : ℕ) :=
  ∑ i ∈ range T, edit (atTime e r i) (atTime e r (i+1))

theorem per_id (e : Life V) (r : ℕ → V → V) (T h : ℕ)
    (cap : ∀ v, ∑ i ∈ range T, change r v i ≤ h) :
    cost e r T ≤ 2+4*h := by
  apply (sum_le_sum (s := range T) (fun i _ => step e r i)).trans
  simp only [sum_add_distrib,← mul_sum]
  have a := cap e.u
  have b := cap e.v
  have c := ends e.first T
  have d := ends e.stop T
  omega

-- Sizes are observed at successive changes of representative, not
-- at consecutive input batches. The initial component has size < 2^d.
theorem cap_from_pairs (r : ℕ → V → V) (T d : ℕ) (v : V) (size : ℕ → ℕ)
    (start : size 0 < 2^d)
    (pos : ∀ i ≤ ∑ j ∈ range T, change r v j, 1 ≤ size i)
    (pair : ∀ i, 2*(i+1) ≤ ∑ j ∈ range T, change r v j →
      2*size (2*(i+1)) ≤ size (2*i)) :
    ∑ j ∈ range T, change r v j ≤ 2*d-1 := by
  by_contra! tooMany
  have a : 2*d ≤ ∑ j ∈ range T, change r v j := by omega
  exact (not_le_of_gt start) (Local.switches size d (pos _ a)
    (fun i hi => pair i (by omega)))

variable [Fintype E]

theorem visits (ids : E → Life V) (r : ℕ → V → V) (T h : ℕ)
    (cap : ∀ v, ∑ i ∈ range T, change r v i ≤ h) :
    (∑ i ∈ range T, ∑ j, (change r (ids j).u i + change r (ids j).v i)) ≤
       2*h*Fintype.card E := by
  rw [sum_comm,mul_comm]
  have one (j : E) : (∑ i ∈ range T, (change r (ids j).u i + change r (ids j).v i)) ≤ 2*h := by
    rw [sum_add_distrib,two_mul]
    exact Nat.add_le_add (cap _) (cap _)
  simpa only [sum_const,card_univ,smul_eq_mul] using
    sum_le_sum (s := univ) (fun j _ => one j)


theorem switches (ids : E → Life V) (r : ℕ → V → V) (T h : ℕ)
    (cap : ∀ v, ∑ i ∈ range T, change r v i ≤ h) :
    (∑ i ∈ range T, ∑ j, edit (atTime (ids j) r i) (atTime (ids j) r (i+1))) ≤
       (2+4*h)*Fintype.card E := by
  rw [sum_comm,mul_comm]
  simpa only [sum_const,card_univ,smul_eq_mul] using
    sum_le_sum (s := univ) (fun j _ => per_id (ids j) r T h cap)

def layer {n c k L h e out work B : ℕ} (inst : Fin c → Install n B L)
    (room : B ≤ n) (scan : n ≤ 4*k*B)
    (ids : E → Life V) (r : ℕ → V → V) (T : ℕ)
    (cap : ∀ v, ∑ i ∈ range T, change r v i ≤ h)
    (births : Fintype.card E ≤ e+n*c)
    (account : ∑ i, (inst i).edits ≤
      ∑ i ∈ range T, ∑ j, edit (atTime (ids j) r i) (atTime (ids j) r (i+1)))
    (commit : out ≤ ∑ i, (inst i).output)
    (charge : work ≤ (∑ i, n*(1+(inst i).f)) + ∑ i, (inst i).edits) :
    Layer n c k L (2+4*h) e out work where
  B := B
  inst := inst
  room := room
  cost := scan
  switches := account.trans ((switches ids r T h cap).trans (Nat.mul_le_mul_left _ births))
  commit := commit
  charge := charge

end
end Route1.Projection
