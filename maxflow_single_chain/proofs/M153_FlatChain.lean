import M126_Local
import M152_Flat

namespace Route1.FlatChain

open Flat

-- One record per forest layer, with every installation in chronological
-- order. e counts incoming table edits before changes of representative.
-- a bounds endpoint changes per input lifetime, including first appearance.
structure Layer (n c k L a e out work : ℕ) where
  B : ℕ
  inst : Fin c → Install n B L
  room : B ≤ n
  cost : n ≤ 4*k*B
  switches : ∑ i, (inst i).edits ≤ a*(e+n*c)
  commit : out ≤ ∑ i, (inst i).output
  charge : work ≤ (∑ i, n*(1+(inst i).f)) + ∑ i, (inst i).edits

def Q (L a : ℕ) := 2+4*(L+1)*a

theorem price {n c k L a e out work : ℕ} (h : Layer n c k L a e out work) :
    out ≤ Q L a*(e+n*c) ∧ work ≤ (k+1)*Q L a*(e+n*c) := by
  obtain ⟨x,y⟩ := layer h.inst h.cost h.room
  have out_bound := h.commit.trans (x.trans
    (Nat.add_le_add_left (Nat.mul_le_mul_left _ h.switches) _))
  have work_bound := h.charge.trans (Nat.add_le_add
    (y.trans (Nat.add_le_add_left (Nat.mul_le_mul_left _ h.switches) _)) h.switches)
  unfold Q
  constructor
  · linarith only [out_bound, Nat.zero_le e]
  · linarith only [work_bound, Nat.zero_le (k*e), Nat.zero_le e, Nat.zero_le (n*c),
      Nat.zero_le (k*(n*c)), Nat.zero_le (L*a*(e+n*c)), Nat.zero_le (a*(e+n*c))]

-- The factor k multiplies work only. It cannot feed back into the edit count.
def paid (e w : ℕ → ℕ) (k M d : ℕ) :=
  (k+1)*(M + ∑ i ∈ Finset.range d, e (i+1)) + ∑ i ∈ Finset.range d, w i

theorem scale (n c e w : ℕ → ℕ) (k L a M d : ℕ)
    (top : e 0 + Local.total n c d ≤ M)
    (data : ∀ i < d, Nonempty (Layer (n i) (c i) k L a (e i) (e (i+1)) (w i))) :
    paid e w k M d ≤ (1+2*Q L a)^d*((k+1)*M) := by
  induction d with
  | zero => simp [paid]
  | succ d ih =>
    unfold Local.total at top
    rw [Finset.sum_range_succ] at top
    specialize ih (by unfold Local.total; omega) (fun i hi => data i (by omega))
    obtain ⟨ℓ⟩ := data d (by omega)
    obtain ⟨x,y⟩ := price ℓ
    have covered : e d + n d*c d ≤ M + ∑ i ∈ Finset.range d, e (i+1) := by
      cases d with
      | zero => simp at *; omega
      | succ d => rw [Finset.sum_range_succ]; omega
    have one := Nat.mul_le_mul_left (k+1) (x.trans (Nat.mul_le_mul_left _ covered))
    have two := y.trans (Nat.mul_le_mul_left _ covered)
    have b := Nat.mul_le_mul_left (1+2*Q L a) ih
    rw [pow_succ', mul_assoc]
    unfold paid at b ⊢
    rw [Finset.sum_range_succ, Finset.sum_range_succ w]
    linarith only [b,one,two,Nat.zero_le (Q L a * ∑ i ∈ Finset.range d, w i)]

theorem windows (n c b j e w : ℕ → ℕ) (k K L a d s T : ℕ)
    (shrink : ∀ i < d, 2*(K+2)*n (i+1) ≤ n i)
    (count : ∀ i ≤ d, c i ≤ (K+1)*(b i + ∑ u ∈ Finset.range i, c u))
    (room : ∀ i ≤ d, n i ≤ 2*s*j i)
    (tickets : ∀ i ≤ d, j i*b i ≤ (1+4*i)*T)
    (top : e 0 ≤ T)
    (data : ∀ i < d+1, Nonempty (Layer (n i) (c i) k L a (e i) (e (i+1)) (w i))) :
    let M := T + 4*(K+1)*s*(d+1)*(1+4*d)*T
    paid e w k M (d+1) ≤ (1+2*Q L a)^(d+1)*((k+1)*M) :=
  scale n c e w k L a _ _ (Nat.add_le_add top
    (Local.windows n c b j K d s T shrink count room tickets)) data

end Route1.FlatChain
