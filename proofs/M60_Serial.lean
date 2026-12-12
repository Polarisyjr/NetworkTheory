import Mathlib.Tactic

namespace Route1.Serial

theorem hidden_after_first (q i j F : ℕ) (h : i < j) (hf : F ≤ q+i) :
    F < q+j ∧ q+i-F < q+j-F := by omega

theorem stages_required (seen : ℕ → ℕ) (hzero : seen 0 = 0)
    (hstep : ∀ i, seen (i+1) ≤ seen i+1) (k l : ℕ)
    (hfinish : k ≤ seen l) : k+1 ≤ l+1 := by
  have h : ∀ i, seen i ≤ i := by
    intro i
    induction i with
    | zero => omega
    | succ i ih => have := hstep i; omega
  exact Nat.succ_le_succ (hfinish.trans (h l))

theorem unsent (K i : ℕ) (hk : 8*(i+1) ≤ K) : K/8+i < K/2 := by omega

end Route1.Serial
