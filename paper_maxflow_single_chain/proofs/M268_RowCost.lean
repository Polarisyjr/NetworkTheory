import M267_Channel

namespace Route1.RowCost
open Classical Finset Channel Epoch TableLog FlatChain
noncomputable section
variable {n B L d c e k : ℕ} (s : Row n B L d c)

def scans := ∑ i, n*(1+builds (s i).run)
def changes := ∑ i, edits (s i).run
def work := scans s + changes s
def factor (d : ℕ) := 2+4*(2*d-1)

theorem budget (fee : inputs s ≤ e) : ∑ i : Fin c, (n + volume (s i)) ≤ e+n*c := by
  rw [sum_add_distrib,sum_const,card_univ,Fintype.card_fin,smul_eq_mul,mul_comm,add_comm]
  exact Nat.add_le_add_right fee _

theorem switch (fee : inputs s ≤ e) : changes s ≤ factor d*(e+n*c) := by
  refine (sum_le_sum fun i _ => project (s i)).trans ?_
  rw [← mul_sum]
  exact Nat.mul_le_mul_left _ (budget s fee)

theorem probes (fee : inputs s ≤ e) : ∑ i, Epoch.probes (s i) ≤ 2*(2*d-1)*(e+n*c) := by
  refine (sum_le_sum fun i _ => touch (s i)).trans ?_
  rw [← mul_sum]
  exact Nat.mul_le_mul_left _ (budget s fee)

def layer (room : B ≤ n) (size : n ≤ 4*k*B) (fee : inputs s ≤ e) :
    Layer n c k L (factor d) e (bill s) (work s) where
  B := B
  inst i := compile (s i).run n (s i).book
  room := room
  cost := size
  switches := switch s fee
  commit := le_rfl
  charge := le_rfl

-- A single inequality covering work that can be charged to examined
-- endpoints in addition to published edits and rebuild volume.
theorem cost (room : B ≤ n) (size : n ≤ 4*k*B) (fee : inputs s ≤ e) :
    bill s ≤ Q L (factor d)*(e+n*c) ∧
    work s + ∑ i, Epoch.probes (s i) ≤ ((k+1)*Q L (factor d)+2*(2*d-1))*(e+n*c) := by
  rw [add_mul]
  exact ⟨(price (layer s room size fee)).1,
    Nat.add_le_add (price (layer s room size fee)).2 (probes s fee)⟩

end
end Route1.RowCost
