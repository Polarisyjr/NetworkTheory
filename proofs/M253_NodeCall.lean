import M252_NodeTape

namespace Route1.NodeCall
open Finset Classical Bank NodeLaw NodeTape StaticNode Execution Experiment Accounts LocalDraw
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {D : ℤ}
variable (G : Lazy.Graph I E (D:ℝ)) (probe : Schedule I) (h : ℕ)

def law := tape G (psi h) probe (rounds h) 0 (10*h+1) [] univ

theorem item {N : ℕ} (hd : 0 < D) (big : 16 ≤ N)
    (room : Fintype.card I ≤ N) (binary : N ≤ 2^h) :
    ∃ z, StaticCalls.Item N z ∧
      Bank.expect (law G probe h) (fun y => Used.flag (fault G y)) ≤ z := by
  have pos : 0 < h := by
    by_contra! u
    rw [show h = 0 by omega,pow_zero] at binary
    omega
  obtain ⟨p,q⟩ := StaticNode.range h pos
  have bits : (N:ℝ) ≤ Real.exp h := by
    have u : (2:ℝ) ≤ Real.exp 1 := by linarith [Real.add_one_le_exp 1]
    apply le_trans (show (N:ℝ) ≤ 2^h by exact_mod_cast binary)
    simpa [← Real.exp_nat_mul] using pow_le_pow_left₀ (by norm_num) u h
  have eq : ((rounds h):ℝ)*(psi h^2/49152) = 17*h := by
    unfold rounds psi
    push_cast
    field_simp
    ring
  obtain ⟨z,le,ok⟩ := NodeBound.charge G (psi h) probe (n := rounds h) hd p
    (by nlinarith) room bits binary (by rw [eq]; linarith [Nat.cast_nonneg (α := ℝ) h])
  rw [law,exact_risk]
  exact ⟨z,ok,le⟩

theorem attach {l k : ℕ} {x : State l} {B : Budget} {tie : ℝ}
    (hd : 0 < D) (room : Fintype.card I ≤ B.N) (binary : B.N ≤ 2^h)
    (left : x.calls = k+1)
    (used : Fin (law G probe h).n → Bool)
    (t : Fin (law G probe h).n → Experiment.Tree)
    (next : ∀ i, Valid B tie (mark x k (used i && fault G ((law G probe h).x i))) (t i)) :
    Valid B tie x (.draw _ (law G probe h).pos (law G probe h).total t) := by
  obtain ⟨z,ok,avg⟩ := item G probe h hd B.large room binary
  exact Used.call left _ _ ok avg used t next

end
end Route1.NodeCall
