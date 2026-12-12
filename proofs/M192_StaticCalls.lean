import M191_DiffusionRisk
import M169_Interior
import M137_Attempt

namespace Route1.StaticCalls
open Finset Classical Orders Coins Attempt Real
noncomputable section

-- One unit is charged at the start of a recursive node, or at the
-- sampling of one block. A p=1 direct block requires no charge.
inductive Item (N : ℕ) : ℝ → Prop
  | diffusion {n h : ℕ} {p2 f z : ℝ}
      (bits : (N:ℝ) ≤ exp h) (binary : N ≤ 2^h)
      (pos : 0 < p2) (small : p2 ≤ 1)
      (length : 11*(h:ℝ) ≤ n*(p2/49152)) (start : f ≤ N)
      (path : DiffusionRisk.Run p2 n f (10*h+1) z) : Item N z
  | sample {V E : Type} [Fintype V] [Fintype E] {p δ D b h : ℝ}
      (A : Scheme V E D)
      (hp : 0 < p) (one : p ≤ 1) (hd : 0 < δ) (small : δ ≤ 1)
      (hh : 0 ≤ h) (need : 65536*h*b ≤ p*δ^2*D)
      (vn : Fintype.card V ≤ N) (bits : (N:ℝ) ≤ exp h) :
      Item N (prob p (fun x => ¬Good A N p δ b x))

variable {N k : ℕ} {z : ℝ}

theorem item (big : 16 ≤ N) (h : Item N z) : z ≤ 1/(N:ℝ)^8 := by
  have q : (16:ℝ) ≤ N := by exact_mod_cast big
  apply (le_div_iff₀' (by positivity : (0:ℝ) < (N:ℝ)^8)).mpr
  cases h with
  | diffusion bits binary pos small length start path =>
    exact DiffusionRisk.node big bits binary pos small length start path
  | sample A hp one hd small hh need vn bits =>
    have bound := simultaneous A hp one hd small hh need vn (by omega) bits
    have a := Interior.budget hh bits
    rw [mul_comm]
    apply (mul_le_mul_of_nonneg_right bound (by positivity : (0:ℝ) ≤ (N:ℝ)^8)).trans
    exact (mul_le_mul_of_nonneg_left (pow_le_pow_right₀ (by linarith : (1:ℝ) ≤ N)
      (by decide : 8 ≤ (100:ℕ))) (exp_pos _).le).trans a

-- The cost on an interrupted branch may be smaller than the bad event
-- on the completed sample. Future calls can depend on the whole result.
inductive History (N : ℕ) : ℕ → ℝ → Prop
  | stop (k) : History N k 0
  | mix {k} (n : ℕ) (w z : Fin n → ℝ) (pos : ∀ i, 0 ≤ w i)
      (total : ∑ i, w i = 1) (next : ∀ i, History N k (z i)) :
      History N k (∑ i, w i*z i)
  | call {k q} (n : ℕ) (w bad z : Fin n → ℝ) (pos : ∀ i, 0 ≤ w i)
      (total : ∑ i, w i = 1) (law : Item N q) (bound : ∑ i, w i*bad i ≤ q)
      (next : ∀ i, History N k (z i)) :
      History N (k+1) (∑ i, w i*(bad i+z i))

theorem ledger (big : 16 ≤ N) (path : History N k z) :
    Ledger ((k:ℝ)/(N:ℝ)^8) z := by
  induction path with
  | stop k => exact Ledger.stop _ (by positivity)
  | mix n w z pos total _ ih =>
    have d := Ledger.draw _ 0 n w (fun _ => 0) z pos total (by simp)
      (fun i => by simpa using ih i)
    simpa using d
  | call n w bad z pos total law bound _ ih =>
    apply Ledger.draw _ (1/(N:ℝ)^8) n w bad z pos total (bound.trans (item big law))
    intro i
    rw [Nat.cast_succ,add_div,add_sub_cancel_right]
    exact ih i

end
end Route1.StaticCalls
