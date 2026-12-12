import Mathlib.Tactic

namespace Route1.Transfer

variable {E F : Type} [Fintype E] [Fintype F]

-- a and b test whether output edge f touches the two ends of e.
theorem two_ends (c : E → ℝ) (w : F → ℝ) (pay a b : F → E → ℝ)
    (direct : E → Prop) [DecidablePred direct]
    (nonneg : ∀ f e, 0 ≤ pay f e)
    (row : ∀ f, ∑ e, pay f e ≤ w f)
    (left : ∀ e, c e ≤ ∑ f, pay f e*a f e)
    (right : ∀ e, c e ≤ ∑ f, pay f e*b f e)
    (indicator : ∀ f e, a f e ≤ 1)
    (disjoint : ∀ e, ¬direct e → ∀ f, a f e+b f e ≤ 1) :
    2 * ∑ e, c e ≤ (∑ f, w f) + ∑ e, if direct e then c e else 0 := by
  have h (e : E) :
      2*c e ≤ (∑ f, pay f e) + (if direct e then c e else 0) := by
    by_cases hd : direct e
    · rw [if_pos hd]
      have hs : c e ≤ ∑ f, pay f e := by
        apply (left e).trans
        exact Finset.sum_le_sum fun f _ =>
          mul_le_of_le_one_right (nonneg f e) (indicator f e)
      linarith
    · rw [if_neg hd, add_zero]
      have hs := add_le_add (left e) (right e)
      rw [← Finset.sum_add_distrib] at hs
      rw [two_mul]
      apply hs.trans
      apply Finset.sum_le_sum
      intro f _
      rw [← mul_add]
      exact mul_le_of_le_one_right (nonneg f e) (disjoint e hd f)
  have hs := Finset.sum_le_sum (s := Finset.univ) fun e _ => h e
  rw [← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_comm] at hs
  exact hs.trans (add_le_add (Finset.sum_le_sum fun f _ => row f) le_rfl)

-- Collision budget and the mass of the best support of size s.
theorem overlap (H s t N M : ℝ) (hm : 0 ≤ M)
    (ht : 0 < t) (hn : 0 < N) (small : 8*s ≤ t) (few : 8*s ≤ N)
    (cs : H^2 ≤ s*(t*M^2+(t*M)^2/N)) : 2*H ≤ t*M := by
  have ha : 8*s*(t*M^2) ≤ (t*M)^2 := by
    linarith [mul_le_mul_of_nonneg_right small (show 0 ≤ t*M^2 by positivity)]
  have hb : 8*s*((t*M)^2/N) ≤ (t*M)^2 := by
    rw [← mul_div_assoc, div_le_iff₀ hn]
    linarith [mul_le_mul_of_nonneg_right few (sq_nonneg (t*M))]
  have bound : (2*H)^2 ≤ (t*M)^2 := by linarith
  nlinarith [show 0 ≤ t*M by positivity]

theorem many (t M : ℝ) (w : ℕ → ℝ) (ht : 0 ≤ t)
    (start : M ≤ w 0) (step : ∀ i, 3*t*w i ≤ 2*w (i+1)) (L : ℕ) :
    (3/2:ℝ)^L*(t^L*M) ≤ w L := by
  induction L with
  | zero => simpa using start
  | succ i ih =>
    rw [pow_succ, pow_succ t]
    linarith [mul_le_mul_of_nonneg_left ih ht, step i]

end Route1.Transfer
