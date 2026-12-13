import Mathlib.Tactic

namespace Route1.Balls

theorem survive (s p copies q t : ℕ)
    (h : q*(s*copies) ≤ p) (hc : p ≤ copies*t) (hp : 0 < copies) :
    q*s ≤ t := by
  apply Nat.le_of_mul_le_mul_left _ hp
  calc
    copies*(q*s) = q*(s*copies) := by ring
    _ ≤ copies*t := h.trans hc

-- Here x = M^i and y = q^(i+1). The new deficit is q*y.
theorem diameter (M R q x y D : ℝ) (hr : 0 ≤ R) (hq : 1 ≤ q)
    (hx : 0 ≤ x) (hm : 2*R+1+q ≤ M) (hy : y ≤ q*x) (hd : D ≤ 2*q*x-y) :
    (2*R+1)*D + 2*R*y ≤ 2*q*(x*M)-q*y := by
  have h := mul_le_mul_of_nonneg_left hd (show 0 ≤ 2*R+1 by linarith)
  have hp : 0 ≤ q := by linarith
  linarith [mul_le_mul_of_nonneg_right hm (show 0 ≤ 2*q*x by positivity),
    mul_le_mul_of_nonneg_left hy (sub_nonneg.mpr hq),
    show 0 ≤ q^2*x by positivity, show 0 ≤ q*x by positivity]

-- D 0 is the singleton diameter. D (i+1) is the diameter after scale i.
theorem all_scales (M R q : ℝ) (D : ℕ → ℝ) (hr : 0 ≤ R) (hq : 1 ≤ q)
    (hm : 2*R+1+q ≤ M) (h0 : D 0 = 0)
    (step : ∀ i, D (i+1) ≤ (2*R+1)*D i+2*R*q^(i+1)) (i : ℕ) :
    D i ≤ 2*q*M^i-q^(i+1) := by
  have hp : 0 ≤ q := by linarith
  induction i with
  | zero => simp [h0]; linarith
  | succ i ih =>
    have h : q^(i+1) ≤ q*M^i := by
      rw [pow_succ']
      exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hp (by linarith : q ≤ M) i) hp
    apply le_trans (step i)
    convert diameter M R q (M^i) (q^(i+1)) (D i) hr hq
      (pow_nonneg (by linarith) _) hm h ih using 1
    rw [pow_succ M, pow_succ' q (i+1)]

theorem excess (W p j T P s : ℝ) (hw : 0 < W)
    (h : s*T*W ≤ p*P*W) (ht : p*P ≤ j*T) (hp : 0 < T) :
    s ≤ j := by
  exact le_of_mul_le_mul_right ((le_of_mul_le_mul_right h hw).trans ht) hp

theorem round_cost (W p T P Z : ℝ) (ht : 0 < T) (h : p*T ≤ W)
    (hz : Z ≤ P*W) : W + Z/T + p ≤ W*(1+(P+1)/T) := by
  field_simp
  apply (div_le_div_iff_of_pos_right ht).mpr
  linarith

end Route1.Balls
