import Mathlib.Tactic

namespace Route1.Closure

variable {V F E : Type} [Fintype V] [Fintype F] [Fintype E]

omit [Fintype E] in
theorem gain (g x y : V → ℝ) (cut : V → F → ℝ) (dx cap : F → ℝ) (J : ℝ)
    (basis : ∀ v, x v - y v = ∑ k, cut v k * dx k)
    (test : ∀ k, |J * ∑ v, g v * cut v k| ≤ cap k) :
    J * (∑ v, g v * x v) - J * (∑ v, g v * y v) ≤ ∑ k, cap k * |dx k| := by
  calc
    _ = ∑ v, ∑ k, J * (g v * cut v k) * dx k := by
      rw [← mul_sub, ← Finset.sum_sub_distrib, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro v _
      rw [← mul_sub, basis v, Finset.mul_sum, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro k _
      ring
    _ = ∑ k, (J * ∑ v, g v * cut v k) * dx k := by
      rw [Finset.sum_comm]
      simp only [Finset.mul_sum, Finset.sum_mul]
    _ ≤ _ := by
      apply Finset.sum_le_sum
      intro k _
      apply le_trans (le_abs_self _)
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_right (test k) (abs_nonneg _)

omit [Fintype V] in
theorem quotient (x y : V → ℝ) (cut : V → F → ℝ) (dx cap : F → ℝ)
    (a b : E → V) (w : E → ℝ) (hw : ∀ e, 0 ≤ w e)
    (basis : ∀ v, x v - y v = ∑ k, cut v k * dx k)
    (load : ∀ k, ∑ e, w e * |cut (a e) k - cut (b e) k| ≤ cap k) :
    (∑ e, w e * |y (a e) - y (b e)|) ≤
      (∑ e, w e * |x (a e) - x (b e)|) + ∑ k, cap k * |dx k| := by
  have edge (e : E) :
      w e * |y (a e) - y (b e)| ≤ w e * |x (a e) - x (b e)| +
        ∑ k, w e * |cut (a e) k - cut (b e) k| * |dx k| := by
    let z := fun k => (cut (a e) k - cut (b e) k) * dx k
    have h : x (a e) - x (b e) - (y (a e) - y (b e)) = ∑ k, z k := by
      simp only [z, sub_mul, Finset.sum_sub_distrib]
      linarith [basis (a e), basis (b e)]
    have ht := abs_sub (x (a e) - x (b e)) (∑ k, z k)
    rw [show x (a e) - x (b e) - ∑ k, z k = y (a e) - y (b e) by linarith] at ht
    have hu := ht.trans (add_le_add le_rfl (Finset.abs_sum_le_sum_abs z Finset.univ))
    have hv := mul_le_mul_of_nonneg_left hu (hw e)
    simp only [z, abs_mul, mul_add, Finset.mul_sum, ← mul_assoc] at hv
    exact hv
  apply le_trans (Finset.sum_le_sum fun e _ => edge e)
  rw [Finset.sum_add_distrib]
  apply add_le_add le_rfl
  rw [Finset.sum_comm]
  apply Finset.sum_le_sum
  intro k _
  rw [← Finset.sum_mul]
  exact mul_le_mul_of_nonneg_right (load k) (abs_nonneg _)

def prefixTotal (u : ℕ → ℝ) (d : ℕ) := ∑ i ∈ Finset.range d, u i

theorem advance (U H X : ℕ → ℝ) (d : ℕ) (A Q W : ℝ)
    (hq : 1 ≤ Q) (ha : 8*Q^2 ≤ A) (hw : 0 ≤ W)
    (hH : ∀ i, 0 ≤ H i) (hU : ∀ i, 0 ≤ U i) (hX : ∀ i, 0 ≤ X i)
    (start : X 0 ≤ 2*W)
    (drift : ∀ i < d, U i ≤ A^(i+1)*H i+W)
    (project : ∀ i < d, X (i+1) ≤ Q*(X i+U i)) :
    X d + prefixTotal U d ≤ 4*Q*A^d*(W+prefixTotal H d) := by
  have ha' : 1 ≤ A := by nlinarith
  induction d with
  | zero => simp [prefixTotal]; nlinarith
  | succ d ih =>
    specialize ih (fun i h => drift i (by omega)) (fun i h => project i (by omega))
    have h := drift d (by omega)
    have p := project d (by omega)
    have ht := one_le_pow₀ ha' (n := d)
    have hz : 0 ≤ prefixTotal H d := Finset.sum_nonneg fun i _ => hH i
    have hr : 0 ≤ prefixTotal U d := Finset.sum_nonneg fun i _ => hU i
    have hv : W ≤ A^d*(W+prefixTotal H d) := by nlinarith
    have ha2 : 4*Q+1 ≤ 2*A := by nlinarith
    have ht2 := mul_le_mul_of_nonneg_right ha2 (show 0 ≤ A^d*(W+prefixTotal H d) by linarith)
    have h3 : X d + prefixTotal U d + U d ≤
        2*A^(d+1)*(W+prefixTotal H d+H d) := by
      have : 0 ≤ A^(d+1)*H d := mul_nonneg (pow_nonneg (by linarith) _) (hH _)
      rw [pow_succ] at h this ⊢
      linarith
    have h4 := mul_le_mul_of_nonneg_left h3 (show 0 ≤ 2*Q by linarith)
    have hu : prefixTotal U (d+1) = prefixTotal U d+U d := Finset.sum_range_succ U d
    have hh : prefixTotal H (d+1) = prefixTotal H d+H d := Finset.sum_range_succ H d
    rw [hu,hh]
    linarith [mul_nonneg (sub_nonneg.mpr hq) (show 0 ≤ prefixTotal U d+U d by linarith [hU d]),
      mul_nonneg (show 0 ≤ Q by linarith) (show 0 ≤ X d+prefixTotal U d by linarith [hX d])]

theorem no_move (U H X G : ℕ → ℝ) (d : ℕ) (A Q W J : ℝ)
    (hq : 1 ≤ Q) (ha : 8*Q^2 ≤ A) (hw : 0 ≤ W)
    (hH : ∀ i, 0 ≤ H i) (hU : ∀ i, 0 ≤ U i) (hX : ∀ i, 0 ≤ X i)
    (start : X 0 ≤ 2*W)
    (drift : ∀ i < d, U i ≤ A^(i+1)*H i+W)
    (project : ∀ i < d, X (i+1) ≤ Q*(X i+U i))
    (test : ∀ i < d, J*G i-J*G (i+1) ≤ U i)
    (terminal : J*G d ≤ X d) (far : W/2 ≤ G 0)
    (hj : 2*(1+2*3^d)*(4*Q*A^d) ≤ J) :
    2*3^d*W ≤ prefixTotal H d := by
  have h := advance U H X d A Q W hq ha hw hH hU hX start drift project
  have ht : J*G 0-J*G d ≤ prefixTotal U d := by
    rw [← Finset.sum_range_sub' (fun i => J*G i) d]
    exact Finset.sum_le_sum fun i hi => test i (Finset.mem_range.mp hi)
  have hq' : 0 < Q := by linarith
  have ha' : 0 < A := by nlinarith
  have hl : 0 < 4*Q*A^d := by positivity
  have h₁ := mul_le_mul hj far (by positivity) (show 0 ≤ J from le_trans (by positivity) hj)
  apply le_of_mul_le_mul_left _ hl
  linarith

end Route1.Closure
