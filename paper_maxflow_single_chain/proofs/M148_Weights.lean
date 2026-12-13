import M107_Balls
import M147_Stage

namespace Route1.Weights

open Real Bank

-- The truncated row is zero both off the tree and on exceptions.
-- The last two inequalities include the unit additive rounding error.
structure Rounds (p k : ℕ) (T A : ℝ) where
  w : ℕ → Fin p → ℝ
  z : Fin k → Fin p → ℝ
  positive : 0 < T
  count : 0 < k
  start : ∀ f, w 0 f = T
  range : ∀ i f, 0 ≤ z i f ∧ z i f ≤ T
  row : ∀ i, ∑ f, w i.val f*z i f ≤ A * ∑ f, w i.val f
  lo : ∀ i f, w i.val f + w i.val f*z i f/T ≤ w (i.val+1) f
  hi : ∀ i f, w (i.val+1) f ≤ w i.val f + w i.val f*z i f/T + 1
  long : T * log p ≤ (k : ℝ)*A

variable {p k : ℕ} {T A : ℝ} (r : Rounds p k T A)

noncomputable def total (i : ℕ) := ∑ f, r.w i f

theorem floor_weight (i : ℕ) (h : i ≤ k) (f : Fin p) : T ≤ r.w i f := by
  induction i with
  | zero => exact (r.start f).ge
  | succ i ih =>
    have prev := ih (by omega)
    exact le_trans (le_add_of_le_of_nonneg prev
      (div_nonneg (mul_nonneg (r.positive.le.trans prev) (r.range ⟨i,h⟩ f).1) r.positive.le))
      (r.lo ⟨i,h⟩ f)

theorem growth (i : Fin k) :
    total r (i.val+1) ≤ total r i.val * (1+(A+1)/T) := by
  have z := Finset.sum_le_sum (s := Finset.univ) (fun f _ => r.hi i f)
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.sum_div,
    Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one] at z
  have floor := Finset.sum_le_sum (s := Finset.univ)
    (fun f _ => floor_weight r i.val i.isLt.le f)
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at floor
  exact z.trans (Balls.round_cost _ _ _ _ _ r.positive floor (r.row i))

theorem log_lower {x y t : ℝ} (hx : 0 < x) (ht : 0 ≤ t) (cap : t ≤ 1)
    (h : x*(1+t) ≤ y) : t/2 ≤ log y - log x := by
  have help : t/2 ≤ 1-(1+t)⁻¹ := by
    rw [le_sub_comm, inv_eq_one_div, div_le_iff₀ (by positivity)]
    nlinarith
  have z := log_le_log (by positivity) h
  rw [log_mul hx.ne' (by positivity)] at z
  linarith [help.trans (one_sub_inv_le_log_of_pos (by positivity))]

theorem telescoping (f : ℕ → ℝ) (n : ℕ) :
    ∑ i : Fin n, (f (i.val+1) - f i.val) = f n - f 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Fin.sum_univ_castSucc]
    simp only [Fin.coe_castSucc, Fin.val_last, ih]
    ring

theorem column (f : Fin p) :
    ∑ i, r.z i f ≤ (4*A+2)*k := by
  have ht := r.positive
  have hp : 0 < (p : ℝ) := by exact_mod_cast (Nat.zero_le f.val).trans_lt f.isLt
  have one (i : ℕ) (hi : i ≤ k) : r.w i f ≤ total r i :=
    Finset.single_le_sum (f := r.w i) (fun g _ => ht.le.trans (floor_weight r i hi g))
      (Finset.mem_univ f)
  have pos (i : ℕ) (hi : i ≤ k) := ht.trans_le (floor_weight r i hi f)
  have pos' (i : ℕ) (hi : i ≤ k) := (pos i hi).trans_le (one i hi)
  have lower (i : Fin k) :
      r.z i f ≤ 2*T*(log (r.w (i.val+1) f) - log (r.w i.val f)) := by
    obtain ⟨hz,hc⟩ := r.range i f
    have h := log_lower (y := r.w (i.val+1) f) (pos _ i.isLt.le) (div_nonneg hz ht.le)
      ((div_le_one ht).mpr hc) (by rw [mul_add,mul_one,← mul_div_assoc]; exact r.lo i f)
    rw [div_div, div_le_iff₀ (by positivity)] at h
    linarith
  have upper (i : Fin k) :
      T*(log (total r (i.val+1)) - log (total r i.val)) ≤ A+1 := by
    have hx := pos' _ i.isLt.le
    have hy := pos' (i.val+1) i.isLt
    have h := (div_le_iff₀ hx).mpr (by rw [mul_comm]; exact growth r i :
      total r (i.val+1) ≤ (1+(A+1)/T)*total r i.val)
    have u := log_le_sub_one_of_pos (div_pos hy hx)
    rw [log_div hy.ne' hx.ne'] at u
    rw [mul_comm, ← le_div_iff₀ ht]
    linarith
  have l := Finset.sum_le_sum (s := Finset.univ) (fun i _ => lower i)
  have u := Finset.sum_le_sum (s := Finset.univ) (fun i _ => upper i)
  rw [← Finset.mul_sum, telescoping (fun i => log (r.w i f)), r.start] at l
  have ini : total r 0 = p*T := by simp [total, r.start]
  rw [← Finset.mul_sum, telescoping (fun i => log (total r i)), ini, log_mul hp.ne' ht.ne',
    Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at u
  linarith only [l,u,r.long,mul_le_mul_of_nonneg_left
    (log_le_log (pos k le_rfl) (one k le_rfl)) ht.le]

-- Conditional uniform sampling of a precomputed family. Dropping
-- additional tree edges or stopping a branch may lower the bill.
theorem rows (L : Law Cell) (family : Rounds p L.n T A)
    (uniform : ∀ i, L.w i = 1/(L.n : ℝ))
    (w : Fin p → ℝ) (pos : ∀ f, 0 ≤ w f)
    (bill : Fin L.n → Fin p → ℝ)
    (cap : ∀ i f, bill i f ≤ 2*w f*family.z i f)
    {P : ℝ} (scale : 2*(8*A+4) ≤ P) (f : Fin p) :
    (∑ i, L.w i*bill i f) ≤ P/2*w f := by
  have n : 0 < (L.n : ℝ) := by exact_mod_cast family.count
  simp_rw [uniform]
  rw [← Finset.mul_sum, one_div, inv_mul_le_iff₀ n]
  have z := Finset.sum_le_sum (s := Finset.univ) (fun i _ => cap i f)
  rw [← Finset.mul_sum] at z
  apply z.trans
  have c := pos f
  linarith only [mul_le_mul_of_nonneg_left (column family f) c,
    mul_le_mul_of_nonneg_right scale (mul_nonneg c n.le)]

end Route1.Weights
