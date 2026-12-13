import M157_Readout

namespace Route1.Cache

open Readout

variable {x y H α : ℝ}

theorem clipped (s t cap : ℝ) : |max s cap - max t cap| ≤ |s-t| := by
  rcases le_total s cap with a|a <;> rcases le_total t cap with b|b <;>
    simp only [max_eq_left, max_eq_right, a, b] <;>
    exact abs_le.mpr (by constructor <;> linarith [le_abs_self (s-t), neg_le_abs (s-t)])

theorem short (hx : 0 < x) (hy : 0 < y) (hh : 0 < H)
    (lo : 0 ≤ α) (hi : α ≤ 1/256)
    (initial : |x-H| ≤ 5*H*α) (clock : H*|x⁻¹-y⁻¹| ≤ α) :
    |y-x| ≤ 2*(H*α) := by
  have p : x ≤ 9/8*H := by
    linarith [(abs_le.mp initial).2,mul_le_mul_of_nonneg_left hi hh.le]
  have eq : |y-x| = x*y*|x⁻¹-y⁻¹| := by
    conv_lhs => rw [show y-x = x*y*(x⁻¹-y⁻¹) by field_simp]
    rw [abs_mul, abs_of_pos (mul_pos hx hy)]
  have step : |y-x| ≤ 9/8*y*α := by
    rw [eq]
    linarith only [mul_le_mul_of_nonneg_right p (show 0 ≤ y*|x⁻¹-y⁻¹| by positivity),
      mul_le_mul_of_nonneg_left clock hy.le]
  have q : y ≤ 3/2*H := by
    linarith [le_abs_self (y-x),mul_le_mul_of_nonneg_left hi hy.le]
  linarith [mul_le_mul_of_nonneg_right q lo,mul_nonneg hh.le lo]

-- The clock is in integer potential ticks. w includes the conversion
-- from ticks to slack units, and dominates H times that conversion.
theorem from_blocks {w eps : ℝ} {p : ℕ → ℤ} {l r k : ℕ}
    (hx : 0 < x) (hy : 0 < y) (hh : 0 < H) (lo : 0 ≤ α) (hi : α ≤ 1/256)
    (initial : |x-H| ≤ 5*H*α) (hw : 0 ≤ w) (he : 0 ≤ eps)
    (z : AllSilent p w eps l r k) (lr : l ≤ r) (endtime : r ≤ 2^(k+1))
    (units : H*|x⁻¹-y⁻¹| ≤ |w*(p l:ℝ)-w*(p r:ℝ)|)
    (budget : 2*((k:ℝ)+1)*eps ≤ α) :
    |y-H| ≤ 7*H*α := by
  have step := short hx hy hh lo hi initial
    (units.trans ((interval_bound hw he z lr endtime).trans budget))
  linarith [abs_sub_le y x H]

-- X=H is the last *installed* floor. Intervening mere reads
-- never move this endpoint of the charging interval.
theorem install (hx : 0 < x) (hy : 0 < y) (hh : 0 < H)
    (lo : 0 ≤ α) (hi : α ≤ 1/256) {Y : ℝ}
    (a : H ≤ x) (b : x ≤ H+H*α) (c : Y ≤ y) (d : y ≤ Y+H*α)
    (trigger : 4*(H*α) < |Y-H|) :
    α < H*|x⁻¹-y⁻¹| := by
  by_contra! small
  have initial : |x-H| ≤ 5*H*α :=
    abs_le.mpr (by constructor <;> linarith [mul_nonneg hh.le lo])
  exact Relay.trigger _ _ _ _ _ (mul_nonneg hh.le lo) a b c d trigger
    (short hx hy hh lo hi initial small)

end Route1.Cache
