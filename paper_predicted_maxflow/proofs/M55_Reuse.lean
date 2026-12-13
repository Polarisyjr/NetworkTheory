import Mathlib.Tactic

namespace Route1.Reuse

/-- The signed residual difference is independent of the current flow. -/
theorem residual_net (g h f Q : ℝ) :
    (Q*max (g-f) 0 - Q*max (f-g) 0) - (Q*max (h-f) 0 - Q*max (f-h) 0)
      = Q*(g-h) := by
  simp only [← mul_sub]
  congr 1
  rcases le_total g f with hg | hg <;> rcases le_total h f with hh | hh <;>
    simp [max_def] <;> split_ifs <;> linarith

theorem scaled_error (Q B x alpha : ℝ) (hq : 0 ≤ Q) (hb : 4 ≤ B)
    (ha : 0 ≤ alpha) (ha' : alpha ≤ 1) (hx : |x| ≤ 1/4) :
    |Q*alpha*x| ≤ (Q*B/2)/8 := by
  rw [abs_mul, abs_mul, abs_of_nonneg hq, abs_of_nonneg ha]
  calc
    _ ≤ Q*alpha*(1/4) := mul_le_mul_of_nonneg_left hx (by positivity)
    _ ≤ _ := by nlinarith [mul_nonneg hq (sub_nonneg.mpr ha'),
      mul_nonneg hq (show 0 ≤ B-4 by linarith)]

theorem residual_template_mix {ι : Type*} [Fintype ι]
    (c y : ι → ℝ) (Q f : ℝ) (hc : ∑ i, c i = 1) :
    (∑ i, c i * (Q*(y i-f))) = Q*((∑ i, c i*y i)-f) := by
  calc
    _ = ∑ i, (Q*(c i*y i) - Q*f*c i) := Finset.sum_congr rfl fun i _ => by ring
    _ = _ := by rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hc]; ring

theorem phase_cap (F B opt : ℝ) (hg : opt - F < 2*B) :
    opt < F+8*(B/4) := by linarith

end Route1.Reuse
