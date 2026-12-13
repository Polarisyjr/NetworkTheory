import Mathlib.Tactic

namespace Route1.Reuse

theorem scale_stability (z old now beta : ℝ)
    (hb : 0 ≤ beta) (h1 : old ≤ 2*now)
    (h2 : |z| ≤ 2*beta*old) :
    |z| ≤ 4*beta*now := by
  nlinarith [mul_le_mul_of_nonneg_left h1 hb]

theorem no_miss (distance d amount : ℝ)
    (hd : 0 < d) (h : amount < distance/d) :
    d*amount < distance := by
  rw [lt_div_iff₀ hd] at h
  linarith

theorem residual_gap (gap d spent : ℝ)
    (hd : 0 < d) (h : gap/d ≤ spent) :
    d*(gap-spent) ≤ (d-1)*gap := by
  rw [div_le_iff₀ hd] at h
  linarith

theorem amortized_wakeup (d gap spent : ℝ)
    (hs : 0 < spent) (hg : spent < gap) (hd : 0 < d)
    (h : gap/d ≤ spent) :
    1/d ≤ Real.log gap - Real.log (gap-spent) := by
  have hp : 0 < gap := by linarith
  have hr : 0 < (gap-spent)/gap := by
    exact div_pos (by linarith) hp
  have hu := Real.log_le_sub_one_of_pos hr
  rw [Real.log_div (by linarith) hp.ne'] at hu
  have h1 : 1/d ≤ spent/gap := by
    rw [div_le_div_iff₀ hd hp]
    rw [div_le_iff₀ hd] at h
    linarith
  have h2 : (gap-spent)/gap = 1-spent/gap := by
    rw [sub_div,div_self hp.ne']
  linarith

end Route1.Reuse
