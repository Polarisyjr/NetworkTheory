import Mathlib.Tactic

namespace Route1.Transport

theorem point_comparison (base low value candidate z w : ℝ)
    (hw : 0 < w)
    (hn : (base + w^2*z - value)*(candidate-value) ≤ 0) :
    ((candidate-value)/w)^2 +
        2*(z*(low-value)+((value-base)/w)^2/2) ≤
        ((candidate-base)/w)^2 + 2*z*(low-candidate) := by
  have hc : (0:ℝ)<w^2 := by positivity
  apply le_of_mul_le_mul_left _ hc
  simp only [div_pow, mul_add]
  rw [mul_div_cancel₀ _ hc.ne', mul_div_cancel₀ _ hc.ne']
  have he : w^2*(2*((value-base)^2/w^2/2)) = (value-base)^2 := by
    field_simp
    ring
  rw [he]
  nlinarith

theorem carried_point (old u t : ℝ) (hu : 0 ≤ u) (ht : 0 ≤ t)
    (h : t*u ≤ old) : old/2 ≤ old/2+(old-t*u)/2 ∧
      old/2+(old-t*u)/2 ≤ old := by
  constructor <;> nlinarith

theorem previous_residual (value center energy score signedTerm : ℝ)
    (h : (value-center)^2 + score ≤ energy+signedTerm) :
    (value-center)^2 ≤ energy+max 0 signedTerm-score := by
  linarith [le_max_right (0:ℝ) signedTerm]

theorem loss_budget (loss : ℝ) (hs : 64*loss^2 ≤ 5/4) :
    loss ≤ 1/4 := by
  nlinarith [sq_nonneg (loss-1/4)]

theorem terminal_fraction (K A err : ℝ) (hk : 0 ≤ K) (ha : K/4 ≤ A)
    (he : 40*err ≤ K) : K-7*A/10+err ≤ 7*K/8 := by linarith

end Route1.Transport
