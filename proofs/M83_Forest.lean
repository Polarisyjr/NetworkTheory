import Mathlib.Tactic

namespace Route1.Forest

theorem slacks (z c : ℝ) :
    (z-c ≤ 0 ∧ -z-c ≤ 0) ↔ |z| ≤ c := by
  rw [abs_le]
  constructor <;> rintro ⟨h,g⟩ <;> constructor <;> linarith

theorem update (z s J t beta w a : ℝ) :
    (J*(z-s*t)-beta*(w+a), -J*(z-s*t)-beta*(w+a)) =
    (J*z-beta*w-s*J*t-beta*a, -J*z-beta*w+s*J*t-beta*a) := by
  ext <;> ring

theorem scaled_repair (z w J beta : ℝ) (hj : 0 < J)
    (h : |J*z| ≤ beta*w) : |z| ≤ beta*w/J := by
  rw [abs_mul, abs_of_pos hj] at h
  rw [le_div_iff₀ hj, mul_comm]
  exact h

end Route1.Forest
