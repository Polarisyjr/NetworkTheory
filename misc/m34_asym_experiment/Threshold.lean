import Mathlib.Tactic

namespace M34Trial

-- One coordinate of the chord majorant on the actual quarter box.
theorem chord {z : ℝ} (l : 0 ≤ z) (h : z ≤ 1/4) :
    0 ≤ z + (4/3 : ℝ)*z^2 ∧
    z + (4/3 : ℝ)*z^2 ≤ 4*z/3 ∧ 4*z/3 ≤ 1/3 := by
  exact ⟨by positivity, by nlinarith, by linarith⟩

-- Completely arbitrary feasible flow of value H or more suffices.
theorem witness {m H x penalty : ℝ} (hm : 0 < m) (hh : 0 < H)
    (hx : H ≤ x) (hp : penalty ≤ m/3) :
    -(m*x)/(2*H) + penalty ≤ -(m/6) := by
  have h : m/2 ≤ m*x/(2*H) := by
    rw [le_div_iff₀ (by positivity : 0 < 2*H)]
    nlinarith
  rw [neg_div]
  linarith

theorem extract {m H x penalty : ℝ} (hm : 0 < m) (hh : 0 < H)
    (hp : 0 ≤ penalty) (h : -(m*x)/(2*H) + penalty ≤ -(m/12)) :
    H/6 ≤ x := by
  have h' : m/12 ≤ m*x/(2*H) := by
    rw [neg_div] at h
    linarith
  rw [le_div_iff₀ (by positivity : 0 < 2*H)] at h'
  apply le_of_mul_le_mul_left _ hm
  linarith

-- Integer rounding cannot land on a negative edge with positive score.
theorem clean {H K x leak y bad : ℝ}
    (hk : 0 ≤ K) (hh : 1 ≤ H) (hx : H/6 ≤ x) (hl : K*leak ≤ 1/64)
    (hy : y ≤ K) (hb : bad = 0 ∨ 1 ≤ bad)
    (h : x - K*leak ≤ y - K*bad) :
    bad = 0 ∧ H/8 ≤ y := by
  rcases hb with b | b
  · rw [b, mul_zero] at h
    exact ⟨b, by linarith⟩
  · nlinarith [mul_le_mul_of_nonneg_left b hk]

theorem accept {K A : ℝ} (hk : 0 < K) (ha : 3*K/4 ≤ A) :
    K/32 ≤ (A/9-K/64)/2 := by linarith

-- One conditional step of the likelihood-ratio maximal bound.
open Real
theorem logRecord {m x : ℝ} (hm : 0 < m) (hx : 0 < x) :
    log (max m x) + x / max m x ≤ log m + x / m := by
  rcases le_total x m with h | h
  · rw [max_eq_left h]
  · rw [max_eq_right h, div_self hx.ne']
    have a := log_le_sub_one_of_pos (div_pos hx hm)
    rw [log_div hx.ne' hm.ne'] at a
    linarith

theorem recordStep {ι : Type} [Fintype ι] (p x : ι → ℝ) {m r : ℝ}
    (hm : 0 < m) (hp : ∀ i, 0 ≤ p i) (hx : ∀ i, 0 < x i)
    (ht : ∑ i, p i = 1) (havg : ∑ i, p i * x i ≤ r) :
    ∑ i, p i * (log (max m (x i)) + x i / max m (x i)) ≤ log m + r/m := by
  calc
    _ ≤ ∑ i, p i * (log m + x i / m) :=
      Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (logRecord hm (hx i)) (hp i)
    _ ≤ _ := by
      simp only [mul_add, Finset.sum_add_distrib, ← Finset.sum_mul, ht, one_mul,
        ← mul_div_assoc, ← Finset.sum_div]
      exact add_le_add le_rfl (div_le_div_of_nonneg_right havg hm.le)

-- Deterministic multiplicative lower bound propagated through a splitter.
theorem split {m x y : ℝ} (hm : 0 < m) (hx : 0 < x) (hy : 0 < y) :
    y / max m y = min 1 ((x/m) * (y/x)) := by
  rw [show x/m*(y/x) = y/m by field_simp; ring]
  rcases le_total y m with h | h
  · rw [max_eq_left h, min_eq_right ((div_le_one hm).mpr h)]
  · rw [max_eq_right h, min_eq_left ((one_le_div hm).mpr h), div_self hy.ne']

end M34Trial
