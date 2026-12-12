import Mathlib.Tactic

namespace Route1.Slack

-- Each positive tree flow is at least 1. Negative slacks use the V budget.
theorem absolute {ι : Type} (A : Finset ι) (s f : ι → ℝ) {V : ℝ}
    (v : 0 ≤ V) (pos : ∀ i ∈ A, 1 ≤ f i) (low : ∀ i ∈ A, -V ≤ s i) :
    ∑ i ∈ A, |s i| ≤ (∑ i ∈ A, f i*s i)+2*V*(∑ i ∈ A, f i) := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  have h := pos i hi
  have h' := low i hi
  have k : 0 ≤ s i + V := by linarith
  rw [abs_le]
  constructor <;> nlinarith [mul_le_mul_of_nonneg_right h k]

theorem budget {g b m l D n loss : ℝ} (hm : 0 < m) (hb : 0 < b)
    (hD : 0 < D) (last : 512*b*m ≤ l*D)
    (stage : l*g ≤ 50*b*m) (neg : 64*n ≤ D)
    (cost : loss ≤ g+n) : 8*loss ≤ D := by
  have hl : 0 < l := pos_of_mul_pos_left (lt_of_lt_of_le (by positivity) last) hD.le
  have z : 512*g ≤ 50*D := by
    apply le_of_mul_le_mul_left _ hl
    linarith
  linarith

theorem classify {c s D : ℝ} (hd : 0 < D) (jump : c = 0 ∨ D ≤ c)
    (close : 8*|s-c| ≤ D) : 2*s < D ↔ c = 0 := by
  have u := neg_le_abs (s-c)
  have v := le_abs_self (s-c)
  rcases jump with rfl|h
  · exact iff_of_true (by linarith) rfl
  · exact iff_of_false (by linarith) (by linarith)

-- Distinct integers in a half-open interval are separated by at least one.
theorem isolate {x y : ℤ} {a : ℝ} {D : ℕ}
    (low : a ≤ (x:ℝ)) (hi : (y:ℝ) < a+D) :
    y-x < D := by
  have z : (y:ℝ) - x < (D:ℝ) := by linarith
  exact_mod_cast z

end Route1.Slack
