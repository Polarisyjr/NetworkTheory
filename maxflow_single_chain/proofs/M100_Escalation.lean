import Mathlib.Tactic

namespace Route1.Escalation

theorem reach (earlier p suffix x : ℝ) :
    suffix * (earlier*p*x) = (earlier*p*suffix)*x := by ring

theorem charge (p next q mean budget : ℝ)
    (hn : 0 ≤ next) (hq : 0 ≤ q) (hp : 0 ≤ p) (hp' : p ≤ 1)
    (hb : 0 ≤ budget) (h : next ≤ 2*p) (he : mean ≤ budget) :
    (1-p)*(q*next)*mean ≤ 2*(q*p)*budget := by
  calc
    _ ≤ (1-p)*(q*next)*budget := mul_le_mul_of_nonneg_left he (mul_nonneg (by linarith) (mul_nonneg hq hn))
    _ ≤ 1*(q*next)*budget := by gcongr; linarith
    _ ≤ 1*(q*(2*p))*budget := by gcongr
    _ = _ := by ring

theorem sum_bound (u : ℕ → ℝ) (c a : ℝ)
    (ha : 0 ≤ a) (h : ∀ i, u (i+1) ≤ (1+2*a)*u i+c) (i : ℕ) :
    u i ≤ (1+2*a)^i*u 0 + (∑ j ∈ Finset.range i, (1+2*a)^j)*c := by
  induction i with
  | zero => simp
  | succ i ih =>
    have hs : (1+2*a)*(∑ j ∈ Finset.range i, (1+2*a)^j)+1 =
        ∑ j ∈ Finset.range (i+1), (1+2*a)^j := by
      rw [Finset.sum_range_succ', Finset.mul_sum]
      simp [pow_succ']
    apply le_trans (h i)
    rw [← hs,pow_succ']
    nlinarith [mul_le_mul_of_nonneg_left ih (by linarith : 0 ≤ 1+2*a)]

theorem exit_bound (f y r e : ℝ) (hf : 0 ≤ f)
    (h : f+y ≤ r*f+e) (ht : 2*r*f ≤ y) :
    r*f ≤ e := by linarith

end Route1.Escalation
