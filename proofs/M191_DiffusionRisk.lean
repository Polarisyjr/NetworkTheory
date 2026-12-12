import M190_AdaptiveRound
import M182_Checkpoints

namespace Route1.DiffusionRisk
open Classical Finset Probe AdaptiveRound Checkpoints Real
noncomputable section

-- Risk of accepting a bad block inside ONE recursive node. A safe
-- split ends this tree. The child nodes receive their own budgets.
-- Indices: remaining regular rounds, potential, next probe exponent,
-- upper estimate of false acceptance probability.
inductive Run (p2 : ℝ) : ℕ → ℝ → ℕ → ℝ → Prop
  | safe (n f j) (pos : 0 ≤ f) : Run p2 n f j 0
  | last (f j) (bad : 1/16 < f) : Run p2 0 f j 1
  | mix {n f j} (k : ℕ) (w z : Fin k → ℝ)
      (pos : ∀ i, 0 ≤ w i) (total : ∑ i, w i = 1)
      (next : ∀ i, Run p2 n f j (z i)) : Run p2 n f j (∑ i, w i*z i)
  | probe {V I : Type} [Fintype V] [Fintype I] {n j z}
      (a : I → V → ℝ) (bad : 1/16 < phi a)
      (reject : Run p2 n (phi a) (j+1) z) :
      Run p2 n (phi a) j (accept a (12*j)+z)
  | advance {V I : Type} [Fintype V] [Fintype I] {n j}
      (a : I → V → ℝ) (large : 1/16 < phi a)
      (u : Round a p2) (z : (V → Bool) → ℝ)
      (next : ∀ g, Run p2 n (u.next g) j (z g)) :
      Run p2 (n+1) (phi a) j (∑ g, p V*z g)

variable {p2 f z : ℝ} {n j : ℕ}
theorem risk (pos : 0 < p2) (small : p2 ≤ 1) (path : Run p2 n f j z) :
    z ≤ 16*(1-p2/49152)^n*f + 2*(1/2:ℝ)^j := by
  have h : 0 ≤ 1-p2/49152 := by linarith
  induction path with
  | safe n f j hf => positivity
  | last f j bad =>
    rw [pow_zero]
    linarith [show (0:ℝ) ≤ (1/2)^j by positivity]
  | mix k w z hw norm _ ih =>
    apply (sum_le_sum (s := univ) (fun i _ => mul_le_mul_of_nonneg_left (ih i) (hw i))).trans
    rw [← sum_mul,norm,one_mul]
  | @probe V I _ _ n j z a bad _ ih =>
    rw [pow_succ] at ih
    linarith [dyadic a bad j]
  | @advance V I _ _ n j a large u z _ ih =>
    have e := sum_le_sum (s := univ) (fun g _ => mul_le_mul_of_nonneg_left (ih g) (unit V))
    have step := progress u pos small (by linarith)
    let A := 16*(1-p2/49152)^n
    have aggregate : ∑ g, p V*z g ≤ A*(∑ g, p V*u.next g)+2*(1/2:ℝ)^j := by
      refine e.trans ?_
      change (∑ g, p V*(A*u.next g+2*(1/2:ℝ)^j)) ≤ _
      simp only [mul_add,sum_add_distrib,mul_left_comm (p V) A,← mul_sum _ _ A]
      rw [← sum_mul,total,one_mul]
    have b := aggregate.trans (add_le_add (mul_le_mul_of_nonneg_left step
      (show 0 ≤ A by unfold A; positivity)) le_rfl)
    unfold A at b
    rw [pow_succ]
    linarith

-- The cap has slack: eleven natural-log units suffice, seventeen are used.
theorem decay (N : ℕ) (big : 16 ≤ N) (h : ℝ) (bits : (N:ℝ) ≤ exp h)
    (small : p2 ≤ 1) (length : 11*h ≤ n*(p2/49152))
    (start : f ≤ N) :
    (N:ℝ)^9*(16*(1-p2/49152)^n*f) ≤ 1 := by
  have q : (16:ℝ) ≤ N := by exact_mod_cast big
  have y := Real.add_one_le_exp (-(p2/49152))
  have c : 0 ≤ 1-p2/49152 := by linarith
  have e : (1-p2/49152)^n ≤ exp (-(↑n*(p2/49152))) := by
    rw [← mul_neg,Real.exp_nat_mul]
    exact pow_le_pow_left₀ c (by linarith) _
  apply (mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left start (by positivity : 0 ≤ 16*(1-p2/49152)^n))
    (by positivity : (0:ℝ) ≤ (N:ℝ)^9)).trans
  calc
    _ ≤ (N:ℝ)^11*(1-p2/49152)^n := by
      linarith only [mul_le_mul_of_nonneg_right q
        (show 0 ≤ (N:ℝ)^10*(1-p2/49152)^n by positivity)]
    _ ≤ (exp h)^11*exp (-(↑n*(p2/49152))) :=
      mul_le_mul (pow_le_pow_left₀ (by positivity) bits 11) e (by positivity) (by positivity)
    _ ≤ 1 := by
      rw [← Real.exp_nat_mul,← exp_add,exp_le_one_iff]
      norm_num
      linarith

theorem node {N h : ℕ} (big : 16 ≤ N) (bits : (N:ℝ) ≤ exp h)
    (binary : N ≤ 2^h) (pos : 0 < p2) (small : p2 ≤ 1)
    (length : 11*(h:ℝ) ≤ n*(p2/49152)) (start : f ≤ N)
    (path : Run p2 n f (10*h+1) z) : (N:ℝ)^8*z ≤ 1 := by
  have l := decay N big h bits small length start
  have b := scale N h 8 0 binary (by omega)
  norm_num at b
  have tail : (N:ℝ)^8*(16*(1-p2/49152)^n*f) ≤ 1/2 := by
    have a : (16:ℝ) ≤ N := by exact_mod_cast big
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < N by linarith)
    rw [pow_succ] at l
    linarith
  have t := mul_le_mul_of_nonneg_left (risk pos small path)
    (show (0:ℝ) ≤ (N:ℝ)^8 by positivity)
  linarith

end
end Route1.DiffusionRisk
