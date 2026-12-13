import Mathlib.Tactic

namespace Route1.Moments

variable {Ω V : Type} [Fintype Ω] [Fintype V]

-- z is the SQUARE of one centered projection. The mask can be chosen
-- after seeing every coordinate, including any rounding errors.
theorem clip (w z m : Ω → ℝ) (r a : ℝ) (ha : 0 < a) (hr : 0 ≤ r)
    (hw : ∀ i, 0 ≤ w i) (hm : ∀ i, 0 ≤ m i ∧ m i ≤ 1)
    (moment : ∑ i, w i * z i ^ 2 ≤ 3*r^2) :
    ∑ i, w i * (m i*z i) ≤ a*(∑ i, w i * (m i*r)) + (3/(4*a))*r := by
  have sq (i) : 4*a*r*(m i*z i) ≤ 4*a*r*(a*(m i*r)) + z i^2 := by
    have u := mul_nonneg (hm i).1 (sq_nonneg (z i-2*a*r))
    linarith [mul_le_mul_of_nonneg_right (hm i).2 (sq_nonneg (z i))]
  rcases hr.eq_or_lt with h|h
  · subst r
    have vanish (i) : w i * (m i*z i) = 0 := by
      have b := Finset.single_le_sum (f := fun j => w j*z j^2)
        (fun j _ => mul_nonneg (hw j) (sq_nonneg _)) (Finset.mem_univ i)
      have eq : w i*z i^2 = 0 := le_antisymm (b.trans (moment.trans (by norm_num)))
        (mul_nonneg (hw i) (sq_nonneg _))
      rcases mul_eq_zero.mp eq with e|e
      · rw [e,zero_mul]
      simp [sq_eq_zero_iff.mp e]
    simp [vanish]
  have b := Finset.sum_le_sum (s := Finset.univ)
    (fun i _ => mul_le_mul_of_nonneg_left (sq i) (hw i))
  simp only [mul_add, Finset.sum_add_distrib, mul_left_comm (w _) (4*a*r),
    mul_left_comm (w _) a, ← Finset.mul_sum] at b
  apply le_of_mul_le_mul_left _ (show 0 < 4*a*r by positivity)
  rw [mul_add, show 4*a*r*(3/(4*a)*r) = 3*r^2 by field_simp; ring]
  linarith

theorem select (w : Ω → ℝ) (z m : Ω → V → ℝ) (r : V → ℝ) (a : ℝ)
    (ha : 0 < a) (hr : ∀ j, 0 ≤ r j)
    (hw : ∀ i, 0 ≤ w i) (hm : ∀ i j, 0 ≤ m i j ∧ m i j ≤ 1)
    (moment : ∀ j, ∑ i, w i * z i j ^ 2 ≤ 3*(r j)^2) :
    ∑ i, w i * ∑ j, m i j*z i j ≤
      a*(∑ i, w i * ∑ j, m i j*r j) + (3/(4*a))*∑ j, r j := by
  have b := Finset.sum_le_sum (s := Finset.univ) (fun j _ =>
    clip w (fun i => z i j) (fun i => m i j) (r j) a ha (hr j) hw
      (fun i => hm i j) (moment j))
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
    Finset.sum_comm, Finset.sum_comm (f := fun j i => w i * (m i j*r j))] at b
  simpa only [Finset.mul_sum, mul_assoc] using b

-- p = psi^2. Edge energies are divided by the fixed regular degree.
theorem averaging (p Z E b Y F : ℝ) (hp : 0 ≤ p) (small : p ≤ 1)
    (hb : 0 ≤ b) (center : Z ≤ 2*Y+2*b)
    (test : p*Y ≤ 128*F) (error : F ≤ 2*E+4*b) :
    p*Z ≤ 512*E+1026*b := by
  linarith [mul_le_mul_of_nonneg_left center hp, mul_le_mul_of_nonneg_right small hb]

theorem removing (Z U b Y M : ℝ) (center : Z ≤ 2*Y+2*b)
    (test : Y ≤ 4*M) (error : M ≤ 2*U+2*b) :
    Z ≤ 16*U+18*b := by linarith

-- A, B are unnormalized contributions of the two branches to E[Z].
-- q is the probability of averaging, F the exact pre-draw energy / d.
-- D is the expected drop, not the realized drop conditional on success.
theorem progress (p phi b A B q F D : ℝ) (hp : 0 < p) (small : p ≤ 1)
    (hphi : 0 < phi) (budget : 8192*b ≤ p*phi)
    (split : A+B = phi) (avg : p*A ≤ 512*F+1026*b)
    (frequency : A ≤ 3*(q*phi)+phi/4)
    (cut : B ≤ 16*(48*D+phi/64)+18*b)
    (drop : q*F ≤ 2*D) :
    p*phi ≤ 49152*D := by
  rcases le_total (phi/2) A with hi|lo
  · have hq : 1 ≤ 12*q := by apply le_of_mul_le_mul_right _ hphi; linarith
    have hf : p*phi ≤ 2048*F := by
      linarith [mul_le_mul_of_nonneg_left hi hp.le, mul_pos hp hphi]
    have pos : 0 ≤ F := by linarith [mul_pos hp hphi]
    linarith [mul_le_mul_of_nonneg_right hq pos]
  linarith [mul_le_mul_of_nonneg_right small hphi.le]

end Route1.Moments
