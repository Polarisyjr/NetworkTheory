import M181_Probe

namespace Route1.AdaptiveRound
open Finset Probe Classical
noncomputable section
variable {V I : Type} [Fintype V] [Fintype I]

def phi (a : I → V → ℝ) := ∑ i, norm a i

-- The active rows, centered at their current mean, and the list of
-- live edge differences are fixed before the next sign vector.
-- m may depend on every bit of that vector.
structure Round (a : I → V → ℝ) (p2 : ℝ) where
  avg : (V → Bool) → ℝ
  mask : (V → Bool) → I → ℝ
  energy : (V → Bool) → ℝ
  next : (V → Bool) → ℝ
  coin : ∀ g, 0 ≤ avg g ∧ avg g ≤ 1
  part : ∀ g i, 0 ≤ mask g i ∧ mask g i ≤ 1
  test : ∀ g, p2*(avg g*∑ i, val a g i) ≤ 128*energy g
  sweep : ∀ g, (1-avg g)*(∑ i, val a g i) ≤ 4*∑ i, mask g i*val a g i
  mean : ∀ g, avg g * (∑ x, p V*energy x) ≤ 2*(phi a-next g)
  remove : ∀ g, (∑ i, mask g i*norm a i) ≤ phi a - next g

variable {a : I → V → ℝ} {p2 : ℝ}
theorem selection (f : (V → Bool) → ℝ) (hf : ∀ g, 0 ≤ f g ∧ f g ≤ 1) :
    ∑ g, p V*(f g*∑ i, val a g i) ≤
    3*((∑ g, p V*f g)*phi a)+phi a/4 := by
  have h := Moments.select (fun _ => p V) (val a) (fun g _ => f g) (norm a) 3
    (by norm_num) (fun i => sum_nonneg fun _ _ => sq_nonneg _) (fun _ => unit V)
    (fun g _ => hf g) (fourth a)
  simp_rw [← mul_sum] at h
  rw [← sum_mul] at h
  unfold phi
  rw [← mul_sum,← mul_sum]
  linarith

theorem progress (u : Round a p2) (pos : 0 < p2) (small : p2 ≤ 1)
    (large : 0 < phi a) :
    (∑ g, p V*u.next g) ≤ (1-p2/49152)*phi a := by
  let A := ∑ g, p V*(u.avg g*∑ i, val a g i)
  let B := ∑ g, p V*((1-u.avg g)*∑ i, val a g i)
  let q := ∑ g, p V*u.avg g
  let F := ∑ g, p V*u.energy g
  let D := phi a - ∑ g, p V*u.next g
  have split : A+B = phi a := by
    unfold A B
    rw [← sum_add_distrib]
    have eq (g) : p V*(u.avg g*∑ i, val a g i) + p V*((1-u.avg g)*∑ i, val a g i)
        = ∑ i, p V*val a g i := by rw [← mul_sum]; ring
    simp_rw [eq]
    rw [sum_comm]
    simp_rw [second]
    rfl
  have avg : p2*A ≤ 512*F+1026*0 := by
    have h := sum_le_sum (s := univ) (fun g _ => mul_le_mul_of_nonneg_left
      (u.test g) (unit V))
    have f : 0 ≤ F := sum_nonneg fun g _ => mul_nonneg (unit V) (by
      have k := mul_nonneg pos.le (mul_nonneg (u.coin g).1
        (show 0 ≤ ∑ i, val a g i from sum_nonneg fun _ _ => sq_nonneg _))
      linarith [u.test g])
    have t : p2*A ≤ 128*F := by
      unfold A F
      rw [mul_sum,mul_sum]
      simpa only [mul_left_comm (p V)] using h
    linarith
  have mean : q*F ≤ 2*D := by
    have h := sum_le_sum (s := univ) (fun g _ => mul_le_mul_of_nonneg_left
      (u.mean g) (unit V))
    change (∑ g, p V*(u.avg g*F)) ≤ _ at h
    simp only [← mul_assoc,← sum_mul,mul_sub,sum_sub_distrib,total] at h
    unfold q D
    simp only [← mul_sum] at h ⊢
    linarith
  have removed : (∑ g, p V*(∑ i, u.mask g i*norm a i)) ≤ D := by
    have h := sum_le_sum (s := univ) (fun g _ => mul_le_mul_of_nonneg_left
      (u.remove g) (unit V))
    simpa only [D,mul_sub,sum_sub_distrib,← sum_mul,total,one_mul] using h
  have dn : 0 ≤ D := le_trans (sum_nonneg fun g _ =>
    mul_nonneg (unit V) (sum_nonneg fun i _ => mul_nonneg (u.part g i).1
      (sum_nonneg fun _ _ => sq_nonneg _))) removed
  have cut : B ≤ 16*(48*D+phi a/64)+18*0 := by
    have h := sum_le_sum (s := univ) (fun g _ => mul_le_mul_of_nonneg_left
      (u.sweep g) (unit V))
    have w := Moments.select (fun _ => p V) (val a) u.mask (norm a) 48
      (by norm_num) (fun i => sum_nonneg fun _ _ => sq_nonneg _) (fun _ => unit V)
      u.part (fourth a)
    simp only [mul_left_comm (p V) 4,← mul_sum _ _ (4:ℝ)] at h
    dsimp only at w
    unfold B phi
    unfold phi at large
    refine h.trans ((mul_le_mul_of_nonneg_left w (by norm_num : (0:ℝ) ≤ 4)).trans ?_)
    have scalar (x y z : ℝ) (hx : x ≤ y) (hy : 0 ≤ y) (hz : 0 < z) :
        4*(48*x+3/(4*48)*z) ≤ 16*(48*y+z/64)+18*0 := by linarith only [hx,hy,hz]
    exact scalar _ _ _ removed dn large
  have h := Moments.progress p2 (phi a) 0 A B q F D pos small large
    (by simpa using (mul_pos pos large).le) split avg (selection u.avg u.coin) cut mean
  unfold D at h
  linarith

end
end Route1.AdaptiveRound
