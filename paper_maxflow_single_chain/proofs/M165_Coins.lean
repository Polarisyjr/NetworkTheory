import Mathlib.Tactic

namespace Route1.Coins
open Finset Real Classical
noncomputable section

def mass (p : ℝ) (x : Bool) := if x then p else 1-p
def centered (p : ℝ) (x : Bool) := (if x then 1 else 0)-p

variable {E : Type} [Fintype E] {p : ℝ}

def weight (p : ℝ) (x : E → Bool) := ∏ e, mass p (x e)

theorem nonneg (hp : 0 ≤ p) (hp' : p ≤ 1) (x : E → Bool) :
    0 ≤ weight p x := by
  apply prod_nonneg
  intro i _
  unfold mass
  split
  · exact hp
  exact sub_nonneg.mpr hp'

theorem total (E : Type) [Fintype E] (p : ℝ) :
    ∑ x : E → Bool, weight p x = 1 := by
  classical
  have h := Fintype.prod_sum (κ := fun _ : E => Bool) (fun _ => mass p)
  simp [Fintype.sum_bool,mass] at h
  simpa [weight,mass] using h.symm

theorem coin (hp : 0 ≤ p) {t : ℝ} (ht : |t| ≤ 1) :
    ∑ x, mass p x * exp (t * centered p x) ≤ exp (p*t^2) := by
  have u := (abs_le.mp (abs_exp_sub_one_sub_id_le ht)).2
  have eq : (∑ x, mass p x * exp (t * centered p x)) =
      (p*exp t + (1-p))*exp (-(t*p)) := by
    simp [Fintype.sum_bool,mass,centered,mul_sub]
    simp only [exp_sub,exp_neg,div_eq_mul_inv]
    ring
  rw [eq]
  calc
    _ ≤ exp (p*t+p*t^2)*exp (-(t*p)) := by
      apply mul_le_mul_of_nonneg_right _ (exp_pos _).le
      linarith only [mul_le_mul_of_nonneg_left u hp, add_one_le_exp (p*t+p*t^2)]
    _ = _ := by rw [← exp_add]; congr 1; ring

theorem product (hp : 0 ≤ p) (hp' : p ≤ 1) (t : E → ℝ) (small : ∀ i, |t i| ≤ 1) :
    ∑ x, weight p x * exp (∑ i, t i * centered p (x i)) ≤
      exp (p * ∑ i, (t i)^2) := by
  classical
  simp_rw [weight, exp_sum, ← prod_mul_distrib]
  rw [← Fintype.prod_sum (κ := fun _ : E => Bool)
    (fun i x => mass p x * exp (t i * centered p x)),mul_sum,exp_sum]
  apply prod_le_prod
  · intro i _
    apply sum_nonneg
    intro x _
    apply mul_nonneg _ (exp_pos _).le
    unfold mass
    split
    · exact hp
    exact sub_nonneg.mpr hp'
  exact fun i _ => coin hp (small i)

def score (p : ℝ) (a : E → ℝ) (x : E → Bool) :=
  ∑ e, a e * centered p (x e)

open Classical in
def prob (p : ℝ) (P : (E → Bool) → Prop) :=
  ∑ x, if P x then weight p x else 0

theorem tail (hp : 0 ≤ p) (hp' : p ≤ 1) (a : E → ℝ) (bound : ∀ i, |a i| ≤ 1)
    {D δ : ℝ} (hd : 0 < δ) (small : δ ≤ 1) (budget : ∑ i, (a i)^2 ≤ D) :
    prob p (fun x => p*δ*D/2 < score p a x) ≤ exp (-(p*δ^2*D/16)) := by
  let t := δ/4
  have ht : 0 < t := by unfold t; positivity
  have ht' : t ≤ 1 := by unfold t; linarith
  have m := product hp hp' (fun i => t*a i) (fun i => by
    rw [abs_mul, abs_of_pos ht]
    exact (mul_le_of_le_one_right ht.le (bound i)).trans ht')
  have h : prob p (fun x => p*δ*D/2 < score p a x) * exp (t*(p*δ*D/2)) ≤
      exp (p * ∑ i, (t*a i)^2) := by
    apply le_trans _ m
    unfold prob
    rw [sum_mul]
    apply sum_le_sum
    intro x _
    split
    · rename_i e
      apply mul_le_mul_of_nonneg_left _ (nonneg hp hp' x)
      apply exp_le_exp.mpr
      simp_rw [mul_assoc t, ← mul_sum]
      exact mul_le_mul_of_nonneg_left e.le ht.le
    rw [zero_mul]
    exact mul_nonneg (nonneg hp hp' x) (exp_pos _).le
  apply le_of_mul_le_mul_right _ (exp_pos (t*(p*δ*D/2)))
  apply h.trans
  rw [← exp_add,exp_le_exp]
  simp_rw [mul_pow,← mul_sum]
  unfold t
  linarith only [mul_le_mul_of_nonneg_left budget (show 0 ≤ p*δ^2 by positivity)]

theorem scale {δ b h C D R : ℝ} (hh : 0 ≤ h) (hc : 0 ≤ C)
    (need : 65536*h*b ≤ p*δ^2*D) (many : R ≤ 16*b*C) :
    exp (-(p*δ^2*(D*C)/16)) ≤ exp (-(256*h*R)) := by
  rw [exp_le_exp]
  linarith only [mul_le_mul_of_nonneg_right need hc,mul_le_mul_of_nonneg_left many hh]

end
end Route1.Coins
