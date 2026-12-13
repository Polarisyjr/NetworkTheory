import M151_Moments
import M180_Signs

namespace Route1.Probe

open Finset Classical
noncomputable section
variable {V I : Type} [Fintype V] [Fintype I]

def p (V : Type) [Fintype V] := (Signs.count V)⁻¹

def val (a : I → V → ℝ) (g : V → Bool) (i : I) :=
  (Signs.scalar (a i) univ g)^2

def norm (a : I → V → ℝ) (i : I) := ∑ v, (a i v)^2

def quiet (a : I → V → ℝ) (g : V → Bool) : ℝ :=
  if ∑ i, val a g i ≤ 1/32 then 1 else 0

theorem total (V : Type) [Fintype V] : ∑ _ : V → Bool, p V = 1 := by
  rw [sum_const,card_univ,nsmul_eq_mul]
  exact mul_inv_cancel₀ (Signs.positive V).ne'

theorem unit (V : Type) [Fintype V] : 0 ≤ p V :=
  inv_nonneg.mpr (Signs.positive V).le

variable (a : I → V → ℝ)

omit [Fintype I] in
theorem second (i : I) : ∑ g, p V*val a g i = norm a i := by
  unfold val norm p
  rw [← mul_sum,Signs.two,← mul_assoc,inv_mul_cancel₀ (Signs.positive V).ne',one_mul]

omit [Fintype I] in
theorem fourth (i : I) : ∑ g, p V*(val a g i)^2 ≤ 3*(norm a i)^2 := by
  unfold val norm
  simp_rw [← pow_mul]
  rw [← mul_sum]
  apply (mul_le_mul_of_nonneg_left (Signs.four (a i) univ) (unit V)).trans
  unfold p
  rw [← mul_assoc,inv_mul_cancel₀ (Signs.positive V).ne',one_mul]

theorem detects (large : 1/16 < ∑ i, norm a i) :
    ∑ g, p V*quiet a g ≤ 11/12 := by
  let w := fun _ : V → Bool => p V
  let m := fun (g : V → Bool) (_ : I) => 1-quiet a g
  let Φ := ∑ i, norm a i
  have mask (g i) : 0 ≤ m g i ∧ m g i ≤ 1 := by
    unfold m quiet
    split <;> norm_num
  have nonneg (i) : 0 ≤ norm a i := sum_nonneg fun _ _ => sq_nonneg _
  have u := Moments.select w (val a) m (norm a) 3 (by norm_num) nonneg
    (fun _ => unit V) mask (fourth a)
  have all : ∑ g, p V*(∑ i, val a g i) = Φ := by
    simp_rw [mul_sum]
    rw [sum_comm]
    simp_rw [second]
  have low (g) : p V*(∑ i, val a g i) ≤
      p V*(∑ i, m g i*val a g i) + p V*(1/32) := by
    rw [← mul_add]
    apply mul_le_mul_of_nonneg_left _ (unit V)
    unfold m quiet
    split <;> simp
    linarith
  have l := sum_le_sum (s := univ) (fun g _ => low g)
  rw [all,sum_add_distrib,← sum_mul,total] at l
  have rhs (g) : w g * (∑ i, m g i*norm a i) = (p V - p V*quiet a g)*Φ := by
    unfold m w Φ
    rw [← mul_sum]
    ring
  simp_rw [rhs] at u
  rw [← sum_mul,sum_sub_distrib,total] at u
  change 1/16 < Φ at large
  change _ ≤ 3*((1-∑ g, p V*quiet a g)*Φ)+3/(4*3)*Φ at u
  unfold w at u
  apply le_of_mul_le_mul_right _ (show 0 < Φ by linarith)
  linarith

end
end Route1.Probe
