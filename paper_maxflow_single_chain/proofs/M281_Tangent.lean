import Mathlib.Tactic

namespace Route1.Tangent
open Real
noncomputable section

def barrier (τ x : ℝ) := log (max x τ) + x / max x τ - 1

variable {τ s y z h J : ℝ}

theorem gain (ht : 0 < τ) (s y : ℝ) :
    (y-s)/max y τ ≤ barrier τ y - barrier τ s := by
  let u := max s τ
  let v := max y τ
  have hu : 0 < u := ht.trans_le (le_max_right _ _)
  have hv : 0 < v := ht.trans_le (le_max_right _ _)
  have hlog := log_le_sub_one_of_pos (div_pos hu hv)
  rw [log_div hu.ne' hv.ne'] at hlog
  have aux : 0 ≤ (u-s)*(1/u-1/v) := by
    by_cases k : τ ≤ s
    · simp [u,max_eq_left k]
    have le : u ≤ v := by
      unfold u v
      rw [max_eq_right (le_of_not_ge k)]
      exact le_max_right _ _
    exact mul_nonneg (sub_nonneg.mpr (le_max_left _ _)) (sub_nonneg.mpr
      (one_div_le_one_div_of_le hu le))
  change (y-s)/v ≤ log v+y/v-1-(log u+s/u-1)
  have eq : (u-s)*(1/u-1/v) = 1-u/v-s/u+s/v := by
    field_simp
    ring
  rw [eq] at aux
  rw [sub_div]
  linarith only [hlog,aux]

theorem short (ht : 0 < τ) (hj : 1 ≤ J) (hh : 0 < h)
    (near : |1/max s τ-h| ≤ h/(16*J)) (small : |z| *h ≤ 1/8) :
    1 ≤ 2*h^2*(max s τ*max (s+z) τ) := by
  have hu : 0 < max s τ := ht.trans_le (le_max_right _ _)
  have a : h/(16*J) ≤ h/16 :=
    div_le_div_of_nonneg_left hh.le (by norm_num) (by linarith)
  have b : 1/max s τ ≤ 17/16*h := by linarith [(abs_le.mp near).2]
  have c := (div_le_iff₀ hu).mp b
  have d : max s τ - |z| ≤ max (s+z) τ := by
    cases le_total s τ with
    | inl e => rw [max_eq_right e]; exact (sub_le_self _ (abs_nonneg _)).trans (le_max_right _ _)
    | inr e => rw [max_eq_left e]; exact le_trans (by linarith [neg_le_abs z]) (le_max_left _ _)
  have f : 3/4 ≤ h * max (s+z) τ := by
    linarith only [mul_le_mul_of_nonneg_left d hh.le,c,small]
  have g : 3/4 ≤ h * max s τ := by linarith only [c]
  linarith only [mul_le_mul g f (by norm_num) (by linarith)]

theorem loss (ht : 0 < τ) (s z : ℝ) :
    z*(1/max s τ)-z^2/(max s τ*max (s+z) τ) ≤ z/max (s+z) τ := by
  have hu : 0 < max s τ := ht.trans_le (le_max_right _ _)
  have hv : 0 < max (s+z) τ := ht.trans_le (le_max_right _ _)
  rw [sub_le_iff_le_add,← sub_le_iff_le_add',le_div_iff₀ (mul_pos hu hv)]
  rw [sub_mul,← mul_assoc, mul_assoc z (1 / max s τ),one_div,inv_mul_cancel₀ hu.ne',mul_one,
    mul_comm (max s τ),← mul_assoc (z / max (s+z) τ),div_mul_cancel₀ _ hv.ne']
  rcases le_total 0 z with a|a
  · have b : max (s+z) τ ≤ max s τ+z :=
      max_le (by linarith [le_max_left s τ]) (by linarith [le_max_right s τ])
    linarith only [mul_le_mul_of_nonneg_left b a]
  have b : max s τ+z ≤ max (s+z) τ := by
    rcases le_total s τ with h|h
    · rw [max_eq_right h]; linarith [le_max_right (s+z) τ]
    rw [max_eq_left h]; exact le_max_left _ _
  linarith only [mul_le_mul_of_nonpos_left b a]

theorem arc (ht : 0 < τ) (hj : 1 ≤ J) (hh : 0 < h)
    (near : |1/max s τ-h| ≤ h/(16*J)) (small : |z| *h ≤ 1/8) :
    z*h - |z| *h/(16*J) - 2*(|z| *h)^2 ≤ barrier τ (s+z) - barrier τ s := by
  have b := gain ht s (s+z)
  rw [add_sub_cancel_left] at b
  refine le_trans ?_ ((loss ht s z).trans b)
  have hu : 0 < max s τ := ht.trans_le (le_max_right _ _)
  have hv : 0 < max (s+z) τ := ht.trans_le (le_max_right _ _)
  have c : z^2/(max s τ*max (s+z) τ) ≤ 2*(|z| *h)^2 := by
    rw [div_le_iff₀ (mul_pos hu hv),mul_pow,sq_abs]
    linarith only [mul_le_mul_of_nonneg_left (short ht hj hh near small) (sq_nonneg z)]
  have d := mul_le_mul_of_nonneg_left near (abs_nonneg z)
  rw [← abs_mul,← mul_div_assoc] at d
  linarith only [c,(abs_le.mp d).1]

end
end Route1.Tangent
