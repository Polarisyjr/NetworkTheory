import Mathlib.Tactic

namespace Route1.Ranked

open Finset

-- Use the last volume *in the bin*, before any overshooting jump.
-- hit i e is 1 for a crossing and 0 otherwise. paid e can be zero
-- for an edge that never touched the last ball.
theorem area {ι E : Type} [Fintype ι] [Fintype E]
    (width cut : ι → ℝ) (hit : ι → E → ℝ) (c paid : E → ℝ) (L : ℝ)
    (cuts : ∀ i, cut i = ∑ e, hit i e*c e)
    (span : ∀ e, (∑ i, width i*hit i e)*c e ≤ 2*paid e)
    (volume : ∑ e, paid e ≤ 2*L) :
    ∑ i, width i*cut i ≤ 4*L := by
  simp_rw [cuts,mul_sum,← mul_assoc]
  rw [sum_comm]
  simp_rw [← sum_mul]
  have u := sum_le_sum (s := univ) (fun e _ => span e)
  rw [← mul_sum] at u
  linarith only [u,volume]

-- Segments of constant volume and cut in one rank bin. A nonempty
-- collection contains only positive lengths. L is the lower volume.
theorem band {ι : Type} [Fintype ι] (width cut : ι → ℝ) (L A R : ℝ)
    (hl : 0 < L) (hr : 0 < R)
    (area : ∑ i, width i*cut i ≤ 4*L)
    (pos : ∀ i, 0 < width i)
    (fail : ∀ i, 4*L*A < R*cut i) :
    A * ∑ i, width i < R := by
  rcases isEmpty_or_nonempty ι with e|e
  · simpa using hr
  have lt := sum_lt_sum_of_nonempty (s := univ) univ_nonempty
    (fun i _ => mul_lt_mul_of_pos_left (fail i) (pos i))
  simp_rw [← mul_assoc, mul_right_comm (width _) R] at lt
  rw [← sum_mul,← sum_mul,← sum_mul,← sum_mul] at lt
  apply lt_of_mul_lt_mul_left _ (show 0 ≤ 4*L by positivity)
  linarith only [lt,mul_le_mul_of_nonneg_left area hr.le]

-- Rank drops plus one in [2^j,2^(j+1)) occupy 2^j slots.
-- Unused slots are padded by zero widths.
theorem group (j : ℕ) (width : Fin (2^j) → ℝ) (A R : ℝ)
    (fail : ∀ i, (A*2^j)*width i < R) :
    A * ∑ i, width i < R := by
  have lt := sum_lt_sum_of_nonempty (s := univ) univ_nonempty (fun i _ => fail i)
  rw [← mul_sum,sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul] at lt
  push_cast at lt
  apply lt_of_mul_lt_mul_left _ (show (0:ℝ) ≤ 2^j by positivity)
  linarith only [lt]

theorem sweep (H : ℕ) (D R : ℝ) (width : (j : Fin H) → Fin (2^j.val) → ℝ)
    (positive : 0 < H)
    (span : 4*D*(∑ j, ∑ i, width j i) = R) :
    ∃ j i, (4*D*H*2^j.val)*width j i ≥ R := by
  by_contra! fail
  haveI : NeZero H := ⟨positive.ne'⟩
  have lt := sum_lt_sum_of_nonempty (s := univ) univ_nonempty
    (fun j _ => group j.val (width j) (4*D*H) R (fail j))
  rw [← mul_sum,sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul] at lt
  linarith only [lt,congrArg (fun x => x*(H:ℝ)) span]

-- v counts incidences in the parent, u counts those surviving in
-- the induced child. Child rank may be smaller than cone volume rank.
theorem drop (k r s g : ℕ) (u v : ℝ) (hu : 0 ≤ u) (hv : u ≤ v)
    (limit : g+s ≤ r+1) :
    (g:ℝ)*v + (k+(s:ℝ))*u ≤ (k+1+(r:ℝ))*v := by
  have hl : (g:ℝ)+s ≤ r+1 := by exact_mod_cast limit
  linarith [mul_le_mul_of_nonneg_left hv (show 0 ≤ (k:ℝ)+s by positivity),
    mul_le_mul_of_nonneg_right hl (hu.trans hv)]

-- Bound the central charge separately. B counts twice the edge mass.
def price (D H k r B : ℝ) := (12*k + 64*D*H*(k+r))*B

theorem recurse {ι : Type} [Fintype ι] (u v s g cost : ι → ℝ)
    (D H k r B cut : ℝ) (hd : 0 ≤ D) (hh : 0 ≤ H) (hk : 0 ≤ k)
    (mass : ∑ i, v i = B) (survive : ∀ i, u i ≤ v i)
    (budget : ∀ i, g i*v i + (k+s i)*u i ≤ (k+1+r)*v i)
    (localCost : cut ≤ 12*B + 64*D*H*∑ i, g i*v i)
    (child : ∀ i, cost i ≤ price D H k (s i) (u i)) :
    cut + ∑ i, cost i ≤ price D H (k+1) r B := by
  have bound (i) : cost i + 64*D*H*(g i*v i) ≤
      (12*k + 64*D*H*(k+1+r))*v i := by
    have c := child i
    unfold price at c
    linarith only [c, mul_le_mul_of_nonneg_left (survive i) (show 0 ≤ 12*k by positivity),
      mul_le_mul_of_nonneg_left (budget i) (show 0 ≤ 64*D*H by positivity)]
  have total := sum_le_sum (s := univ) (fun i _ => bound i)
  rw [sum_add_distrib, ← mul_sum, ← mul_sum, mass] at total
  unfold price
  linarith only [localCost,total]

theorem root (D H r p W : ℝ) :
    price D H D r (4*p*W) = (48*D + 256*D*H*(D+r))*p*W := by
  unfold price
  ring

end Route1.Ranked
