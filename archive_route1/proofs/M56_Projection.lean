import Mathlib.Tactic

namespace Route1.Projection

/-- Projection onto the box has a nonpositive outward normal
against any comparison coordinate in the box. -/
theorem clip_normal (x y u : ℝ) (hy : 0 ≤ y) (hu : y ≤ u) :
    let v := min u (max 0 x)
    (x-v)*(y-v) ≤ 0 := by
  dsimp only
  rcases le_total x 0 with h | h
  · rw [max_eq_left h, min_eq_right (by linarith : 0 ≤ u)]
    simpa using mul_nonpos_of_nonpos_of_nonneg h hy
  rw [max_eq_right h]
  rcases le_total x u with hx | hx
  · rw [min_eq_right hx]; simp
  rw [min_eq_left hx]
  exact mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hx) (sub_nonpos.mpr hu)

theorem coordinate_energy (x v y w a : ℝ) (hw : 0 < w)
    (h : (x+w*a-v)*(y-v) ≤ 0) :
    (v-x)^2/w + 2*a*(y-v) ≤ (x-y)^2/w - (v-y)^2/w := by
  field_simp
  rw [div_le_div_iff_of_pos_right hw]
  nlinarith

theorem sum_energy {ι : Type*} [Fintype ι] (old new motion cross : ι → ℝ)
    (hn : 0 ≤ ∑ i, cross i)
    (h : ∀ i, motion i + 2*cross i ≤ old i - new i) :
    (∑ i, motion i) ≤ (∑ i, old i) - ∑ i, new i := by
  have hs := Finset.sum_le_sum (s := Finset.univ) (fun i _ => h i)
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum] at hs
  linarith

/-- Rounding down the common multiplier loses at most one grid step
times the sum of the squared weighted coefficients. -/
theorem half_motion (margin grid slope moved : ℝ) 
    (hg : 0 < grid) (hs : 2*slope ≤ grid*margin)
    (he : grid*(margin-moved) ≤ slope) :
    margin/2 ≤ moved := by
  apply le_of_mul_le_mul_left _ hg
  nlinarith

theorem progress_from_row (margin moved slope E : ℝ)
    (hm : 0 ≤ margin) (hu : margin/2 ≤ moved) (hs : 0 < slope)
    (hc : moved^2 ≤ E*slope) : margin^2/(4*slope) ≤ E := by
  rw [div_le_iff₀ (by positivity : 0 < 4*slope)]
  nlinarith [sq_nonneg (moved-margin/2)]

end Route1.Projection
