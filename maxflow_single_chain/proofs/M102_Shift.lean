import Mathlib.Tactic

namespace Route1.Shift

theorem witness (G Z m s : ℝ) (hm : 1 ≤ m) (hg : -1 ≤ G)
    (h : 8*m ≤ G+Z) (hs : G+Z-3*m ≤ s) : (m+Z)/2 ≤ s := by linarith

theorem early (G Z m b E : ℝ) (hm : 1 ≤ m) (hb : 4 ≤ b) (hg : -1 ≤ G)
    (h : G+Z < 8*m) (he : E ≤ G+(32*b+1)*m+2*Z) : E ≤ 48*b*m := by
  nlinarith

theorem progress (r C J η Δ : ℝ) (hp : 0 < J) (hc : 0 < C) (ht : 0 < η)
    (h : C/J < r) (hs : η*C ≤ 1/(8*J)) (hl : 1/(16*J) ≤ η*C)
    (he : η*(r-C/(16*J))-η^2*C^2 ≤ Δ) :
    1/(32*J^2) ≤ Δ := by
  have m := mul_le_mul_of_nonneg_left hs (show 0 ≤ η*C by positivity)
  have hh := mul_lt_mul_of_pos_left h ht
  have l := mul_le_mul_of_nonneg_right hl (show 0 ≤ 1/(2*J) by positivity)
  have k : η*C/(2*J) ≤ Δ := by
    have u : η^2*C^2 ≤ η*C/(8*J) := by
      convert m using 1 <;> ring
    have v : η*C/J < η*r := by
      convert hh using 1
      ring
    have w : η*r-η*C/(16*J)-η^2*C^2 ≤ Δ := by
      convert he using 1
      ring
    have hw : η*C/(16*J) = η*C/J/16 := by ring
    have hu : η*C/(8*J) = η*C/J/8 := by ring
    have hk : η*C/(2*J) = η*C/J/2 := by ring
    linarith [show 0 < η*C/J by positivity]
  apply le_trans _ k
  convert l using 1 <;> ring

theorem rescale (g scale V opt value : ℝ) (hp : 0 < scale) (hv : 0 ≤ V)
    (hg : scale*(opt-value) ≤ g) (he : g+scale*V*opt < scale) :
    opt-value/(1+V) < 1 := by
  rw [sub_lt_comm, lt_div_iff₀ (by positivity : 0 < 1+V)]
  apply lt_of_mul_lt_mul_left _ hp.le
  nlinarith

end Route1.Shift
