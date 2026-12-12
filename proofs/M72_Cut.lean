import Mathlib.Tactic

namespace Route1.BadCut

theorem coarea_margin (m delta Z a b : ℝ)
    (hz : 0 < Z) (he : 4*m ≤ delta*Z)
    (hq : b*Z/2 ≤ m/8 + a*Z - delta*Z/2) :
    b ≤ 2*a - 15*delta/16 := by
  apply le_of_mul_le_mul_right _ hz
  linarith

theorem reverse_mass (K L a H I F R : ℝ)
    (hg : 15*K ≤ 64*L*(a-H))
    (hh : H ≤ K)
    (hc : 1024*L*(a-H+F+I) ≤ H+I+R+K) :
    238*K + 1024*L*F + (1024*L-1)*I ≤ R := by
  linarith

theorem lost_prefix (K L F H A : ℝ)
    (hl : 0 < L) (hk : 0 < K) (hf : 2*F ≤ H)
    (ha : A ≤ K-F)
    (hg : 15*K ≤ 64*L*(A-H)) : F < K/3 := by
  have : 0 < A-H := pos_of_mul_pos_right (by linarith : 0 < 64*L*(A-H))
      (by positivity)
  linarith

theorem persistent_edge (u earlier later v z : ℝ)
    (hu : 0 < u) (he : u ≤ earlier)
    (hv : 2*later ≤ v) (hb : v < 3*u/2)
    (hr : min u (earlier + earlier^2*z) ≤ later) :
    earlier*z < -1/4 := by
  have hp : 0 < earlier := by linarith
  rcases le_or_gt u (earlier + earlier^2*z) with h|h
  · rw [min_eq_left h] at hr
    linarith
  · rw [min_eq_right h.le] at hr
    apply lt_of_mul_lt_mul_left _ hp.le
    nlinarith

theorem exceptional_mass (I R X L : ℝ)
    (hl : 1 ≤ L) (hi : 0 ≤ I)
    (hr : (1024*L-1)*I ≤ R) (hx : X ≤ 2*I) :
    1023*L*X ≤ 2*R := by
  nlinarith [mul_le_mul_of_nonneg_left hx (by linarith : 0 ≤ L)]

end Route1.BadCut
