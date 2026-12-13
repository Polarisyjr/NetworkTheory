import Mathlib.Tactic

namespace Route1.Diffusion

theorem threshold (s r t Z : ℝ) (hz : 0 < Z) (hs : 0 ≤ s)
    (h : s*r*t ≤ Z*(r-s)) (ht : Z ≤ 8*r*t) : 9*s ≤ 8*r := by
  apply le_of_mul_le_mul_left _ hz
  linarith [mul_le_mul_of_nonneg_left ht hs]

theorem sweep (U Z bad low kept : ℝ)
    (hz : Z ≤ 2*U) (hb : 4*bad ≤ U) (hl : 8*low ≤ Z)
    (ha : U ≤ bad + low + kept) : U ≤ 2*kept := by linarith

theorem decrease (phi phi' E Z d L p : ℝ)
    (hd : 0 < d) (hp : 0 ≤ p)
    (hz : phi ≤ 2*Z) (he : p*d*Z ≤ 128*E)
    (ha : E ≤ 2*d*L*(phi-phi')) :
    p*phi ≤ 512*L*(phi-phi') := by
  apply le_of_mul_le_mul_left _ hd
  linarith [mul_le_mul_of_nonneg_left hz (show 0 ≤ d*p by positivity)]

theorem trim (m P b D ans n a : ℝ) (hm : 0 ≤ m)
    (hb : 0 < b) (h : 4*m+3*P ≤ 4*b*D) (hP : 0 ≤ P)
    (hd : 16*b*D ≤ n) (ha : 16*a ≤ n) (he : m = b*ans) :
    ans ≤ D ∧ 2*(P+a) ≤ n := by
  constructor
  · apply le_of_mul_le_mul_left _ hb
    linarith
  · linarith

end Route1.Diffusion
