import Mathlib.Tactic

namespace Route1.Masked

theorem no_overshoot (eta S exact cached gap err : ℝ)
    (hs : 0 < S) (hstep : 2*S*eta ≤ cached)
    (ht : 4*err < cached) (hc : cached ≤ exact+err)
    (hb : exact ≤ S*gap+err) :
    eta < gap := by
  apply lt_of_mul_lt_mul_left _ hs.le
  linarith

theorem prefix_drop (x y theta : ℝ)
    (hx : 4*theta*x ≤ 1) (hy : 1 ≤ theta*y) :
    (2*theta)*(x-y) ≤ -1/2 := by
  linarith

theorem rectangle (x z A b : ℝ)
    (hy : z ≤ x) (ha : x ≤ A+b) (hb : z ≤ A) :
    x-b ≤ A ∧ z+b ≤ A+b ∧ z+(A-x) ≤ A := by
  constructor
  · linarith
  constructor <;> linarith

theorem transition (M X Y r2 L2 v w d : ℝ)
    (hm : 0 < M) (hd : M*d ≤ 1) (hr : r2 ≤ 3072*M*L2)
    (hw : w ≤ v+16*r2*v^2+d) (hx : X=M*v) (hy : Y=M*w)
    (hl : 0 ≤ L2) :
    Y ≤ X+65536*L2*X^2+1 := by
  subst X Y
  have h := mul_le_mul_of_nonneg_left hw hm.le
  have hc := mul_le_mul_of_nonneg_left hr (show 0 ≤ M*v^2 by positivity)
  nlinarith [show 0 ≤ L2*M^2*v^2 by positivity]

theorem final_decay (anchor cost : ℝ)
    (h : anchor ≤ 1/524288 + 19*(8/4096 + 1/16384))
    (hc : cost ≤ (16/15)*(anchor+1/1024)) :
    cost < 1/16 := by linarith

theorem no_late_success (net h residual eps : ℝ)
    (hn : net ≤ h+residual) (ha : h ≤ 1/16)
    (he : residual ≤ 5*eps) (hp : eps ≤ 1/1024) :
    (4/5)*net < 1/8 := by linarith

end Route1.Masked
