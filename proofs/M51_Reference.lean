import Mathlib.Tactic

namespace Route1.Reference

def direction (z : ℤ) : ℤ := if z > 0 then 1 else if z < 0 then -1 else 0

/-- f is total usage, w is paid usage, h is the free budget.
Residual distances are integers. The three implications follow from
the free forward, paid forward and backward residual arcs. -/
theorem signed_arc (g f w h u z : ℤ)
    (hg : 0 ≤ g) (hgu : g ≤ u) (hw : 0 ≤ w) (hf : f ≤ h + w)
    (free : 0 < z → h ≤ f) (full : 1 < z → f = u)
    (back : z < -1 → f = 0) :
    (g-f)*z ≤ (g-h)*direction z + w := by
  unfold direction
  split_ifs with hz hn
  · rcases le_or_gt z 1 with he | he
    · have h1 : z = 1 := by omega
      rw [h1]
      linarith [free hz]
    · have hu : f = u := full he
      nlinarith [free hz, mul_nonneg (sub_nonneg.mpr hgu)
        (show 0 ≤ z-1 by omega)]
  · rcases lt_or_ge z (-1) with he | he
    · rw [back he]
      have hh := back he
      nlinarith [mul_nonneg hg (show 0 ≤ -1-z by omega)]
    · have h1 : z = -1 := by omega
      rw [h1]
      linarith
  · have h0 : z = 0 := by omega
    rw [h0]
    linarith

theorem paid_history (F q d D W W' : ℤ) (hF : 0 ≤ F) (hd : d ≤ D)
    (hw : W ≤ d * F) (step : W' ≤ W + D*q) :
    W' ≤ D * (F+q) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hd) hF]

/-- Sum the local certificates. The telescoping identity is a premise. -/
theorem separate {E : Type*} [Fintype E] (g f w h z : E → ℤ)
    (K F d : ℤ) (hd : 0 ≤ d) (hf : 2*F ≤ K)
    (hw : ∑ e, w e ≤ d*F)
    (balance : ∑ e, (g e-f e)*z e = d*(2*K-F))
    (edge : ∀ e, (g e-f e)*z e ≤ (g e-h e)*direction (z e) + w e) :
    d*K ≤ ∑ e, (g e-h e)*direction (z e) := by
  have hsum := Finset.sum_le_sum (s := Finset.univ) (fun e _ => edge e)
  rw [Finset.sum_add_distrib, balance] at hsum
  nlinarith [mul_nonneg hd (sub_nonneg.mpr hf)]

theorem reverse_strict (a b len : ℤ) (htight : b = a + len) (hl : 0 ≤ len) :
    a < b + 1 := by omega

theorem restored_strict (a b len : ℤ) (htight : b = a + 1) (hl : 0 ≤ len) :
    a < b + len := by omega

end Route1.Reference
