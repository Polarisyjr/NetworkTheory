import Mathlib.Tactic

namespace Route1.Reserve

theorem old_width (h current excess paid : ℝ)
    (hh : h ≤ 2*current+excess) (hp : excess ≤ 2*paid) :
    h ≤ 2*(current+paid) := by linarith

theorem capacity (J d beta old current tree : ℝ)
    (hb : 0 ≤ beta) (hh : old ≤ 2*(current+tree))
    (hr : J*|d| ≤ beta/2*old) :
    J*|d| ≤ beta*(current+tree) := by
  nlinarith [mul_le_mul_of_nonneg_left hh hb]

theorem boundary (lap tree actual cross B beta : ℝ)
    (hb : 0 ≤ B) (ht : tree ≤ actual)
    (hl : 0 ≤ lap+B*tree)
    (hu : lap ≤ B*actual-beta*cross) :
    beta*cross ≤ 2*B*actual := by
  nlinarith [mul_le_mul_of_nonneg_left ht hb]

end Route1.Reserve
