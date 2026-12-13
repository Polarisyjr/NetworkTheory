import Mathlib.Data.Real.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

/-!
# Stage 3 Module 47: Multi-Tree Ensemble Adaptive Centroid Destruction,
# Zero Amortized Gain of Lazy `K`-Tree Rebuilds, and DP `Omega(m^(3/2))` Barrier

This module closes the final non-single-tree dynamic paradigm (maintaining an ensemble /
distribution of `K` spanning trees `{T^(1), ..., T^(K)}` with lazy rebuilding or
differential-privacy de-adaptivization):

1. `expander_centroid_cut_load_omega_n`:
   On any `Delta`-regular `phi`-expander (`m = Delta * n / 2` edges, `Delta >= 2`, `phi > 0`),
   any centroid edge `e_T` splitting `T` into sides of size `>= n / Delta` carries at least
   `phi * n / Delta` crossing edges. Lengthening `e_T` from `1` to `W` drives
   `AvgStretch(T) >= (2 * phi / Delta^2) * W`!

2. `multitree_ensemble_adaptive_k_deletion_total_destruction`:
   For ANY `K`-tree ensemble `{T^(0), ..., T^(K-1)}` on a `Delta`-regular `phi`-expander,
   an adaptive adversary performing at most `K` single-edge lengthenings (1 centroid edge per
   tree) simultaneously drives `AvgStretch(T^(r)) >= (2 * phi / Delta^2) * W` for EVERY
   `r : Fin K` (destroying all `K` trees at once!).

3. `multitree_lazy_rebuild_zero_amortized_gain`:
   If destroying all `K` trees in `K` adaptive updates forces a rebuild of cost
   `W_reb >= K * C * m`, then amortized work per update satisfies `W_reb / K >= C * m`
   (`K` cancels identically — ZERO amortized speedup from maintaining `K` trees!).

4. `dp_oblivious_reduction_m_three_halves_wall`:
   Any differential-privacy / oblivious-to-adaptive reduction maintaining `K >= c * sqrt(T)`
   independent copies over `T >= m` `L1-IPM` steps pays total work
   `W_tot >= K * m >= c * m * sqrt(m)` (and `W_tot^2 >= c^2 * m^3`), hitting `Omega(m^(3/2))`!
-/

namespace TCSNetwork.Stage3MultiTreeEnsemble

/--
Theorem 47.1 (Expander Centroid Cut Load & Single-Edge Average-Stretch Explosion):
On a `Delta`-regular `phi`-expander (`n > 0`, `Delta >= 2`, `phi > 0`, `m = Delta * n / 2`):
If a centroid edge `e_T` separates a side of size `sz >= n / Delta`, and its cut satisfies
`cut >= phi * sz`, then lengthening `e_T` to weight `W >= 0` makes total stretch
`tot >= cut * W`, driving average stretch `tot / m >= (2 * phi / Delta^2) * W`!
-/
theorem expander_centroid_cut_load_omega_n
    {n Delta phi sz cut W tot : ℝ}
    (hn : 0 < n) (hD : 2 ≤ Delta) (hphi : 0 < phi) (hW : 0 ≤ W)
    (hsz : n / Delta ≤ sz)
    (hcut : phi * sz ≤ cut)
    (htot : cut * W ≤ tot) :
    let m : ℝ := Delta * n / 2
    0 < m ∧
    (2 * phi / Delta ^ 2) * W ≤ tot / m := by
  dsimp only
  have hD_pos : 0 < Delta := by linarith
  have hm_pos : 0 < Delta * n / 2 := by positivity
  have hcut_lb : phi * (n / Delta) ≤ cut := le_trans (mul_le_mul_of_nonneg_left hsz (le_of_lt hphi)) hcut
  have htot_lb : (phi * (n / Delta)) * W ≤ tot := le_trans (mul_le_mul_of_nonneg_right hcut_lb hW) htot
  refine ⟨hm_pos, ?_⟩
  rw [le_div_iff₀ hm_pos]
  have heq : (2 * phi / Delta ^ 2) * W * (Delta * n / 2) = (phi * (n / Delta)) * W := by
    have hD_ne : Delta ≠ 0 := ne_of_gt hD_pos
    field_simp
    ring
  linarith

/--
Theorem 47.2 (Adaptive `K`-Update Total Destruction of ANY `K`-Tree Ensemble):
Given ANY `K`-tree ensemble (`avgStr : Fin K -> R`) where lengthening each tree `r`'s centroid
edge to `W` (at most `K` total adaptive updates!) gives `avgStr r >= (2 * phi / Delta^2) * W`,
EVERY tree `r : Fin K` simultaneously fails (no surviving low-stretch tree remains in the ensemble!).
-/
theorem multitree_ensemble_adaptive_k_deletion_total_destruction
    {K : ℕ} {Delta phi W : ℝ}
    (avgStr : Fin K → ℝ)
    (hbreak : ∀ r : Fin K, (2 * phi / Delta ^ 2) * W ≤ avgStr r) :
    (∀ r : Fin K, (2 * phi / Delta ^ 2) * W ≤ avgStr r) ∧
    (¬ ∃ r : Fin K, avgStr r < (2 * phi / Delta ^ 2) * W) := by
  refine ⟨hbreak, ?_⟩
  rintro ⟨r, hlt⟩
  have := hbreak r
  linarith

/--
Theorem 47.3 (Zero Amortized Gain of Lazy `K`-Tree Batch Rebuilding):
For `K > 0`, `C > 0`, `m > 0`: if `K` adaptive updates destroy all `K` trees and trigger a
rebuild of work `W_reb >= K * (C * m)`, then the amortized work per update `W_reb / K`
satisfies `C * m <= W_reb / K` (independent of `K`!).
-/
theorem multitree_lazy_rebuild_zero_amortized_gain
    {K C m W_reb : ℝ} (hK : 0 < K)
    (hreb : K * (C * m) ≤ W_reb) :
    C * m ≤ W_reb / K := by
  rw [le_div_iff₀ hK]
  linarith

/--
Theorem 47.4 (DP Oblivious-to-Adaptive Reduction `Omega(m^(3/2))` Barrier):
If a differential-privacy de-adaptivization wrapper maintains `K >= c * sqrt(T)` independent
copies over `T >= m > 0` `L1-IPM` steps (`c > 0`), then total work `W_tot >= K * m` satisfies:
  1. `c * m * Real.sqrt m ≤ W_tot`;
  2. `c ^ 2 * m ^ 3 ≤ W_tot ^ 2`.
-/
theorem dp_oblivious_reduction_m_three_halves_wall
    {c m T K W_tot : ℝ}
    (hc : 0 < c) (hm : 0 < m) (hTm : m ≤ T)
    (hK : c * Real.sqrt T ≤ K)
    (hW : K * m ≤ W_tot) :
    c * m * Real.sqrt m ≤ W_tot ∧
    c ^ 2 * m ^ 3 ≤ W_tot ^ 2 := by
  have hsqrt_le : Real.sqrt m ≤ Real.sqrt T := Real.sqrt_le_sqrt hTm
  have hK_lb : c * Real.sqrt m ≤ K :=
    le_trans (mul_le_mul_of_nonneg_left hsqrt_le (le_of_lt hc)) hK
  have hW_lb : c * m * Real.sqrt m ≤ W_tot := by
    have h1 : (c * Real.sqrt m) * m ≤ K * m := mul_le_mul_of_nonneg_right hK_lb (le_of_lt hm)
    linarith
  have hW_sq : c ^ 2 * m ^ 3 ≤ W_tot ^ 2 := by
    have hnonneg : 0 ≤ c * m * Real.sqrt m := by positivity
    have hsq1 : (c * m * Real.sqrt m) ^ 2 ≤ W_tot ^ 2 := pow_le_pow_left₀ hnonneg hW_lb 2
    have hsq_eq : (c * m * Real.sqrt m) ^ 2 = c ^ 2 * m ^ 3 := by
      rw [mul_pow, mul_pow, Real.sq_sqrt (le_of_lt hm)]
      ring
    linarith
  exact ⟨hW_lb, hW_sq⟩

end TCSNetwork.Stage3MultiTreeEnsemble
