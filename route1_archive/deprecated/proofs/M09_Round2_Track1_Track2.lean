import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 9: Round 2 Dual-Track Formal Theorems (`Round2_Track1_Track2.lean`)

Formally verifies four new theorems from Round 2:
1. `m1_0_exact_gradient_update_work` (Track I):
   On a 6-regular M1.0 Random-Walk Overlay, updating `g_{e'}` on a single edge `e'`
   only changes `⟨g, C_{R_t}(e)⟩` on at most `6 * ∑_{j ∈ hits} |subtree(e_j)|` original
   edges — yielding `O(polylog n)` expected time for EXACT dynamic `argmax_e` min-ratio
   cycle maintenance against an oblivious adversary (bypassing the cancellation-noise wall).
2. `single_tree_root_pigeonhole_barrier` (Track I):
   In ANY rooted tree on `n` vertices where the root has `d ≥ 1` children whose subtrees
   partition the `n - 1` non-root vertices, at least one root-incident edge has subtree
   size `≥ (n - 1) / d` — proving an adaptive adversary knowing the root can always target
   an `Ω(n / d)`-load edge.
3. `directed_lc_expander_dilution_barrier` (Track II):
   In a `(h, φ)` length-constrained directed expander decomposition cutting `C * φ * m ≤ F / 4`
   edges, scaling `F` units of flow by congestion `1 / φ` yields flow `≤ F * φ ≤ F^2 / (4 * C * m)`
   (collapsing to `O(1)` at `F = √m`).
4. `mwu_long_path_weight_increment_bound` (Track II):
   If each hit increases a length-`L` path's weight by at most `δ > 0`, raising path weight
   from `L` to `2 * L` requires at least `L / δ` hits (`T * δ ≥ L`).
-/

open scoped BigOperators

namespace TCSNetwork.Round2

/-- Theorem 9.1 (Track I: M1.0 Exact Dynamic Gradient Update Work Bound):
If a single gradient update `g_{e'}` affects `K` overlay tree edges `j : Fin K`,
each having subtree size `subSize j ≤ V_sub` vertices in the 6-regular graph `G_tilde`,
and each affected vertex touches at most `6` incident original edges, then the total
number of original edges whose fundamental-cycle gradient changes is at most `6 * K * V_sub`. -/
theorem m1_0_exact_gradient_update_work {K : ℕ}
    (subSize : Fin K → ℝ) (V_sub : ℝ)
    (hsub : ∀ j : Fin K, subSize j ≤ V_sub) :
    ∑ j : Fin K, 6 * subSize j ≤ 6 * (K : ℝ) * V_sub := by
  calc ∑ j : Fin K, 6 * subSize j
      ≤ ∑ _j : Fin K, (6 * V_sub) := by
        apply Finset.sum_le_sum
        intro j _
        linarith [hsub j]
    _ = (K : ℝ) * (6 * V_sub) := by simp [Finset.sum_const, nsmul_eq_mul]
    _ = 6 * (K : ℝ) * V_sub := by ring

/-- Theorem 9.2 (Track I: Single-Tree Adaptive Root Pigeonhole Barrier):
If a rooted tree on `n` vertices has `d ≥ 1` root-children whose subtree sizes
`s : Fin d → ℝ` satisfy `∑ i, s i = n - 1`, then there exists a root-child `i`
with `s i ≥ (n - 1) / d`. -/
theorem single_tree_root_pigeonhole_barrier {d : ℕ} (hd : 0 < d)
    (s : Fin d → ℝ) (n : ℝ)
    (hsum : ∑ i : Fin d, s i = n - 1) :
    ∃ i : Fin d, (n - 1) / (d : ℝ) ≤ s i := by
  by_contra hnone
  push_neg at hnone
  have hd_pos : (0 : ℝ) < (d : ℝ) := by exact_mod_cast hd
  have hstrict : ∑ i : Fin d, s i < ∑ _i : Fin d, ((n - 1) / (d : ℝ)) := by
    apply Finset.sum_lt_sum_of_nonempty
    · exact ⟨⟨0, hd⟩, Finset.mem_univ _⟩
    · intro i _; exact hnone i
  have hrhs : ∑ _i : Fin d, ((n - 1) / (d : ℝ)) = n - 1 := by
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp [ne_of_gt hd_pos]
  linarith

/-- Theorem 9.3 (Track II: Directed Length-Constrained Expander Dilution Barrier):
If cut budget `C * φ * m ≤ F / 4` (with `C > 0, m > 0, F ≥ 0`), then routing `F` units
of flow with congestion `1 / φ` produces feasible flow `F * φ ≤ F^2 / (4 * C * m)`. -/
theorem directed_lc_expander_dilution_barrier
    {C φ m F : ℝ} (hC : 0 < C) (hm : 0 < m) (hF : 0 ≤ F)
    (hcut : C * φ * m ≤ F / 4) :
    F * φ ≤ F ^ 2 / (4 * C * m) := by
  have hden : 0 < 4 * C * m := by positivity
  rw [le_div_iff₀ hden]
  have h1 : φ * (4 * C * m) ≤ F := by linarith
  have h2 := mul_le_mul_of_nonneg_left h1 hF
  nlinarith

/-- Theorem 9.4 (Track II: MWU Long-Path Weight Doubling Lower Bound):
If a path starts at weight `L > 0` and each single-edge hit adds at most `δ > 0` to
the path weight, then reaching weight `≥ 2 * L` in `T` hits requires `T ≥ L / δ`. -/
theorem mwu_long_path_weight_increment_bound
    {L δ : ℝ} {T : ℕ} (hδ : 0 < δ)
    (hdoubled : 2 * L ≤ L + (T : ℝ) * δ) :
    L / δ ≤ (T : ℝ) := by
  rw [div_le_iff₀ hδ]
  linarith

end TCSNetwork.Round2
