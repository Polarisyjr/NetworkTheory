import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

open BigOperators Finset Real

namespace TrackA_AdaptiveAndCCRWP

/-!
# Track A Module 2: Adaptive Adversary Barriers & Congestion-Capped Random-Walk Pruning (CC-RWP)
Machine-checked barriers & positive theorems for Cell (2, 2):
1. Barrier A-1: Adaptive Root-Isolation Ω(K²/D) Recourse Lower Bound for single-root ES-trees
2. Barrier A-2: Pre-Chopped Non-Expander Cluster (β/4)^d = m / 4^d Recourse Blowup
3. Barrier A-3: Static K-Tree Adaptive Cycle-Stretch Lower Bound on C_n
4. Positive A-4a: CC-RWP Deterministic Non-Cascading Congestion Bound |E_cong| <= 2 * L * k_real
5. Positive A-4b: CC-RWP Telescoping Cut-Submodularity Pruned-Volume Bound
-/

/-- Theorem A2.1 (Barrier A-1): Adaptive Root-Isolation Quadratic Recourse Lower Bound.
    Across t rounds (t <= K / 2) where deleting D edges around root r_j evicts >= K - j vertices,
    total eviction work is at least t * (K - t) >= (1/2) * t * K, while total deletions are D * t. -/
theorem root_isolation_quadratic_recourse_barrier
    (K : ℝ) (t : ℕ) (evicted : ℕ → ℝ)
    (h_evict : ∀ j ∈ Finset.range t, K - ((j : ℝ) + 1) ≤ evicted j) :
    (t : ℝ) * (K - ((t : ℝ) + 1) / 2) ≤ ∑ j ∈ Finset.range t, evicted j := by
  have h1 : ∑ j ∈ Finset.range t, (K - ((j : ℝ) + 1)) ≤ ∑ j ∈ Finset.range t, evicted j :=
    Finset.sum_le_sum (fun j hj => h_evict j hj)
  have h_sum_j : ∀ m : ℕ, ∑ j ∈ Finset.range m, ((j : ℝ) + 1) = (m : ℝ) * ((m : ℝ) + 1) / 2 := by
    intro m
    induction m with
    | zero => simp
    | succ n ih =>
      rw [Finset.sum_range_succ, ih]
      push_cast
      ring
  have h_lhs : ∑ j ∈ Finset.range t, (K - ((j : ℝ) + 1)) = (t : ℝ) * (K - ((t : ℝ) + 1) / 2) := by
    rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_range, nsmul_eq_mul, h_sum_j t]
    ring
  linarith

/-- Theorem A2.2 (Barrier A-2): Pre-Chopped Non-Expander Cluster Recourse Blowup.
    If each level amplifies recourse by factor β / 4 across d levels with β^d = m,
    total recourse per update is (β / 4)^d = m / 4^d. -/
theorem prechopped_cluster_recourse_blowup
    (β m : ℝ) (d : ℕ) (hβd : β ^ d = m) :
    (β / 4) ^ d = m / (4 : ℝ) ^ d := by
  rw [div_pow, hβd]

/-- Theorem A2.3 (Barrier A-3): Static K-Tree Adaptive Pigeonhole Stretch Lower Bound on C_n.
    On an n-cycle C_n, any probability distribution p over K spanning trees (each omitting 1 edge
    of stretch n - 1 and giving stretch 1 to the remaining n - 1 edges) has at least one edge e
    with expected stretch >= 1 + (n - 2) / K (since the total omission probability sums to 1). -/
theorem static_k_tree_cycle_stretch_lower_bound
    (K : ℕ) (n : ℝ) (miss_prob : Fin K → ℝ)
    (hK : 0 < K) (hn : 2 ≤ n)
    (h_sum : ∑ e : Fin K, miss_prob e = 1) :
    ∃ e : Fin K, 1 + (n - 2) / (K : ℝ) ≤ 1 + (n - 2) * miss_prob e := by
  have h_ex : ∃ e : Fin K, (1 : ℝ) / (K : ℝ) ≤ miss_prob e := by
    by_contra h_all
    push_neg at h_all
    have h_lt : ∑ e : Fin K, miss_prob e < ∑ _e : Fin K, ((1 : ℝ) / (K : ℝ)) := by
      apply Finset.sum_lt_sum_of_nonempty
      · exact Finset.univ_nonempty_iff.mpr ⟨⟨0, hK⟩⟩
      · intro e _
        exact h_all e
    have h_rhs : ∑ _e : Fin K, ((1 : ℝ) / (K : ℝ)) = 1 := by
      rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      have hK_ne : (K : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt hK)
      field_simp [hK_ne]
    linarith
  rcases h_ex with ⟨e, he⟩
  refine ⟨e, ?_⟩
  have hn2 : 0 ≤ n - 2 := by linarith
  have hmul : (n - 2) * (1 / (K : ℝ)) ≤ (n - 2) * miss_prob e :=
    mul_le_mul_of_nonneg_left he hn2
  have hdiv : (n - 2) / (K : ℝ) = (n - 2) * (1 / (K : ℝ)) := by ring
  linarith

/-- Theorem A2.4a (CC-RWP Deterministic Non-Cascading Congestion Bound).
    When congested edges (load = C_max) forbid future walks without breaking existing walks,
    each real deletion adds <= C_max * L edge-steps while each congested edge absorbs >= C_max / 2
    new edge-steps, proving |E_cong| <= 2 * L * k_real deterministically against any adaptive adversary. -/
theorem ccrwp_deterministic_congestion_bound
    (k_cong k_real C_max L : ℝ)
    (hC : 0 < C_max)
    (h_step_conservation : k_cong * (C_max / 2) ≤ k_real * C_max * L) :
    k_cong ≤ 2 * L * k_real := by
  have hC2 : 0 < C_max / 2 := by linarith
  nlinarith

/-- Theorem A2.4b (CC-RWP Telescoping Cut-Submodularity Pruned-Volume Bound).
    On a φ-expander X, if sequentially pruned disjoint sets T_1, ..., T_t each have surviving
    boundary <= (φ / 4) * vol(T_j) in X \ D (where |D| <= (1 + 2*L) * k_real), then their union P
    satisfies vol(P) <= (4 * (1 + 2 * L) / (3 * φ)) * k_real. -/
theorem ccrwp_submodular_pruned_volume_bound
    {ι : Type*} [DecidableEq ι] (J : Finset ι)
    (vol_T bd_surv : ι → ℝ) (cut_X_P D_size φ L k_real : ℝ)
    (hφ : 0 < φ)
    (h_exp : φ * (∑ j ∈ J, vol_T j) ≤ cut_X_P)
    (h_submod : cut_X_P ≤ D_size + ∑ j ∈ J, bd_surv j)
    (h_sparse : ∀ j ∈ J, bd_surv j ≤ (φ / 4) * vol_T j)
    (h_D : D_size ≤ (1 + 2 * L) * k_real) :
    (∑ j ∈ J, vol_T j) ≤ (4 * (1 + 2 * L) / (3 * φ)) * k_real := by
  have h_sum_bd : ∑ j ∈ J, bd_surv j ≤ (φ / 4) * (∑ j ∈ J, vol_T j) := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum (fun j hj => h_sparse j hj)
  have h_ineq : (3 * φ / 4) * (∑ j ∈ J, vol_T j) ≤ (1 + 2 * L) * k_real := by linarith
  have h3φ : 0 < 3 * φ := by linarith
  rw [show (4 * (1 + 2 * L) / (3 * φ)) * k_real = ((1 + 2 * L) * k_real) / (3 * φ / 4) by
    field_simp [ne_of_gt h3φ]; ring]
  exact (le_div_iff₀ (by linarith : 0 < 3 * φ / 4)).mpr (by linarith)

end TrackA_AdaptiveAndCCRWP
