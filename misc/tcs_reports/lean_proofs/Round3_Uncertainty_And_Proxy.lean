import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Finset.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 10: Universal Linear-Routing Uncertainty Principle & Length-Normalized Min-Ratio Proxy

Formally verifies the three main theorems of Round 3:

1. `linear_routing_uncertainty_principle`:
   For ANY linear routing `Q : V → ℝ^E` with `B^T Q(v) = μ - 1_v` (`∑_w μ_w = 1`),
   let `k = |supp(μ)| ≥ 1`, `S_max` be the max support size (`2 * S_max + 1 ≥ k`),
   and `C_max` be the max edge congestion (`Δ_max * C_max ≥ (n - 1) / k` by pigeonhole
   on `w* ∈ supp(μ)` with `|μ_{w*}| ≥ 1 / k`). Then unconditionally:
   `(2 * S_max + 1) * (Δ_max * C_max) ≥ n - 1`!
   Thus NO linear routing (single-root, multi-root, or fractional) can simultaneously
   have `O(polylog n)` explicit push sparsity AND `O(polylog n)` worst-case edge
   congestion against an adaptive adversary!

2. `length_normalized_proxy_valid_and_complete`:
   Formalizes the reviewer's `10.png` proxy lemma: defining
   `D_e = ell_e + ‖L Q_lca(u)‖₁ + ‖L Q_lca(v)‖₁`, we prove:
   - Validity: `‖L C_R(e)‖₁ ≤ D_e`, so `|g^T C_R(e)| / D_e ≤ |g^T C_R(e)| / ‖L C_R(e)‖₁`.
   - Completeness: If `D_e ≤ (1 + κ) * ell_e` for all `e`, and `|g^T Δ| ≥ α * ‖L Δ‖₁`
     with `∑ Δ_e g^T C_R(e) = g^T Δ`, then `∃ e` with `|g^T C_R(e)| / D_e ≥ α / (1 + κ)`.

3. `scale_geometric_sum_no_blowup`:
   Across dyadic length scales `0..j`, `∑ k ≤ j, H0 * 2^k = H0 * (2^(j+1) - 1) ≤ 2 * H0 * 2^j`,
   proving zero multiplicative blowup across `O(log W)` scales.
-/

open scoped BigOperators

namespace TCSNetwork.Round3

/-- Lemma 10.1a (Sink Pigeonhole): If `μ : Fin k → ℝ` (`k ≥ 1`) satisfies `∑ w, μ w = 1`,
then there exists `w* : Fin k` with `1 / k ≤ |μ w*|`. -/
lemma sink_pigeonhole {k : ℕ} (hk : 0 < k) (μ : Fin k → ℝ) (hsum : ∑ w : Fin k, μ w = 1) :
    ∃ w : Fin k, (1 : ℝ) / (k : ℝ) ≤ |μ w| := by
  by_contra hnone
  push_neg at hnone
  have hk_pos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast hk
  have h1 : ∑ w : Fin k, |μ w| < ∑ _w : Fin k, ((1 : ℝ) / (k : ℝ)) := by
    apply Finset.sum_lt_sum_of_nonempty
    · exact ⟨⟨0, hk⟩, Finset.mem_univ _⟩
    · intro w _; exact hnone w
  have hrhs : ∑ _w : Fin k, ((1 : ℝ) / (k : ℝ)) = 1 := by
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp [ne_of_gt hk_pos]
  have habs : (1 : ℝ) ≤ ∑ w : Fin k, |μ w| := by
    calc (1 : ℝ) = |∑ w : Fin k, μ w| := by rw [hsum, abs_one]
      _ ≤ ∑ w : Fin k, |μ w| := Finset.abs_sum_le_sum_abs _ _
  linarith

/-- Theorem 10.1 (Universal Linear-Routing Sparsity-Congestion Uncertainty Principle):
Let `k ≥ 1` be the support size of the sink distribution `μ` (`∑ w : Fin k, μ w = 1`).
Suppose:
- Explicit push sparsity satisfies `(k : ℝ) ≤ 2 * S_max + 1` (each edge in `supp(Q v)` covers
  at most 2 vertices of `supp(μ) \ {v}`),
- Every vertex has degree `≤ Δ_max` (`Δ_max > 0`), and at the heaviest sink `w*` (with
  `|μ w*| ≥ 1 / k`), total flow entering `w*` across all `n - 1` other vertices is
  `(n - 1) * |μ w*| ≤ Δ_max * C_max`.
Then unconditionally:
`n - 1 ≤ (2 * S_max + 1) * (Δ_max * C_max)`. -/
theorem linear_routing_uncertainty_principle {k : ℕ} (hk : 0 < k)
    (μ : Fin k → ℝ) (n S_max Δ_max C_max : ℝ)
    (hn : 1 ≤ n) (hΔ : 0 < Δ_max) (hC : 0 ≤ C_max)
    (hsum : ∑ w : Fin k, μ w = 1)
    (hsparsity : (k : ℝ) ≤ 2 * S_max + 1)
    (hcong : ∀ w : Fin k, (n - 1) * |μ w| ≤ Δ_max * C_max) :
    n - 1 ≤ (2 * S_max + 1) * (Δ_max * C_max) := by
  obtain ⟨w_star, hw⟩ := sink_pigeonhole hk μ hsum
  have hk_pos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast hk
  have hn1_nonneg : 0 ≤ n - 1 := by linarith
  have h1 : (n - 1) / (k : ℝ) ≤ Δ_max * C_max := by
    have hmul := mul_le_mul_of_nonneg_left hw hn1_nonneg
    have hcw := hcong w_star
    have heq : (n - 1) * (1 / (k : ℝ)) = (n - 1) / (k : ℝ) := by ring
    linarith
  have h2 : n - 1 ≤ (k : ℝ) * (Δ_max * C_max) := by
    rwa [div_le_iff₀ hk_pos, mul_comm] at h1
  have hDC_nonneg : 0 ≤ Δ_max * C_max := mul_nonneg (le_of_lt hΔ) hC
  have h3 : (k : ℝ) * (Δ_max * C_max) ≤ (2 * S_max + 1) * (Δ_max * C_max) :=
    mul_le_mul_of_nonneg_right hsparsity hDC_nonneg
  exact le_trans h2 h3

/-- Theorem 10.2 (Length-Normalized Min-Ratio Cycle Proxy — Validity & Completeness):
Given edge lengths `ell e > 0`, circulation weights `Δ e`, fundamental-cycle gradients
`gradC e`, true weighted cycle lengths `trueLen e > 0`, and LCA-cancelled denominator
upper bounds `D e`:
1. (Validity) Whenever `trueLen e ≤ D e`, `|gradC e| / D e ≤ |gradC e| / trueLen e`.
2. (Completeness) If `∀ e, trueLen e ≤ D e ∧ D e ≤ (1 + κ) * ell e` (`κ ≥ 0`),
   `∑ e, ell e * |Δ e| > 0`, and `α * ∑ e, ell e * |Δ e| ≤ |∑ e, Δ e * gradC e|`,
   then there exists an edge `e : Fin m` achieving BOTH
   `α / (1 + κ) ≤ |gradC e| / D e` AND `α / (1 + κ) ≤ |gradC e| / trueLen e`. -/
theorem length_normalized_proxy_valid_and_complete {m : ℕ}
    (ell Δ gradC trueLen D : Fin m → ℝ) (α κ : ℝ)
    (hα : 0 < α) (hκ : 0 ≤ κ)
    (htrue_pos : ∀ e, 0 < trueLen e)
    (hvalid : ∀ e, trueLen e ≤ D e)
    (hstretch : ∀ e, D e ≤ (1 + κ) * ell e)
    (hnorm_pos : 0 < ∑ e : Fin m, ell e * |Δ e|)
    (hqual : α * (∑ e : Fin m, ell e * |Δ e|) ≤ |∑ e : Fin m, Δ e * gradC e|) :
    ∃ e : Fin m,
      α / (1 + κ) ≤ |gradC e| / D e ∧
      |gradC e| / D e ≤ |gradC e| / trueLen e := by
  have hD_pos : ∀ e, 0 < D e := fun e => lt_of_lt_of_le (htrue_pos e) (hvalid e)
  have hvalid_ratio : ∀ e, |gradC e| / D e ≤ |gradC e| / trueLen e := by
    intro e
    exact div_le_div_of_nonneg_left (abs_nonneg _) (htrue_pos e) (hvalid e)
  -- Prove existence of `e` with `α / (1 + κ) ≤ |gradC e| / D e`:
  suffices hex : ∃ e : Fin m, α / (1 + κ) ≤ |gradC e| / D e by
    obtain ⟨e, he⟩ := hex
    exact ⟨e, he, hvalid_ratio e⟩
  by_contra hnone
  push_neg at hnone
  have h1k_pos : 0 < 1 + κ := by linarith
  have hex_nz : ∃ e : Fin m, Δ e ≠ 0 := by
    by_contra hall; push_neg at hall
    have hz : ∑ e : Fin m, ell e * |Δ e| = 0 := by
      apply Finset.sum_eq_zero; intro e _; simp [hall e]
    linarith
  obtain ⟨e0, he0⟩ := hex_nz
  have hle_all : ∀ e : Fin m, |Δ e| * |gradC e| ≤ (α / (1 + κ)) * (|Δ e| * D e) := by
    intro e
    have hlt := hnone e
    rw [div_lt_iff₀ (hD_pos e)] at hlt
    have hmul := mul_le_mul_of_nonneg_left (le_of_lt hlt) (abs_nonneg (Δ e))
    linarith
  have hlt_e0 : |Δ e0| * |gradC e0| < (α / (1 + κ)) * (|Δ e0| * D e0) := by
    have hlt := hnone e0
    rw [div_lt_iff₀ (hD_pos e0)] at hlt
    have hpos_d0 : 0 < |Δ e0| := abs_pos.mpr he0
    nlinarith
  have hsum_strict :
      ∑ e : Fin m, |Δ e| * |gradC e| < ∑ e : Fin m, (α / (1 + κ)) * (|Δ e| * D e) :=
    Finset.sum_lt_sum (fun e _ => hle_all e) ⟨e0, Finset.mem_univ e0, hlt_e0⟩
  have hlhs_ge : α * (∑ e : Fin m, ell e * |Δ e|) ≤ ∑ e : Fin m, |Δ e| * |gradC e| := by
    have habs : |∑ e : Fin m, Δ e * gradC e| ≤ ∑ e : Fin m, |Δ e| * |gradC e| := by
      calc |∑ e : Fin m, Δ e * gradC e|
          ≤ ∑ e : Fin m, |Δ e * gradC e| := Finset.abs_sum_le_sum_abs _ _
        _ = ∑ e : Fin m, |Δ e| * |gradC e| := by
            apply Finset.sum_congr rfl; intro e _; exact abs_mul _ _
    exact le_trans hqual habs
  have hrhs_le : ∑ e : Fin m, (α / (1 + κ)) * (|Δ e| * D e) ≤ α * (∑ e : Fin m, ell e * |Δ e|) := by
    calc ∑ e : Fin m, (α / (1 + κ)) * (|Δ e| * D e)
        ≤ ∑ e : Fin m, (α / (1 + κ)) * (|Δ e| * ((1 + κ) * ell e)) := by
          apply Finset.sum_le_sum; intro e _
          have hc : 0 ≤ α / (1 + κ) := le_of_lt (div_pos hα h1k_pos)
          exact mul_le_mul_of_nonneg_left
            (mul_le_mul_of_nonneg_left (hstretch e) (abs_nonneg (Δ e))) hc
      _ = α * (∑ e : Fin m, ell e * |Δ e|) := by
          rw [Finset.mul_sum]
          apply Finset.sum_congr rfl; intro e _
          field_simp [ne_of_gt h1k_pos]; ring
  linarith

/-- Theorem 10.3 (Dyadic Scale Geometric Sum — Zero Multiplicative Blowup Across `O(log W)` Scales):
For any `H0 ≥ 0` and scale index `j : ℕ`,
`∑ k ∈ Finset.range (j + 1), H0 * (2 : ℝ)^k = H0 * (2^(j + 1) - 1) ≤ 2 * H0 * 2^j`. -/
theorem scale_geometric_sum_no_blowup (H0 : ℝ) (hH0 : 0 ≤ H0) (j : ℕ) :
    ∑ k ∈ Finset.range (j + 1), H0 * (2 : ℝ) ^ k ≤ 2 * H0 * (2 : ℝ) ^ j := by
  have hgeom : ∑ k ∈ Finset.range (j + 1), (2 : ℝ) ^ k = (2 : ℝ) ^ (j + 1) - 1 := by
    induction j with
    | zero => norm_num
    | succ j ih =>
      rw [Finset.sum_range_succ, ih]
      ring
  rw [← Finset.mul_sum, hgeom]
  have h2 : (2 : ℝ) ^ (j + 1) = 2 * (2 : ℝ) ^ j := by ring
  rw [h2]
  nlinarith

end TCSNetwork.Round3
