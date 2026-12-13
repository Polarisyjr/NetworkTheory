import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Finset.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.Proxy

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

theorem support_load_product {k : ℕ} (hk : 0 < k)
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

theorem proxy_ratio_from_pointwise_bound {m : ℕ}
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

end Route1.Proxy
