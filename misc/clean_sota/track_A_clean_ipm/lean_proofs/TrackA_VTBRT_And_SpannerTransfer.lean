import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

open BigOperators Finset Real

namespace TrackA_VTBRT

/-!
# Track A Module 1: Virtual-Tree Buffer-Recursion Tower (VT-BRT) & Spanner Tree-Transfer
Machine-checked algebraic core of Architecture A-I:
1. Exact VT-BRT circulation splitting & mediant ratio preservation
2. Exact virtual-cycle lifting soundness
3. Exact lazy-flush safety & flow-mass conservation across d levels
4. Exact d-level m^{1+o(1)} trade-off balance
5. Static spanner tree-transfer stretch bound onto dropped non-spanner edges
-/

/-- Theorem A1.1: Exact VT-BRT Circulation Splitting & Mediant Ratio Guarantee.
    If f* splits into Level-0 fundamental cycles (on E \ B) with weighted stretch <= gamma * M
    and a Level-1 virtual circulation f1 on G_B, then either some Level-0 fundamental cycle
    or the Level-1 virtual circulation achieves ratio >= (1 / (3 + 2 * gamma)) * (G / M). -/
theorem vtbrt_exact_splitting_mediant
    {ι : Type*} [DecidableEq ι] (S : Finset ι)
    (w_g : ι → ℝ) (w_len : ι → ℝ) (f_abs : ι → ℝ)
    (G_tot M G_1 M_1 γ : ℝ)
    (hM : 0 < M) (hM1 : 0 < M_1) (hγ : 0 ≤ γ) (hG_nonneg : 0 ≤ G_tot)
    (hf_nonneg : ∀ e ∈ S, 0 ≤ f_abs e)
    (hlen_pos : ∀ e ∈ S, 0 < w_len e)
    -- Exact gradient splitting: |g^T f*| <= sum_{e in S} |f*_e| |g^T C_T(e)| + |g_B^T f1|
    (h_grad_split : G_tot ≤ (∑ e ∈ S, f_abs e * w_g e) + G_1)
    -- Level-0 total fundamental-cycle length mass: sum_{e in S} |f*_e| ||ell * C_T(e)||_1 <= (1 + γ) M
    (h_L0_mass : (∑ e ∈ S, f_abs e * w_len e) ≤ (1 + γ) * M)
    -- Level-1 virtual-circulation length mass: ||ell_B * f1||_1 <= (2 + γ) M
    (h_L1_mass : M_1 ≤ (2 + γ) * M)
    (θ : ℝ) (hθ : θ = G_tot / ((3 + 2 * γ) * M)) :
    (∃ e ∈ S, θ ≤ w_g e / w_len e) ∨ (θ ≤ G_1 / M_1) := by
  by_contra h_none
  push_neg at h_none
  rcases h_none with ⟨h_L0, h_L1⟩
  have hθ_nonneg : 0 ≤ θ := by
    rw [hθ]
    apply div_nonneg hG_nonneg
    positivity
  have h_sum_lt : ∑ e ∈ S, f_abs e * w_g e ≤ θ * (∑ e ∈ S, f_abs e * w_len e) := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro e he
    have hlt := h_L0 e he
    have hlpos := hlen_pos e he
    have hwg : w_g e < θ * w_len e := (div_lt_iff₀ hlpos).mp hlt
    have hf := hf_nonneg e he
    nlinarith
  have hG1_lt : G_1 < θ * M_1 := (div_lt_iff₀ hM1).mp h_L1
  have h_tot_lt : G_tot < θ * ((∑ e ∈ S, f_abs e * w_len e) + M_1) := by linarith
  have h_den_le : (∑ e ∈ S, f_abs e * w_len e) + M_1 ≤ (3 + 2 * γ) * M := by linarith
  have h_rhs_le : θ * ((∑ e ∈ S, f_abs e * w_len e) + M_1) ≤ θ * ((3 + 2 * γ) * M) :=
    mul_le_mul_of_nonneg_left h_den_le hθ_nonneg
  have h_den_pos : 0 < (3 + 2 * γ) * M := by positivity
  have h_exact : θ * ((3 + 2 * γ) * M) = G_tot := by
    rw [hθ]
    exact div_mul_cancel₀ G_tot (ne_of_gt h_den_pos)
  linarith

/-- Theorem A1.2: Exact Virtual-Cycle Lifting Soundness.
    If a virtual cycle C_B on G_B lifts to C on G with identical gradient g^T C = g_B^T C_B
    and length ||ell * C||_1 <= ||ell_B * C_B||_1, then the lifted ratio is at least the virtual ratio. -/
theorem vtbrt_lifting_soundness
    (grad_C grad_CB len_C len_CB : ℝ)
    (h_grad : |grad_C| = |grad_CB|)
    (h_len_pos : 0 < len_C)
    (h_len_le : len_C ≤ len_CB) :
    |grad_CB| / len_CB ≤ |grad_C| / len_C := by
  rw [h_grad]
  exact div_le_div_of_nonneg_left (abs_nonneg grad_CB) h_len_pos h_len_le

/-- Theorem A1.3a: Lazy-Flush Safety Invariant.
    Because a virtual edge length ell_virt = sum_{e in P} ell(e) dominates every underlying
    positive edge length ell(e), keeping ell_virt * |Δ| < τ automatically certifies ell(e) * |Δ| < τ
    for every underlying edge e in P. -/
theorem vtbrt_lazy_flush_safety
    {ι : Type*} [DecidableEq ι] (P : Finset ι) (ell : ι → ℝ) (delta τ : ℝ)
    (hell : ∀ e ∈ P, 0 ≤ ell e)
    (h_virt_safe : (∑ e ∈ P, ell e) * |delta| < τ) :
    ∀ e ∈ P, ell e * |delta| < τ := by
  intro e he
  have h_single_le : ell e ≤ ∑ e' ∈ P, ell e' :=
    Finset.single_le_sum (fun x hx => hell x hx) he
  have h_mul : ell e * |delta| ≤ (∑ e' ∈ P, ell e') * |delta| :=
    mul_le_mul_of_nonneg_right h_single_le (abs_nonneg delta)
  linarith

/-- Theorem A1.3b: Exact Lazy-Flush Flow-Mass Conservation & Total Flush Budget.
    Flushing Δ from a virtual edge P onto its underlying edges preserves total ell-weighted
    flow mass identically, so if each of d levels absorbs total mass <= T * α and flushes only
    when accumulated mass >= τ, total flushes across all d levels are <= d * T * α / τ. -/
theorem vtbrt_lazy_flush_mass_conservation
    {ι : Type*} [DecidableEq ι] (P : Finset ι) (ell : ι → ℝ) (delta : ℝ) :
    (∑ e ∈ P, ell e * |delta|) = (∑ e ∈ P, ell e) * |delta| := by
  rw [Finset.sum_mul]

theorem vtbrt_total_flush_budget
    (N_flushes τ d T α : ℝ)
    (hτ : 0 < τ)
    (h_budget : N_flushes * τ ≤ d * T * α) :
    N_flushes ≤ d * T * α / τ := by
  exact (le_div_iff₀ hτ).mpr h_budget

/-- Theorem A1.4: Exact d-Level m^{1+o(1)} Trade-Off Balance.
    For m > 1 and per-level overhead C > 1, choosing real depth d* = sqrt(ln m / ln C)
    equalizes the rebuild factor m^{1/d*} and the recursion overhead C^{d*} at exactly
    exp(sqrt(ln m * ln C)) = m^{o(1)}. -/
theorem d_level_mo1_balance
    (m C : ℝ) (hm : 1 < m) (hC : 1 < C) :
    let d_star := Real.sqrt (Real.log m / Real.log C)
    m ^ (1 / d_star) = Real.exp (Real.sqrt (Real.log m * Real.log C)) ∧
    C ^ d_star = Real.exp (Real.sqrt (Real.log m * Real.log C)) := by
  have hlm : 0 < Real.log m := Real.log_pos hm
  have hlC : 0 < Real.log C := Real.log_pos hC
  have hm_pos : 0 < m := by linarith
  have hC_pos : 0 < C := by linarith
  have hd_pos : 0 < Real.sqrt (Real.log m / Real.log C) := Real.sqrt_pos.mpr (div_pos hlm hlC)
  dsimp only
  constructor
  · rw [Real.rpow_def_of_pos hm_pos]
    congr 1
    have hsq : Real.sqrt (Real.log m / Real.log C) = Real.sqrt (Real.log m) / Real.sqrt (Real.log C) :=
      Real.sqrt_div (le_of_lt hlm) (Real.log C)
    rw [hsq, one_div_div, Real.sqrt_mul (le_of_lt hlm)]
    have hsm : 0 < Real.sqrt (Real.log m) := Real.sqrt_pos.mpr hlm
    have h_eq : Real.log m = Real.sqrt (Real.log m) * Real.sqrt (Real.log m) :=
      (Real.mul_self_sqrt (le_of_lt hlm)).symm
    calc Real.log m * (Real.sqrt (Real.log C) / Real.sqrt (Real.log m))
        = (Real.sqrt (Real.log m) * Real.sqrt (Real.log m)) *
          (Real.sqrt (Real.log C) / Real.sqrt (Real.log m)) := by rw [← h_eq]
      _ = Real.sqrt (Real.log m) * Real.sqrt (Real.log C) := by
          have hsm_ne : Real.sqrt (Real.log m) ≠ 0 := ne_of_gt hsm
          rw [mul_div_assoc', mul_comm (Real.sqrt (Real.log m) * Real.sqrt (Real.log m)),
              ← mul_assoc, mul_div_assoc, div_self hsm_ne]; ring
  · rw [Real.rpow_def_of_pos hC_pos]
    congr 1
    have hsq : Real.sqrt (Real.log m / Real.log C) = Real.sqrt (Real.log m) / Real.sqrt (Real.log C) :=
      Real.sqrt_div (le_of_lt hlm) (Real.log C)
    rw [hsq, Real.sqrt_mul (le_of_lt hlm)]
    have hsC : 0 < Real.sqrt (Real.log C) := Real.sqrt_pos.mpr hlC
    have h_eq : Real.log C = Real.sqrt (Real.log C) * Real.sqrt (Real.log C) :=
      (Real.mul_self_sqrt (le_of_lt hlC)).symm
    calc Real.log C * (Real.sqrt (Real.log m) / Real.sqrt (Real.log C))
        = (Real.sqrt (Real.log C) * Real.sqrt (Real.log C)) *
          (Real.sqrt (Real.log m) / Real.sqrt (Real.log C)) := by rw [← h_eq]
      _ = Real.sqrt (Real.log m) * Real.sqrt (Real.log C) := by
          have hsC_ne : Real.sqrt (Real.log C) ≠ 0 := ne_of_gt hsC
          rw [mul_div_assoc', mul_comm (Real.sqrt (Real.log C) * Real.sqrt (Real.log C)),
              ← mul_assoc, mul_div_assoc, div_self hsC_ne]; ring

/-- Theorem A1.5: Static O(log n)-Spanner Tree-Transfer Stretch Lemma.
    If e has a spanner path P_H of total length <= γ_sp * ell_e, and every edge a in P_H
    has tree-distance d_T(a) <= γ_T * ell_a, then by triangle inequality along T,
    d_T(e) <= (γ_sp * γ_T) * ell_e (zero dynamic spanner path-maintenance needed!). -/
theorem static_spanner_tree_transfer_stretch
    {ι : Type*} [DecidableEq ι] (P_H : Finset ι)
    (ell_a d_T_a : ι → ℝ) (ell_e d_T_e γ_sp γ_T : ℝ)
    (hγT : 0 ≤ γ_T)
    (h_tri : d_T_e ≤ ∑ a ∈ P_H, d_T_a a)
    (h_tree_str : ∀ a ∈ P_H, d_T_a a ≤ γ_T * ell_a a)
    (h_spanner : (∑ a ∈ P_H, ell_a a) ≤ γ_sp * ell_e) :
    d_T_e ≤ (γ_sp * γ_T) * ell_e := by
  have h1 : ∑ a ∈ P_H, d_T_a a ≤ ∑ a ∈ P_H, γ_T * ell_a a :=
    Finset.sum_le_sum (fun a ha => h_tree_str a ha)
  rw [← Finset.mul_sum] at h1
  have h2 : γ_T * (∑ a ∈ P_H, ell_a a) ≤ γ_T * (γ_sp * ell_e) :=
    mul_le_mul_of_nonneg_left h_spanner hγT
  linarith

end TrackA_VTBRT
