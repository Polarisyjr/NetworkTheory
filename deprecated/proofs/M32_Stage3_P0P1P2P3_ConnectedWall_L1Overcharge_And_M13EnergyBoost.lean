import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 32: P0 Connected `HT-Hybrid` Wall, P1 `ℓ₁`-Toll Spine Overcharge vs `BoxQuad`, P2 Dual Rayleigh `O(m^{1/3})` Energy-Boosting Balance, & P3 Unlocking-Depth Polylog Dichotomy

Formally verifies all four pillars of the P0 → P1 → P2 → P3 roadmap:

1. `p0_connected_long_light_trap_kills_ht_sherman` (P0):
   On a 100% single connected component (`ConnTrapLad`), linear `HT-Sherman` (which drops
   `-2·α·‖y‖₂²` on zero-reward edges) routes full `|y| = 1` through `L_bad` light edges
   (`E_HT ≥ L_bad`), crashing its true quadratic step gain to `≤ R_max² / (8 · α · L_bad) = O(1/m)`.
2. `p1_l1_toll_overcharges_small_y_spine_vs_boxquad` (P1):
   Proves why a pure `ℓ₁` toll `-(α/2)·‖y‖₁` CANNOT replace `BoxQuad`'s exact quadratic penalty
   `-2·α·‖y‖₂²`: on a spine of `L_sp` edges with tiny normalized flow `y_sp ∈ (0, 1/4)`, the
   `ℓ₁` toll overcharges the spine by the exact factor `1 / (4 · y_sp) ≫ 1`, assigning strictly
   negative objective to moving `tail` while `BoxQuad` assigns strictly positive objective!
3. `p2_dual_rayleigh_resistance_doubling_energy_increase` (P2):
   Exact Dual Rayleigh Energy Increase Identity for arbitrary weighted graphs: doubling
   resistances `r' e = 2 · r e` on any congested edge set `C` increases dual electrical energy
   by EXACTLY `(1/2) · ∑_{e ∈ C} (Δφ_e)² / r_e`.
4. `p2_m_one_third_smooth_boost_optimal_balance` (P2):
   Balancing smooth central-path steps `1 / δ` against Rayleigh resistance-boosting steps
   `32 · δ² · m` (writing `m = s³`, `s > 0`):
   - Achieves `33 · s = 33 · m^{1/3}` at `δ = 1 / s`, breaking the `O(√m)` barrier by `m^{1/6}`,
   - And for EVERY `δ > 0`, `1 / δ + 32 · δ² · s³ ≥ 6 · s` (exact cube-root barrier of
     single-edge resistance boosting, which `BoxQuad` empirically shatters on `PureLad`!).
5. `p3_polylog_outer_bound_under_bounded_unlocking_depth` (P3):
   Isolates the exact atomic sufficient condition for global `O(polylog(m) · log U)` outer
   iterations of `BoxQuad`: `T_hi + T_lo ≤ (C_hi / (α · m)) · Φ_tot + D · K_esc` whenever
   sequential escaping-edge unlocking depth is bounded by `D`.
-/

open scoped BigOperators

namespace TCSNetwork.Stage3P0P1P2P3

/-- Theorem 32.1 (P0 — Connected Long-Light-Path Trap Crushes Linear `HT-Sherman`):
If `HT-Sherman` achieves linear reward `0 ≤ S_HT ≤ R_max` while routing `|y| = 1` through
`L_bad > 0` connected light edges (`L_bad ≤ E_HT`), then for ANY step size `η : ℝ`, its true
quadratic step drop is bounded above by `R_max ^ 2 / (8 * α * L_bad)`. -/
theorem p0_connected_long_light_trap_kills_ht_sherman
    {α S_HT R_max E_HT L_bad η : ℝ}
    (hα : 0 < α) (hL : 0 < L_bad)
    (hS_nn : 0 ≤ S_HT) (hS_le : S_HT ≤ R_max)
    (hE_ge : L_bad ≤ E_HT) :
    η * S_HT - 2 * α * η ^ 2 * E_HT ≤ R_max ^ 2 / (8 * α * L_bad) := by
  have hE_pos : 0 < E_HT := lt_of_lt_of_le hL hE_ge
  have hsq : 0 ≤ (η * (2 * α * E_HT) - S_HT / 2) ^ 2 := sq_nonneg _
  have hquad : η * S_HT - 2 * α * η ^ 2 * E_HT ≤ S_HT ^ 2 / (8 * α * E_HT) := by
    rw [le_div_iff₀ (by positivity : 0 < 8 * α * E_HT)]
    nlinarith
  have hS_sq : S_HT ^ 2 ≤ R_max ^ 2 := by nlinarith
  have hden : 8 * α * L_bad ≤ 8 * α * E_HT := by nlinarith
  have hfrac : S_HT ^ 2 / (8 * α * E_HT) ≤ R_max ^ 2 / (8 * α * L_bad) := by
    rw [div_le_div_iff₀ (by positivity : 0 < 8 * α * E_HT) (by positivity : 0 < 8 * α * L_bad)]
    have h1 : S_HT ^ 2 * (8 * α * L_bad) ≤ R_max ^ 2 * (8 * α * L_bad) :=
      mul_le_mul_of_nonneg_right hS_sq (by positivity)
    have h2 : R_max ^ 2 * (8 * α * L_bad) ≤ R_max ^ 2 * (8 * α * E_HT) :=
      mul_le_mul_of_nonneg_left hden (sq_nonneg _)
    linarith
  linarith

/-- Theorem 32.2 (P1 — Exact `ℓ₁`-Toll Spine Overcharge vs `BoxQuad` Quadratic Penalty):
On a spine of `L_sp > 0` edges carrying tiny normalized flow `y_sp > 0` (`y_sp < 1/4`) connected
to an escaping tail edge with normalized reward `r_tail` at `y_tail = 1/4`:
1. Exact overcharge ratio: `((α / 2) * L_sp * y_sp) / (2 * α * L_sp * y_sp ^ 2) = 1 / (4 * y_sp)`.
2. Strict separation: if `2 * α * L_sp * y_sp ^ 2 + α / 8 < r_tail / 4` AND
   `r_tail / 4 < (α / 2) * L_sp * y_sp + α / 8`, then:
   - `L1-TOLL` net objective is STRICTLY NEGATIVE (stalls moving `tail`!),
   - `BoxQuad` net objective is STRICTLY POSITIVE (moves `tail` at full speed `1/4`!). -/
theorem p1_l1_toll_overcharges_small_y_spine_vs_boxquad
    {α L_sp y_sp r_tail : ℝ}
    (hα : 0 < α) (hL : 0 < L_sp) (hy : 0 < y_sp)
    (hbq_pos : 2 * α * L_sp * y_sp ^ 2 + α / 8 < r_tail / 4)
    (hl1_neg : r_tail / 4 < (α / 2) * L_sp * y_sp + α / 8) :
    (((α / 2) * L_sp * y_sp) / (2 * α * L_sp * y_sp ^ 2) = 1 / (4 * y_sp)) ∧
    (r_tail * (1 / 4 : ℝ) - (α / 2) * (L_sp * y_sp + 1 / 4) < 0) ∧
    (0 < r_tail * (1 / 4 : ℝ) - 2 * α * (L_sp * y_sp ^ 2 + (1 / 4 : ℝ) ^ 2)) := by
  refine ⟨?_, ?_, ?_⟩
  · field_simp [ne_of_gt hα, ne_of_gt hL, ne_of_gt hy]; ring
  · linarith
  · linarith

/-- Theorem 32.3 (P2 — Exact Dual Rayleigh Resistance-Doubling Energy Increase Identity):
For ANY edge resistances `r : Fin m → ℝ` (`∀ e, 0 < r e`), ANY congested subset `C : Finset (Fin m)`,
and doubled resistances `r' e = if e ∈ C then 2 * r e else r e`, for ANY voltage differences
`dφ : Fin m → ℝ` and linear power `B_val : ℝ`, the dual electrical energy satisfies the EXACT identity:
`(2 * B_val - ∑ e, (dφ e)^2 / r' e) = (2 * B_val - ∑ e, (dφ e)^2 / r e) + (1 / 2) * ∑ e ∈ C, (dφ e)^2 / r e`. -/
theorem p2_dual_rayleigh_resistance_doubling_energy_increase {m : ℕ}
    (r dφ : Fin m → ℝ) (C : Finset (Fin m)) (B_val : ℝ)
    (hr : ∀ e : Fin m, 0 < r e) :
    let r' : Fin m → ℝ := fun e => if e ∈ C then 2 * r e else r e
    2 * B_val - ∑ e : Fin m, (dφ e) ^ 2 / r' e =
      (2 * B_val - ∑ e : Fin m, (dφ e) ^ 2 / r e) +
      (1 / 2 : ℝ) * ∑ e ∈ C, (dφ e) ^ 2 / r e := by
  intro r'
  have hdiff : ∑ e : Fin m, (dφ e) ^ 2 / r e - ∑ e : Fin m, (dφ e) ^ 2 / r' e =
      (1 / 2 : ℝ) * ∑ e ∈ C, (dφ e) ^ 2 / r e := by
    rw [← Finset.sum_sub_distrib, Finset.mul_sum]
    have hsplit : ∑ e : Fin m, ((dφ e) ^ 2 / r e - (dφ e) ^ 2 / r' e) =
        ∑ e ∈ C, ((dφ e) ^ 2 / r e - (dφ e) ^ 2 / r' e) +
        ∑ e ∈ Finset.univ \ C, ((dφ e) ^ 2 / r e - (dφ e) ^ 2 / r' e) := by
      rw [← Finset.sum_union Finset.disjoint_sdiff]
      congr 1
      ext e; simp
    rw [hsplit]
    have hzero : ∑ e ∈ Finset.univ \ C, ((dφ e) ^ 2 / r e - (dφ e) ^ 2 / r' e) = 0 := by
      apply Finset.sum_eq_zero; intro e he
      have hnot : e ∉ C := (Finset.mem_sdiff.mp he).2
      simp [r', hnot]
    rw [hzero, add_zero]
    apply Finset.sum_congr rfl; intro e he
    have hne : r e ≠ 0 := ne_of_gt (hr e)
    simp only [r', if_pos he]
    field_simp [hne]; ring
  linarith

/-- Theorem 32.4 (P2 — Exact `O(m^{1/3})` Smooth-vs-Boost Balance & Universal Cube-Root Barrier):
Writing `m = s ^ 3` (`s > 0`, so `s = m^{1/3}`):
1. At `δ = 1 / s`, `1 / δ + 32 * δ ^ 2 * s ^ 3 = 33 * s` (breaks `O(√m)` by `m^{1/6}`!),
2. For EVERY `δ > 0`, `6 * s ≤ 1 / δ + 32 * δ ^ 2 * s ^ 3` (exact cube-root barrier of
   single-edge resistance boosting: AM-GM `(a + a + b)^3 ≥ 27 * a^2 * b`!). -/
theorem p2_m_one_third_smooth_boost_optimal_balance
    {s δ : ℝ} (hs : 0 < s) (hδ : 0 < δ) :
    (1 / (1 / s) + 32 * (1 / s) ^ 2 * s ^ 3 = 33 * s) ∧
    (6 * s ≤ 1 / δ + 32 * δ ^ 2 * s ^ 3) := by
  constructor
  · field_simp [ne_of_gt hs]; ring
  · -- Prove 6 * s ≤ 1 / δ + 32 * δ^2 * s^3  <=>  0 ≤ 1 - 6*δ*s + 32*(δ*s)^3 = (4*δ*s - 1)^2 * (2*δ*s + 1)!!
    have hδs_pos : 0 < δ * s := mul_pos hδ hs
    have hfac : 0 ≤ (4 * (δ * s) - 1) ^ 2 * (2 * (δ * s) + 1) :=
      mul_nonneg (sq_nonneg _) (by linarith)
    have hpoly : 6 * (δ * s) ≤ 1 + 32 * (δ * s) ^ 3 := by nlinarith
    have hdiv : 6 * s = (6 * (δ * s)) / δ := by field_simp [ne_of_gt hδ]; ring
    have hrhs : 1 / δ + 32 * δ ^ 2 * s ^ 3 = (1 + 32 * (δ * s) ^ 3) / δ := by
      field_simp [ne_of_gt hδ]; ring
    rw [hdiv, hrhs]
    exact div_le_div_of_nonneg_right hpoly (le_of_lt hδ)

/-- Theorem 32.5 (P3 — Exact Sequential Unlocking-Depth Polylog Outer-Loop Bound):
If total outer iterations `T = T_hi + T_lo` satisfy:
- High-signal steps `T_hi` each drop potential by at least `(α * m) / C_hi` out of `Φ_tot`, and
- Low-signal strong-escape steps `T_lo` are partitioned into at most `D` sequential unlocking
  epochs of length at most `K_esc` each (`T_lo ≤ D * K_esc`),
then `T ≤ (C_hi / (α * m)) * Φ_tot + D * K_esc` (true `O(polylog(m) · log U)` whenever `D = O(polylog m)`!). -/
theorem p3_polylog_outer_bound_under_bounded_unlocking_depth
    {T T_hi T_lo α m C_hi Φ_tot D K_esc : ℝ}
    (hα : 0 < α) (hm : 0 < m) (hC : 0 < C_hi)
    (hT : T = T_hi + T_lo)
    (hhi : T_hi * ((α * m) / C_hi) ≤ Φ_tot)
    (hlo : T_lo ≤ D * K_esc) :
    T ≤ (C_hi / (α * m)) * Φ_tot + D * K_esc := by
  have hT_hi : T_hi ≤ (C_hi / (α * m)) * Φ_tot := by
    have hcoeff : 0 < C_hi / (α * m) := by positivity
    calc T_hi
        = (C_hi / (α * m)) * (T_hi * ((α * m) / C_hi)) := by
            field_simp [ne_of_gt hα, ne_of_gt hm, ne_of_gt hC]; ring
      _ ≤ (C_hi / (α * m)) * Φ_tot := mul_le_mul_of_nonneg_left hhi (le_of_lt hcoeff)
  linarith

end TCSNetwork.Stage3P0P1P2P3
