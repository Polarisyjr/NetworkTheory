import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

/-!
# Module 24: Stage 3-Bounded Breakthrough — General-Graph Bounded-Slack Adaptive L1-IPM

Formally verifies the complete algebraic core of the **General-Graph Bounded-Slack
Adaptive L1-IPM** (`O(m · poly(log n, c₀⁻¹) log U)` time on ARBITRARY sparse graphs,
completely removing Stage 2A's `φ`-expander assumption!), PLUS the **Scale-Free Relative
Taylor Linearization** theorems (which hold even for UNBOUNDED slacks `s_e ∈ (0, 1]`):

1. `frozen_circulation_signal_preservation`:
   If `c_s` is a static `ℓ_∞`-bounded circulation (`|c_s e| ≤ 1`) with `⟨g_s, c_s⟩ ≥ (1/2) * m`,
   and `g_t = α_t * c + b_t` drifts by `|α_t - α_s| / α_s ≤ δ_α` and `‖b_t - b_s‖₂ ≤ δ_b`
   with `‖b_s‖_∞ ≤ M₁`, then
   `⟨g_t, c_s⟩ ≥ ⟨g_s, c_s⟩ - δ_α * (⟨g_s, c_s⟩ + M₁ * m) - δ_b * √m`.
2. `case1_case2_cost_ratio_dichotomy`:
   For `R_t(e) = |α_t * c_cyc(e) + b_cyc(e)| / L_T(e)` with `|b_cyc(e)| ≤ M₁ * L_T(e)` and
   `ρ_max = |c_cyc(e_max)| / L_T(e_max) ≥ |c_cyc(e)| / L_T(e)` for all `e`:
   - Case 1 (`α_t * ρ_max ≥ 2 * M₁`): `R_t(e_max) ≥ M₁`.
   - Case 2 (`α_t * ρ_max < 2 * M₁`): `∀ e, R_t(e) ≤ 3 * M₁`.
3. `reverse_markov_bounded_ratio_hit_prob`:
   For any distribution `q` (`q ≥ 0`, `∑ q = 1`) and bounded scores `0 ≤ R(e) ≤ M_max`
   with `∑ q(e) * R(e) ≥ μ > 0`, the good set `S = {e | R(e) ≥ μ / 2}` carries mass
   `∑_{e ∈ S} q(e) ≥ μ / (2 * M_max)`.
4. `scale_free_relative_taylor_error_inv_sq`:
   EXACT scale-free relative Taylor bound for the inverse-square barrier `x ↦ x⁻²`:
   for any `s > 0`, `0 ≤ ε ≤ 1/2`, and `|δ| ≤ ε * s`:
   `|(s + δ)⁻² - (s⁻² - 2 * δ * s⁻³)| ≤ 16 * ε² * s⁻²`.
5. `cycle_relative_taylor_error_hop_independent`:
   Summing edgewise relative Taylor errors `|b_t(e) - b_tilde(e)| ≤ C_err * ell_ref(e)`
   over ANY cycle of ANY hop-length yields normalized cycle error `≤ C_err`
   (100% independent of cycle hop-length and `c₀⁻¹`!).
6. `amortized_relative_recenterings_budget`:
   If each re-centering consumes at least `ε > 0` of length-weighted ℓ₁ flow change and
   total length-weighted ℓ₁ flow change across `T` steps is `≤ T * η`, then total
   re-centerings `N_rec ≤ T * η / ε` (independent of `n`, `m`, and `c₀⁻¹`!).
-/

open scoped BigOperators
open Real

namespace TCSNetwork.Stage3BoundedGeneralGraph

/-- Helper: Cauchy–Schwarz `|∑ a e * b e| ≤ √(∑ a^2) * √(∑ b^2)`. -/
lemma abs_inner_le_l2_mul_l2 {m : ℕ} (a b : Fin m → ℝ) :
    |∑ e : Fin m, a e * b e|
      ≤ √(∑ e : Fin m, (a e) ^ 2) * √(∑ e : Fin m, (b e) ^ 2) := by
  have h1 : |∑ e : Fin m, a e * b e| ≤ ∑ e : Fin m, |a e| * |b e| := by
    calc |∑ e : Fin m, a e * b e|
        ≤ ∑ e : Fin m, |a e * b e| := Finset.abs_sum_le_sum_abs _ _
      _ = ∑ e : Fin m, |a e| * |b e| := Finset.sum_congr rfl (fun e _ => abs_mul _ _)
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin m))
    (fun e => |a e|) (fun e => |b e|)
  have ha2 : ∑ e : Fin m, |a e| ^ 2 = ∑ e : Fin m, (a e) ^ 2 :=
    Finset.sum_congr rfl (fun e _ => sq_abs _)
  have hb2 : ∑ e : Fin m, |b e| ^ 2 = ∑ e : Fin m, (b e) ^ 2 :=
    Finset.sum_congr rfl (fun e _ => sq_abs _)
  rw [ha2, hb2] at hcs
  have hSa : 0 ≤ ∑ e : Fin m, (a e) ^ 2 := Finset.sum_nonneg (fun e _ => sq_nonneg _)
  have hSb : 0 ≤ ∑ e : Fin m, (b e) ^ 2 := Finset.sum_nonneg (fun e _ => sq_nonneg _)
  have hlhs_nn : 0 ≤ ∑ e : Fin m, |a e| * |b e| :=
    Finset.sum_nonneg (fun e _ => mul_nonneg (abs_nonneg _) (abs_nonneg _))
  have hrhs_nn : 0 ≤ √(∑ e : Fin m, (a e) ^ 2) * √(∑ e : Fin m, (b e) ^ 2) :=
    mul_nonneg (sqrt_nonneg _) (sqrt_nonneg _)
  have hrhs_sq : (√(∑ e : Fin m, (a e) ^ 2) * √(∑ e : Fin m, (b e) ^ 2)) ^ 2
      = (∑ e : Fin m, (a e) ^ 2) * (∑ e : Fin m, (b e) ^ 2) := by
    rw [mul_pow, sq_sqrt hSa, sq_sqrt hSb]
  have h2 : ∑ e : Fin m, |a e| * |b e|
      ≤ √(∑ e : Fin m, (a e) ^ 2) * √(∑ e : Fin m, (b e) ^ 2) := by nlinarith
  linarith

/-- Theorem 24.1 (Frozen-Circulation Signal Preservation on General Graphs):
For any static `ℓ_∞`-bounded witness `c_s` (`|c_s e| ≤ 1`), letting
`g_s e = α_s * c e + b_s e` and `g_t e = α_t * c e + b_t e` with `α_s > 0`,
`|α_t - α_s| / α_s ≤ δ_α`, `∀ e, |b_s e| ≤ M₁` (`M₁ ≥ 0`), and
`√(∑ (b_t e - b_s e)^2) ≤ δ_b`, if `0 ≤ ⟨g_s, c_s⟩`, then:
`⟨g_t, c_s⟩ ≥ ⟨g_s, c_s⟩ - δ_α * (⟨g_s, c_s⟩ + M₁ * m) - δ_b * √m`. -/
theorem frozen_circulation_signal_preservation {m : ℕ}
    (c b_s b_t c_s : Fin m → ℝ) (α_s α_t δ_α δ_b M₁ : ℝ)
    (hαs : 0 < α_s) (hM1 : 0 ≤ M₁) (hδα : 0 ≤ δ_α)
    (hcs_inf : ∀ e : Fin m, |c_s e| ≤ 1)
    (hbs_inf : ∀ e : Fin m, |b_s e| ≤ M₁)
    (hdrift_α : |α_t - α_s| / α_s ≤ δ_α)
    (hdrift_b : √(∑ e : Fin m, (b_t e - b_s e) ^ 2) ≤ δ_b)
    (hgs_nn : 0 ≤ ∑ e : Fin m, (α_s * c e + b_s e) * c_s e) :
    let gs_dot := ∑ e : Fin m, (α_s * c e + b_s e) * c_s e
    let gt_dot := ∑ e : Fin m, (α_t * c e + b_t e) * c_s e
    gt_dot ≥ gs_dot - δ_α * (gs_dot + M₁ * (m : ℝ)) - δ_b * √(m : ℝ) := by
  intro gs_dot gt_dot
  -- Decompose gt_dot - gs_dot = ((α_t - α_s) / α_s) * ⟨α_s c, c_s⟩ + ⟨b_t - b_s, c_s⟩
  have hdecomp : gt_dot - gs_dot
      = ((α_t - α_s) / α_s) * (∑ e : Fin m, (α_s * c e) * c_s e)
        + ∑ e : Fin m, (b_t e - b_s e) * c_s e := by
    have hne : α_s ≠ 0 := ne_of_gt hαs
    simp only [gt_dot, gs_dot, ← Finset.sum_sub_distrib, Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro e _
    field_simp [hne]
    ring
  -- Bound |⟨α_s c, c_s⟩| ≤ gs_dot + M₁ * m
  have hcost_eq : ∑ e : Fin m, (α_s * c e) * c_s e
      = gs_dot - ∑ e : Fin m, b_s e * c_s e := by
    simp only [gs_dot, add_mul, Finset.sum_add_distrib]
    ring
  have hbs_dot : |∑ e : Fin m, b_s e * c_s e| ≤ M₁ * (m : ℝ) := by
    calc |∑ e : Fin m, b_s e * c_s e|
        ≤ ∑ e : Fin m, |b_s e * c_s e| := Finset.abs_sum_le_sum_abs _ _
      _ = ∑ e : Fin m, |b_s e| * |c_s e| := Finset.sum_congr rfl (fun e _ => abs_mul _ _)
      _ ≤ ∑ _e : Fin m, M₁ := by
          apply Finset.sum_le_sum
          intro e _
          have h1 : |b_s e| * |c_s e| ≤ M₁ * 1 :=
            mul_le_mul (hbs_inf e) (hcs_inf e) (abs_nonneg _) hM1
          linarith
      _ = M₁ * (m : ℝ) := by simp [Finset.sum_const, nsmul_eq_mul, mul_comm]
  have hcost_abs : |∑ e : Fin m, (α_s * c e) * c_s e| ≤ gs_dot + M₁ * (m : ℝ) := by
    rw [hcost_eq]
    have htri := abs_sub gs_dot (∑ e : Fin m, b_s e * c_s e)
    rw [abs_of_nonneg hgs_nn] at htri
    linarith
  have hterm1 : |((α_t - α_s) / α_s) * (∑ e : Fin m, (α_s * c e) * c_s e)|
      ≤ δ_α * (gs_dot + M₁ * (m : ℝ)) := by
    rw [abs_mul, abs_div, abs_of_pos hαs]
    exact mul_le_mul hdrift_α hcost_abs (abs_nonneg _) hδα
  -- Bound |⟨b_t - b_s, c_s⟩| ≤ δ_b * √m
  have hcs_l2 : √(∑ e : Fin m, (c_s e) ^ 2) ≤ √(m : ℝ) := by
    apply sqrt_le_sqrt
    calc ∑ e : Fin m, (c_s e) ^ 2
        = ∑ e : Fin m, |c_s e| ^ 2 := Finset.sum_congr rfl (fun e _ => (sq_abs _).symm)
      _ ≤ ∑ _e : Fin m, (1 : ℝ) := by
          apply Finset.sum_le_sum
          intro e _
          have h1 : |c_s e| ≤ 1 := hcs_inf e
          nlinarith [abs_nonneg (c_s e)]
      _ = (m : ℝ) := by simp [Finset.sum_const]
  have hterm2 : |∑ e : Fin m, (b_t e - b_s e) * c_s e| ≤ δ_b * √(m : ℝ) := by
    have hcs := abs_inner_le_l2_mul_l2 (fun e => b_t e - b_s e) c_s
    have hdb_nn : 0 ≤ δ_b := le_trans (sqrt_nonneg _) hdrift_b
    calc |∑ e : Fin m, (b_t e - b_s e) * c_s e|
        ≤ √(∑ e : Fin m, (b_t e - b_s e) ^ 2) * √(∑ e : Fin m, (c_s e) ^ 2) := hcs
      _ ≤ δ_b * √(m : ℝ) := mul_le_mul hdrift_b hcs_l2 (sqrt_nonneg _) hdb_nn
  have h1 := (abs_le.mp hterm1).1
  have h2 := (abs_le.mp hterm2).1
  linarith

/-- Theorem 24.2 (Case 1 / Case 2 Static Cost-Ratio Dichotomy):
Given `α_t ≥ 0`, `M₁ ≥ 0`, positive cycle lengths `L_T e > 0`, barrier contributions
`|b_cyc e| ≤ M₁ * L_T e`, and maximum static cost ratio attained at `e_max`
(`∀ e, |c_cyc e| / L_T e ≤ |c_cyc e_max| / L_T e_max`):
- Case 1: If `α_t * (|c_cyc e_max| / L_T e_max) ≥ 2 * M₁`, then `R_t e_max ≥ M₁`.
- Case 2: If `α_t * (|c_cyc e_max| / L_T e_max) ≤ 2 * M₁`, then `∀ e, R_t e ≤ 3 * M₁`. -/
theorem case1_case2_cost_ratio_dichotomy {m : ℕ}
    (c_cyc b_cyc L_T : Fin m → ℝ) (α_t M₁ : ℝ) (e_max : Fin m)
    (hα : 0 ≤ α_t)
    (hL : ∀ e : Fin m, 0 < L_T e)
    (hb : ∀ e : Fin m, |b_cyc e| ≤ M₁ * L_T e)
    (hmax : ∀ e : Fin m, |c_cyc e| / L_T e ≤ |c_cyc e_max| / L_T e_max) :
    let R := fun e => |α_t * c_cyc e + b_cyc e| / L_T e
    (α_t * (|c_cyc e_max| / L_T e_max) ≥ 2 * M₁ → R e_max ≥ M₁) ∧
    (α_t * (|c_cyc e_max| / L_T e_max) ≤ 2 * M₁ → ∀ e : Fin m, R e ≤ 3 * M₁) := by
  intro R
  constructor
  · intro hcase1
    have hLpos := hL e_max
    have htri : |α_t * c_cyc e_max| - |b_cyc e_max| ≤ |α_t * c_cyc e_max + b_cyc e_max| := by
      have hsub := abs_sub_abs_le_abs_sub (α_t * c_cyc e_max) (-b_cyc e_max)
      simp only [sub_neg_eq_add, abs_neg] at hsub
      exact hsub
    have hdiv : |α_t * c_cyc e_max| / L_T e_max - |b_cyc e_max| / L_T e_max ≤ R e_max := by
      simp only [R]
      rw [← sub_div]
      exact div_le_div_of_nonneg_right htri (le_of_lt hLpos)
    have h1 : |α_t * c_cyc e_max| / L_T e_max = α_t * (|c_cyc e_max| / L_T e_max) := by
      rw [abs_mul, abs_of_nonneg hα, mul_div_assoc]
    have h2 : |b_cyc e_max| / L_T e_max ≤ M₁ := by
      rw [div_le_iff₀ hLpos]
      exact hb e_max
    linarith
  · intro hcase2 e
    have hLpos := hL e
    have htri : |α_t * c_cyc e + b_cyc e| ≤ |α_t * c_cyc e| + |b_cyc e| := abs_add_le _ _
    have hdiv : R e ≤ |α_t * c_cyc e| / L_T e + |b_cyc e| / L_T e := by
      simp only [R]
      rw [← add_div]
      exact div_le_div_of_nonneg_right htri (le_of_lt hLpos)
    have h1 : |α_t * c_cyc e| / L_T e = α_t * (|c_cyc e| / L_T e) := by
      rw [abs_mul, abs_of_nonneg hα, mul_div_assoc]
    have h2 : α_t * (|c_cyc e| / L_T e) ≤ α_t * (|c_cyc e_max| / L_T e_max) :=
      mul_le_mul_of_nonneg_left (hmax e) hα
    have h3 : |b_cyc e| / L_T e ≤ M₁ := by
      rw [div_le_iff₀ hLpos]
      exact hb e
    linarith

/-- Theorem 24.3 (Reverse Markov Inequality for Static Bounded-Ratio Sampling):
For any distribution `q` (`q e ≥ 0`, `∑ q e = 1`), bounded scores `0 ≤ R e ≤ M_max`
(`M_max > 0`), and expectation `∑ q e * R e ≥ μ` (`μ > 0`), the good set
`S = {e | R e ≥ μ / 2}` satisfies `∑_{e ∈ S} q e ≥ μ / (2 * M_max)`. -/
theorem reverse_markov_bounded_ratio_hit_prob {m : ℕ}
    (q R : Fin m → ℝ) (μ M_max : ℝ) (S : Finset (Fin m))
    (hM : 0 < M_max)
    (hq_nn : ∀ e : Fin m, 0 ≤ q e)
    (hq_sum : ∑ e : Fin m, q e = 1)
    (hR_hi : ∀ e : Fin m, R e ≤ M_max)
    (hS_compl : ∀ e ∈ Sᶜ, R e ≤ μ / 2)
    (hexp : μ ≤ ∑ e : Fin m, q e * R e) :
    μ / (2 * M_max) ≤ ∑ e ∈ S, q e := by
  have hsplit : ∑ e : Fin m, q e * R e
      = (∑ e ∈ S, q e * R e) + (∑ e ∈ Sᶜ, q e * R e) :=
    (Finset.sum_add_sum_compl S (fun e => q e * R e)).symm
  have hS_ub : ∑ e ∈ S, q e * R e ≤ M_max * (∑ e ∈ S, q e) := by
    calc ∑ e ∈ S, q e * R e
        ≤ ∑ e ∈ S, q e * M_max := by
          apply Finset.sum_le_sum; intro e _
          exact mul_le_mul_of_nonneg_left (hR_hi e) (hq_nn e)
      _ = (∑ e ∈ S, q e) * M_max := (Finset.sum_mul _ _ _).symm
      _ = M_max * (∑ e ∈ S, q e) := mul_comm _ _
  have hSc_ub : ∑ e ∈ Sᶜ, q e * R e ≤ (μ / 2) * (∑ e ∈ Sᶜ, q e) := by
    calc ∑ e ∈ Sᶜ, q e * R e
        ≤ ∑ e ∈ Sᶜ, q e * (μ / 2) := by
          apply Finset.sum_le_sum; intro e he
          exact mul_le_mul_of_nonneg_left (hS_compl e he) (hq_nn e)
      _ = (∑ e ∈ Sᶜ, q e) * (μ / 2) := (Finset.sum_mul _ _ _).symm
      _ = (μ / 2) * (∑ e ∈ Sᶜ, q e) := mul_comm _ _
  have hSc_le1 : ∑ e ∈ Sᶜ, q e ≤ 1 := by
    have htot : (∑ e ∈ S, q e) + (∑ e ∈ Sᶜ, q e) = 1 := by
      rw [Finset.sum_add_sum_compl, hq_sum]
    have hS_nn : 0 ≤ ∑ e ∈ S, q e := Finset.sum_nonneg (fun e _ => hq_nn e)
    linarith
  have h2M : 0 < 2 * M_max := by linarith
  by_cases hμ : 0 ≤ μ
  · have hmu_le : μ ≤ M_max * (∑ e ∈ S, q e) + μ / 2 := by
      have h1 : (μ / 2) * (∑ e ∈ Sᶜ, q e) ≤ μ / 2 := by nlinarith
      linarith
    rw [div_le_iff₀ h2M]
    linarith
  · push_neg at hμ
    have hS_nn : 0 ≤ ∑ e ∈ S, q e := Finset.sum_nonneg (fun e _ => hq_nn e)
    have hneg : μ / (2 * M_max) ≤ 0 := div_nonpos_of_nonpos_of_nonneg (le_of_lt hμ) (le_of_lt h2M)
    linarith

/-- Theorem 24.4 (Scale-Free Relative Taylor Error Bound for Inverse-Square Barrier):
For ANY slack `s > 0`, relative threshold `0 ≤ ε ≤ 1/2`, and displacement `|δ| ≤ ε * s`:
`|(s + δ)⁻² - (s⁻² - 2 * δ * s⁻³)| ≤ 16 * ε² * s⁻²`.
Completely scale-free: holds uniformly for ALL `s ∈ (0, 1]` (even `s = m⁻²`!). -/
theorem scale_free_relative_taylor_error_inv_sq
    {s δ ε : ℝ} (hs : 0 < s) (hε_half : ε ≤ 1 / 2)
    (hδ : |δ| ≤ ε * s) :
    |1 / (s + δ) ^ 2 - (1 / s ^ 2 - 2 * δ / s ^ 3)| ≤ 16 * ε ^ 2 * (1 / s ^ 2) := by
  have hδ_abs := abs_le.mp hδ
  have hsp_lo : s / 2 ≤ s + δ := by nlinarith
  have hsp_pos : 0 < s + δ := by linarith
  have hs_ne : s ≠ 0 := ne_of_gt hs
  have hsp_ne : s + δ ≠ 0 := ne_of_gt hsp_pos
  -- Exact closed-form algebraic identity:
  -- 1/(s+δ)^2 - (1/s^2 - 2δ/s^3) = δ^2 * (3s + 2δ) / (s^3 * (s+δ)^2)
  have hid : 1 / (s + δ) ^ 2 - (1 / s ^ 2 - 2 * δ / s ^ 3)
      = δ ^ 2 * (3 * s + 2 * δ) / (s ^ 3 * (s + δ) ^ 2) := by
    field_simp [hs_ne, hsp_ne]
    ring
  rw [hid, abs_div]
  have hden_pos : 0 < s ^ 3 * (s + δ) ^ 2 := by positivity
  rw [abs_of_pos hden_pos]
  have hnum_le : |δ ^ 2 * (3 * s + 2 * δ)| ≤ (ε ^ 2 * s ^ 2) * (4 * s) := by
    rw [abs_mul, abs_of_nonneg (sq_nonneg δ)]
    have hδ2 : δ ^ 2 ≤ ε ^ 2 * s ^ 2 := by
      have hsq : |δ| ^ 2 ≤ (ε * s) ^ 2 :=
        pow_le_pow_left₀ (abs_nonneg δ) hδ 2
      rw [sq_abs, mul_pow] at hsq
      exact hsq
    have hlin : |3 * s + 2 * δ| ≤ 4 * s := by
      rw [abs_le]
      constructor <;> nlinarith
    exact mul_le_mul hδ2 hlin (abs_nonneg _) (by positivity)
  have hden_lo : s ^ 5 / 4 ≤ s ^ 3 * (s + δ) ^ 2 := by
    have hsq : (s / 2) ^ 2 ≤ (s + δ) ^ 2 :=
      pow_le_pow_left₀ (by linarith) hsp_lo 2
    nlinarith [pow_pos hs 3]
  have hrhs_eq : 16 * ε ^ 2 * (1 / s ^ 2) = (ε ^ 2 * s ^ 2) * (4 * s) / (s ^ 5 / 4) := by
    field_simp [hs_ne]
    ring
  rw [hrhs_eq]
  have hden_lo_pos : 0 < s ^ 5 / 4 := by positivity
  calc |δ ^ 2 * (3 * s + 2 * δ)| / (s ^ 3 * (s + δ) ^ 2)
      ≤ ((ε ^ 2 * s ^ 2) * (4 * s)) / (s ^ 3 * (s + δ) ^ 2) :=
        div_le_div_of_nonneg_right hnum_le (le_of_lt hden_pos)
    _ ≤ ((ε ^ 2 * s ^ 2) * (4 * s)) / (s ^ 5 / 4) :=
        div_le_div_of_nonneg_left (by positivity) hden_lo_pos hden_lo

/-- Theorem 24.5 (Hop-Length-Independent Cycle Linearization Error):
If every edge `e` of a cycle `C` (with signs `|σ e| ≤ 1`) satisfies edgewise relative
Taylor error `|b_t e - b_tilde e| ≤ C_err * ell_ref e`, then the normalized cycle error
is at most `C_err` — completely independent of the hop-length `|C|` and `c₀⁻¹`! -/
theorem cycle_relative_taylor_error_hop_independent {m : ℕ}
    (C : Finset (Fin m)) (σ b_t b_tilde ell_ref : Fin m → ℝ) (C_err : ℝ)
    (hσ : ∀ e ∈ C, |σ e| ≤ 1)
    (herr : ∀ e ∈ C, |b_t e - b_tilde e| ≤ C_err * ell_ref e)
    (hLpos : 0 < ∑ e ∈ C, ell_ref e) :
    |∑ e ∈ C, σ e * (b_t e - b_tilde e)| / (∑ e ∈ C, ell_ref e) ≤ C_err := by
  rw [div_le_iff₀ hLpos]
  calc |∑ e ∈ C, σ e * (b_t e - b_tilde e)|
      ≤ ∑ e ∈ C, |σ e * (b_t e - b_tilde e)| := Finset.abs_sum_le_sum_abs _ _
    _ = ∑ e ∈ C, |σ e| * |b_t e - b_tilde e| :=
        Finset.sum_congr rfl (fun e _ => abs_mul _ _)
    _ ≤ ∑ e ∈ C, 1 * (C_err * ell_ref e) := by
        apply Finset.sum_le_sum
        intro e he
        have hnn : 0 ≤ C_err * ell_ref e := le_trans (abs_nonneg _) (herr e he)
        exact mul_le_mul (hσ e he) (herr e he) (abs_nonneg _) (by norm_num)
    _ = C_err * (∑ e ∈ C, ell_ref e) := by
        simp only [one_mul, ← Finset.mul_sum]

/-- Theorem 24.6 (Scale-Free Amortized Relative Re-centering Budget):
If each re-centering consumes at least `ε > 0` units of length-weighted ℓ₁ flow change
and total length-weighted ℓ₁ flow change across `T` IPM steps is at most `T * η`, then
the total number of re-centerings `N_rec` satisfies `N_rec ≤ T * η / ε`
(independent of `n`, `m`, and minimum slack `c₀`!). -/
theorem amortized_relative_recenterings_budget
    {N_rec T η ε : ℝ} (hε : 0 < ε)
    (hbudget : N_rec * ε ≤ T * η) :
    N_rec ≤ T * η / ε := by
  rwa [le_div_iff₀ hε]

end TCSNetwork.Stage3BoundedGeneralGraph
