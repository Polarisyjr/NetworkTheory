import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

open BigOperators Finset Real

namespace TrackA_SignedIPPRComplete

/-!
# Track A Module 6 (Route B, Step 1): Complete Machine-Checked Proofs for Vertex-Split Signed-IPPR-EP
Closes the two subtle paper gaps remaining in Modules 4–5:
1. Leak-free vertex-split credit rule s0'(u1) = min(d1, s0(u) + d2) (fixing the (d2/d)*s0(u) credit
   leak found in Module 4's rule), with exact O(d2) ℓ_1-injection bound, Spine-Credit Domination
   induction, Cut-Projection Inequality (both vol(U) <= V/2 and vol(U) > V/2), and Split-Telescoping
   Pruned-Volume bound.
2. Full Symmetric Binary-Entropy Discrete Maximum-Principle proof of Perturbed Signed
   Lovász–Simonovits on ALL of (0, V) (fixing the v* > V/2 curvature gap of v*log(eV/v)).
-/

/-- Theorem A6.1 (Leak-Free Vertex-Split ℓ_1-Residual Injection Bound).
    With the leak-free credit rule s0_1 = min(d1, s0_u + d2) and s0_2 = d2 (where 0 <= s0_u <= d1 + d2),
    we have |s0_1 - (d1/d)*s0_u| <= 2*d2 and |s0_2 - (d2/d)*s0_u| <= d2, giving total ℓ_1-injection
    <= (3 + 2*(1 + 2*ε)/α) * d2. -/
theorem vsplit_noleak_l1_injection_bound
    (s0_u Δ_in d1 d2 α ε : ℝ)
    (hd1 : 0 < d1) (hd2 : 0 < d2) (hα_pos : 0 < α) (hα_le : α ≤ 1) (hε : 0 ≤ ε)
    (hs0_lo : 0 ≤ s0_u) (hs0_hi : s0_u ≤ d1 + d2)
    (hΔ : |Δ_in| ≤ (1 + 2 * ε) * d2) :
    let d := d1 + d2
    let s0_1 := min d1 (s0_u + d2)
    let s0_2 := d2
    |s0_1 - (d1 / d) * s0_u| + |s0_2 - (d2 / d) * s0_u| +
      2 * ((1 - α) / α) * |Δ_in| ≤ (3 + 2 * (1 + 2 * ε) / α) * d2 := by
  have hd : 0 < d1 + d2 := by linarith
  have hd_ne : d1 + d2 ≠ 0 := ne_of_gt hd
  have hfrac_le1 : s0_u / (d1 + d2) ≤ 1 := (div_le_one hd).mpr hs0_hi
  have hfrac_nonneg : 0 ≤ s0_u / (d1 + d2) := div_nonneg hs0_lo (le_of_lt hd)
  have h_split_s0 : (d1 / (d1 + d2)) * s0_u + (d2 / (d1 + d2)) * s0_u = s0_u := by
    field_simp [hd_ne]; ring
  have h1_le_d1 : (d1 / (d1 + d2)) * s0_u ≤ d1 := by
    have : (d1 / (d1 + d2)) * s0_u = d1 * (s0_u / (d1 + d2)) := by ring
    rw [this]
    calc d1 * (s0_u / (d1 + d2)) ≤ d1 * 1 := mul_le_mul_of_nonneg_left hfrac_le1 (le_of_lt hd1)
      _ = d1 := mul_one d1
  have h2_nonneg : 0 ≤ (d2 / (d1 + d2)) * s0_u := by
    have : (d2 / (d1 + d2)) * s0_u = d2 * (s0_u / (d1 + d2)) := by ring
    rw [this]; exact mul_nonneg (le_of_lt hd2) hfrac_nonneg
  have h2_le_d2 : (d2 / (d1 + d2)) * s0_u ≤ d2 := by
    have : (d2 / (d1 + d2)) * s0_u = d2 * (s0_u / (d1 + d2)) := by ring
    rw [this]
    calc d2 * (s0_u / (d1 + d2)) ≤ d2 * 1 := mul_le_mul_of_nonneg_left hfrac_le1 (le_of_lt hd2)
      _ = d2 := mul_one d2
  dsimp only
  have habs1 : |min d1 (s0_u + d2) - (d1 / (d1 + d2)) * s0_u| ≤ 2 * d2 := by
    rw [abs_le]
    constructor
    · have : (d1 / (d1 + d2)) * s0_u ≤ min d1 (s0_u + d2) :=
        le_min h1_le_d1 (by linarith)
      linarith
    · have : min d1 (s0_u + d2) ≤ s0_u + d2 := min_le_right _ _
      linarith
  have habs2 : |d2 - (d2 / (d1 + d2)) * s0_u| ≤ d2 := by
    rw [abs_le]
    constructor <;> linarith
  have h_coeff : 0 ≤ 2 * ((1 - α) / α) :=
    mul_nonneg (by norm_num) (div_nonneg (by linarith) (le_of_lt hα_pos))
  have h_term3 : 2 * ((1 - α) / α) * |Δ_in| ≤ (2 * (1 + 2 * ε) / α) * d2 := by
    calc 2 * ((1 - α) / α) * |Δ_in|
        ≤ 2 * ((1 - α) / α) * ((1 + 2 * ε) * d2) := mul_le_mul_of_nonneg_left hΔ h_coeff
      _ ≤ 2 * (1 / α) * ((1 + 2 * ε) * d2) := by
          apply mul_le_mul_of_nonneg_right _ (by nlinarith)
          apply mul_le_mul_of_nonneg_left _ (by norm_num)
          exact div_le_div_of_nonneg_right (by linarith) (le_of_lt hα_pos)
      _ = (2 * (1 + 2 * ε) / α) * d2 := by ring
  linarith

/-- Theorem A6.2 (Exact Inductive Step of the Spine-Credit Domination Invariant).
    When spine vertex u (degree d = d1 + d2, initial ancestor degree d0) splits into new spine u1
    (degree d1, surviving deleted count del1 <= del_u) and non-spine u2 (degree d2), the leak-free
    rule s0_1 = min(d1, s0_u + d2), s0_2 = d2 preserves:
      (a) s0_2 = d2 (100% saturated non-spine), and
      (b) s0_1 >= min(d1, del1 + (d0 - d1)) (zero credit leakage!). -/
theorem vsplit_spine_credit_domination_step
    (s0_u del_u del1 d0 d1 d2 : ℝ)
    (hd2 : 0 ≤ d2) (hdel : del1 ≤ del_u)
    (h_inv : min (d1 + d2) (del_u + (d0 - (d1 + d2))) ≤ s0_u) :
    min d1 (del1 + (d0 - d1)) ≤ min d1 (s0_u + d2) := by
  apply le_min (min_le_left _ _)
  rcases le_or_gt (d1 + d2) (del_u + (d0 - (d1 + d2))) with h | h
  · rw [min_eq_left h] at h_inv
    have : d1 ≤ s0_u + d2 := by linarith
    exact le_trans (min_le_left _ _) this
  · rw [min_eq_right (le_of_lt h)] at h_inv
    have : del1 + (d0 - d1) ≤ s0_u + d2 := by linarith
    exact le_trans (min_le_right _ _) this

/-- Theorem A6.3 (Adaptive Vertex-Split Cut-Projection Inequality — Both vol(U) <= V/2 & > V/2!).
    For any surviving set A = A_spine ⊔ A_sat with vol(A) <= V_tot/2, projected ancestor set U with
    vol_X0(U) = vol_spine + Δ_split:
    - s0_spine >= del_spine + Δ_split (from unsaturated spine invariant A6.2),
    - s0_sat = vol_sat (saturated vertices),
    - |∂_X0(U)| <= Δ_split + del_spine + |∂_alive(A)| + s0_sat,
    - |∂_X0(U)| >= φ * min(vol_X0(U), V_tot - vol_X0(U)) (φ-expansion of X_0).
    Then in BOTH cases (vol_X0(U) <= V_tot/2 and vol_X0(U) > V_tot/2):
      φ * (vol_spine + vol_sat) <= (1 + φ) * (s0_spine + s0_sat) + bd_alive! -/
theorem vsplit_cut_projection_inequality
    (vol_spine vol_sat Δ_split del_spine s0_spine s0_sat bd_X0 bd_alive V_tot φ : ℝ)
    (hφ : 0 ≤ φ)
    (h_half : vol_spine + vol_sat ≤ V_tot / 2)
    (h_sat_nn : 0 ≤ vol_sat) (h_del_nn : 0 ≤ del_spine) (h_Δ_nn : 0 ≤ Δ_split)
    (h_s0_spine : del_spine + Δ_split ≤ s0_spine)
    (h_s0_sat : s0_sat = vol_sat)
    (h_bd_proj : bd_X0 ≤ Δ_split + del_spine + bd_alive + s0_sat)
    (h_exp : φ * min (vol_spine + Δ_split) (V_tot - (vol_spine + Δ_split)) ≤ bd_X0) :
    φ * (vol_spine + vol_sat) ≤ (1 + φ) * (s0_spine + s0_sat) + bd_alive := by
  have h_bd_s0 : bd_X0 ≤ s0_spine + s0_sat + bd_alive := by linarith
  have h_s0_sp_nn : 0 ≤ s0_spine := by linarith
  rcases le_or_gt (vol_spine + Δ_split) (V_tot - (vol_spine + Δ_split)) with h | h
  · rw [min_eq_left h] at h_exp
    have h1 : φ * vol_spine ≤ bd_X0 := by nlinarith
    nlinarith
  · rw [min_eq_right (le_of_lt h)] at h_exp
    have h_v : vol_spine ≤ V_tot - vol_spine := by linarith
    have h1 : φ * vol_spine ≤ bd_X0 + φ * Δ_split := by nlinarith
    have h2 : φ * Δ_split ≤ φ * s0_spine := by nlinarith
    nlinarith

/-- Theorem A6.4 (Split-Telescoping Pruned-Volume Bound).
    Under k_del real edge deletions and total smaller-half split degree sum_d2, if the union P
    of pruned cuts (each with |∂(P_j)| <= (φ/4) vol(P_j)) satisfies vol(P) <= V_tot/2 and
    φ * vol(P) <= 2*k_del + 4*sum_d2 + (φ/4)*vol(P), then vol(P) <= (4/(3*φ)) * (2*k_del + 4*sum_d2). -/
theorem vsplit_telescoping_pruned_volume
    (vol_P k_del sum_d2 φ : ℝ)
    (hφ : 0 < φ)
    (h_tel : φ * vol_P ≤ 2 * k_del + 4 * sum_d2 + (φ / 4) * vol_P) :
    vol_P ≤ (4 / (3 * φ)) * (2 * k_del + 4 * sum_d2) := by
  have h34 : (3 * φ / 4) * vol_P ≤ 2 * k_del + 4 * sum_d2 := by linarith
  have h_pos : 0 < 3 * φ := by linarith
  have h_mul : 0 < 4 / (3 * φ) := div_pos (by norm_num) h_pos
  have h_step := mul_le_mul_of_nonneg_left h34 (le_of_lt h_mul)
  have h_cancel : (4 / (3 * φ)) * ((3 * φ / 4) * vol_P) = vol_P := by
    field_simp [ne_of_gt hφ]; ring
  linarith

/-- Theorem A6.5 (Symmetric Computed-Prefix Curve Perturbation on ALL of (0, V)).
    For two subsets S_j and S_ex of the SAME volume v, let D+ = S_j \ S_ex and D- = S_ex \ S_j,
    so vol(D+) = vol(D-) <= min(v, V - v). If p(S_j) >= p(S_ex) and |p(D±) - p_exact(D±)| <= ε*vol(D±),
    then p_exact(S_j) >= p_exact(S_ex) - 2 * ε * min(v, V - v)! -/
theorem sym_prefix_curve_perturbation
    (p_Dp p_Dm p_ex_Dp p_ex_Dm p_ex_Sj p_ex_Sex vol_D v V ε : ℝ)
    (hε : 0 ≤ ε)
    (h_volD : vol_D ≤ min v (V - v))
    (h_diff_ex : p_ex_Sj - p_ex_Sex = p_ex_Dp - p_ex_Dm)
    (h_max : p_Dm ≤ p_Dp)
    (h_err_p : |p_Dp - p_ex_Dp| ≤ ε * vol_D)
    (h_err_m : |p_Dm - p_ex_Dm| ≤ ε * vol_D) :
    p_ex_Sex - 2 * ε * min v (V - v) ≤ p_ex_Sj := by
  have h1 := abs_le.mp h_err_p
  have h2 := abs_le.mp h_err_m
  have h3 : 2 * ε * vol_D ≤ 2 * ε * min v (V - v) := by nlinarith
  linarith

/-- Helper: Exact second-difference curvature of h(x) = x * log(V / x) at x > 0 with step ψ*x.
    For ψ ∈ [0, 1/4], h(x) - (h(x - ψ*x) + h(x + ψ*x)) / 2 >= (ψ^2 / 4) * x. -/
lemma single_entropy_second_diff
    (x V ψ : ℝ) (hx : 0 < x) (hV : 0 < V) (hψ0 : 0 ≤ ψ) (hψ14 : ψ ≤ 1 / 4) :
    (ψ ^ 2 / 4) * x ≤
      x * Real.log (V / x) -
        ((x - ψ * x) * Real.log (V / (x - ψ * x)) +
         (x + ψ * x) * Real.log (V / (x + ψ * x))) / 2 := by
  have h1m : 0 < 1 - ψ := by linarith
  have h1p : 0 < 1 + ψ := by linarith
  have h1sq : 0 < 1 - ψ ^ 2 := by nlinarith
  have hxm : 0 < x - ψ * x := by nlinarith
  have hxp : 0 < x + ψ * x := by nlinarith
  -- Identity: RHS = (x / 2) * ((1 - ψ) * log(1 - ψ) + (1 + ψ) * log(1 + ψ))
  have h_rhs :
      x * Real.log (V / x) -
        ((x - ψ * x) * Real.log (V / (x - ψ * x)) +
         (x + ψ * x) * Real.log (V / (x + ψ * x))) / 2 =
      (x / 2) * ((1 - ψ) * Real.log (1 - ψ) + (1 + ψ) * Real.log (1 + ψ)) := by
    have hm_eq : x - ψ * x = x * (1 - ψ) := by ring
    have hp_eq : x + ψ * x = x * (1 + ψ) := by ring
    rw [hm_eq, hp_eq,
        Real.log_div (ne_of_gt hV) (ne_of_gt hx),
        Real.log_div (ne_of_gt hV) (ne_of_gt (mul_pos hx h1m)),
        Real.log_div (ne_of_gt hV) (ne_of_gt (mul_pos hx h1p)),
        Real.log_mul (ne_of_gt hx) (ne_of_gt h1m),
        Real.log_mul (ne_of_gt hx) (ne_of_gt h1p)]
    ring
  rw [h_rhs]
  -- Reuse elementary bound: (1 - ψ)*log(1 - ψ) + (1 + ψ)*log(1 + ψ) >= ψ^2 / 2
  have h_ent : ψ ^ 2 / 2 ≤ (1 - ψ) * Real.log (1 - ψ) + (1 + ψ) * Real.log (1 + ψ) := by
    have h_prod : (1 - ψ) * (1 + ψ) = 1 - ψ ^ 2 := by ring
    have h_id : (1 - ψ) * Real.log (1 - ψ) + (1 + ψ) * Real.log (1 + ψ) =
                Real.log (1 - ψ ^ 2) + ψ * Real.log ((1 + ψ) / (1 - ψ)) := by
      rw [← h_prod, Real.log_mul (ne_of_gt h1m) (ne_of_gt h1p),
          Real.log_div (ne_of_gt h1p) (ne_of_gt h1m)]
      ring
    rw [h_id]
    have hb1 : -(ψ ^ 2 / (1 - ψ ^ 2)) ≤ Real.log (1 - ψ ^ 2) := by
      have hlog := Real.log_le_sub_one_of_pos (inv_pos.mpr h1sq)
      rw [Real.log_inv] at hlog
      have h_alg : (1 - ψ ^ 2)⁻¹ - 1 = ψ ^ 2 / (1 - ψ ^ 2) := by field_simp [ne_of_gt h1sq]
      linarith
    have hb2 : 2 * ψ / (1 + ψ) ≤ Real.log ((1 + ψ) / (1 - ψ)) := by
      have hlog := Real.log_le_sub_one_of_pos (div_pos h1m h1p)
      have hflip : Real.log ((1 - ψ) / (1 + ψ)) = -Real.log ((1 + ψ) / (1 - ψ)) := by
        rw [Real.log_div (ne_of_gt h1m) (ne_of_gt h1p),
            Real.log_div (ne_of_gt h1p) (ne_of_gt h1m)]
        ring
      have h_alg : (1 - ψ) / (1 + ψ) - 1 = -(2 * ψ / (1 + ψ)) := by
        field_simp [ne_of_gt h1p]; ring
      linarith
    have h_mul2 := mul_le_mul_of_nonneg_left hb2 hψ0
    have h_diff : -(ψ ^ 2 / (1 - ψ ^ 2)) + ψ * (2 * ψ / (1 + ψ)) - ψ ^ 2 / 2 =
                  ψ ^ 2 * (1 - 4 * ψ + ψ ^ 2) / (2 * (1 - ψ ^ 2)) := by
      field_simp [ne_of_gt h1sq, ne_of_gt h1p, ne_of_gt h1m]; ring
    have h_nn : 0 ≤ ψ ^ 2 * (1 - 4 * ψ + ψ ^ 2) / (2 * (1 - ψ ^ 2)) :=
      div_nonneg (by nlinarith) (by linarith)
    linarith
  nlinarith

/-- Helper: Non-negativity of second-difference of concave h(x) = x * log(V / x) for any step Δ ∈ [0, x). -/
lemma single_entropy_concave_step
    (x Δ V : ℝ) (hx : 0 < x) (hV : 0 < V) (hΔ0 : 0 ≤ Δ) (hΔx : Δ < x) :
    0 ≤ x * Real.log (V / x) -
      ((x - Δ) * Real.log (V / (x - Δ)) + (x + Δ) * Real.log (V / (x + Δ))) / 2 := by
  have hxm : 0 < x - Δ := by linarith
  have hxp : 0 < x + Δ := by linarith
  have h_id :
      x * Real.log (V / x) -
        ((x - Δ) * Real.log (V / (x - Δ)) + (x + Δ) * Real.log (V / (x + Δ))) / 2 =
      ((x - Δ) * Real.log ((x - Δ) / x) + (x + Δ) * Real.log ((x + Δ) / x)) / 2 := by
    rw [Real.log_div (ne_of_gt hV) (ne_of_gt hx),
        Real.log_div (ne_of_gt hV) (ne_of_gt hxm),
        Real.log_div (ne_of_gt hV) (ne_of_gt hxp),
        Real.log_div (ne_of_gt hxm) (ne_of_gt hx),
        Real.log_div (ne_of_gt hxp) (ne_of_gt hx)]
    ring
  rw [h_id]
  -- Apply log(u) <= u - 1 to u = x/(x - Δ) and u = x/(x + Δ):
  -- -log((x - Δ)/x) <= x/(x - Δ) - 1 = Δ/(x - Δ) => (x - Δ)*log((x - Δ)/x) >= -Δ
  -- -log((x + Δ)/x) <= x/(x + Δ) - 1 = -Δ/(x + Δ) => (x + Δ)*log((x + Δ)/x) >= Δ
  have hb1 : -Δ ≤ (x - Δ) * Real.log ((x - Δ) / x) := by
    have hlog := Real.log_le_sub_one_of_pos (div_pos hx hxm)
    have hflip : Real.log (x / (x - Δ)) = -Real.log ((x - Δ) / x) := by
      rw [Real.log_div (ne_of_gt hx) (ne_of_gt hxm),
          Real.log_div (ne_of_gt hxm) (ne_of_gt hx)]; ring
    have hmul := mul_le_mul_of_nonneg_left hlog (le_of_lt hxm)
    rw [hflip] at hmul
    have h_alg : (x - Δ) * (x / (x - Δ) - 1) = Δ := by field_simp [ne_of_gt hxm]
    linarith
  have hb2 : Δ ≤ (x + Δ) * Real.log ((x + Δ) / x) := by
    have hlog := Real.log_le_sub_one_of_pos (div_pos hx hxp)
    have hflip : Real.log (x / (x + Δ)) = -Real.log ((x + Δ) / x) := by
      rw [Real.log_div (ne_of_gt hx) (ne_of_gt hxp),
          Real.log_div (ne_of_gt hxp) (ne_of_gt hx)]; ring
    have hmul := mul_le_mul_of_nonneg_left hlog (le_of_lt hxp)
    rw [hflip] at hmul
    have h_alg : (x + Δ) * (x / (x + Δ) - 1) = -Δ := by field_simp [ne_of_gt hxp]; ring
    linarith
  linarith

/-- Symmetric Binary-Entropy Barrier Function f_sym(v) = v*log(V/v) + (V - v)*log(V/(V - v)). -/
noncomputable def f_sym (V v : ℝ) : ℝ :=
  v * Real.log (V / v) + (V - v) * Real.log (V / (V - v))

/-- Theorem A6.6 (Exact Curvature of f_sym on ALL of (0, V) — Fixes v* > V/2 Gap!).
    For EVERY v ∈ (0, V) and Δ = ψ * min(v, V - v) with ψ ∈ [0, 1/4]:
      f_sym(V, v) - (f_sym(V, v - Δ) + f_sym(V, v + Δ)) / 2 >= (ψ^2 / 4) * min(v, V - v). -/
theorem sym_entropy_barrier_curvature
    (V v ψ : ℝ) (hv0 : 0 < v) (hvV : v < V) (hψ0 : 0 ≤ ψ) (hψ14 : ψ ≤ 1 / 4) :
    let vbar := min v (V - v)
    let Δ := ψ * vbar
    (ψ ^ 2 / 4) * vbar ≤ f_sym V v - (f_sym V (v - Δ) + f_sym V (v + Δ)) / 2 := by
  have hV : 0 < V := by linarith
  have hVv : 0 < V - v := by linarith
  dsimp only [f_sym]
  rcases le_or_gt v (V - v) with hle | hgt
  · rw [min_eq_left hle]
    have h1 := single_entropy_second_diff v V ψ hv0 hV hψ0 hψ14
    have hΔ0 : 0 ≤ ψ * v := mul_nonneg hψ0 (le_of_lt hv0)
    have hΔlt : ψ * v < V - v := by nlinarith
    have h2 := single_entropy_concave_step (V - v) (ψ * v) V hVv hV hΔ0 hΔlt
    have h_rew1 : V - (v - ψ * v) = (V - v) + ψ * v := by ring
    have h_rew2 : V - (v + ψ * v) = (V - v) - ψ * v := by ring
    rw [h_rew1, h_rew2]
    linarith
  · rw [min_eq_right (le_of_lt hgt)]
    have h1 := single_entropy_second_diff (V - v) V ψ hVv hV hψ0 hψ14
    have hΔ0 : 0 ≤ ψ * (V - v) := mul_nonneg hψ0 (le_of_lt hVv)
    have hΔlt : ψ * (V - v) < v := by nlinarith
    have h2 := single_entropy_concave_step v (ψ * (V - v)) V hv0 hV hΔ0 hΔlt
    have h_rew1 : V - (v - ψ * (V - v)) = (V - v) + ψ * (V - v) := by ring
    have h_rew2 : V - (v + ψ * (V - v)) = (V - v) - ψ * (V - v) := by ring
    rw [h_rew1, h_rew2]
    linarith

/-- Theorem A6.7 (Exact Upper Bound f_sym(V, v) <= v * log(e * V / v) and Non-Negativity).
    For all v ∈ (0, V): 0 <= f_sym(V, v) <= v * log(e * V / v). -/
theorem sym_entropy_barrier_bounds
    (V v : ℝ) (hv0 : 0 < v) (hvV : v < V) :
    0 ≤ f_sym V v ∧ f_sym V v ≤ v * Real.log (Real.exp 1 * V / v) := by
  have hV : 0 < V := by linarith
  have hVv : 0 < V - v := by linarith
  dsimp only [f_sym]
  constructor
  · have h1 : 0 ≤ Real.log (V / v) := Real.log_nonneg ((one_le_div hv0).mpr (le_of_lt hvV))
    have h2 : 0 ≤ Real.log (V / (V - v)) := Real.log_nonneg ((one_le_div hVv).mpr (by linarith))
    nlinarith
  · have hlog_comp : (V - v) * Real.log (V / (V - v)) ≤ v := by
      have hlog := Real.log_le_sub_one_of_pos (div_pos hV hVv)
      have hmul := mul_le_mul_of_nonneg_left hlog (le_of_lt hVv)
      have h_alg : (V - v) * (V / (V - v) - 1) = v := by field_simp [ne_of_gt hVv]
      linarith
    have h_exp : Real.log (Real.exp 1 * V / v) = 1 + Real.log (V / v) := by
      rw [mul_div_assoc, Real.log_mul (ne_of_gt (Real.exp_pos 1)) (ne_of_gt (div_pos hV hv0)),
          Real.log_exp]
    rw [h_exp]
    linarith

/-- Theorem A6.8 (Complete Discrete Maximum Principle for Perturbed Signed Lovász–Simonovits).
    Let H_sym(v) = (M_tot/V)*v + C * f_sym(V, v) with C = 12*α/ψ^2, α ∈ (0, 1/2], ε <= α/4,
    ψ ∈ (0, 1/4], 0 <= M_tot <= V.
    Suppose the global maximum δ = I_exact(v*) - H_sym(v*) > 0 is attained at v* ∈ (0, V),
    where the computed prefix S_j (volume v*) satisfies:
    1. Symmetric perturbation: I_exact(v*) - 2*ε*vbar <= p_exact_Sj,
    2. Fixed point + LS mixing with conductance > ψ:
       p_exact_Sj <= α * s0_Sj + (1 - α) * ((H_sym(v* - Δ) + H_sym(v* + Δ))/2 + δ),
    3. Source bounds: s0_Sj <= v* and s0_Sj <= M_tot.
    Then False! (Hence I_exact(v) <= H_sym(v) for ALL v ∈ [0, V]!) -/
theorem discrete_max_principle_perturbed_ls
    (V v_star M_tot s0_Sj p_ex_Sj I_ex_star δ α ε ψ : ℝ)
    (hv0 : 0 < v_star) (hvV : v_star < V)
    (hM0 : 0 ≤ M_tot) (hMV : M_tot ≤ V)
    (hα0 : 0 < α) (hα_half : α ≤ 1 / 2)
    (hε_ub : ε ≤ α / 4)
    (hψ0 : 0 < ψ) (hψ14 : ψ ≤ 1 / 4)
    (hδ : 0 < δ)
    (hs0_v : s0_Sj ≤ v_star) (hs0_M : s0_Sj ≤ M_tot)
    (h_att : I_ex_star = (M_tot / V) * v_star + (12 * α / ψ ^ 2) * f_sym V v_star + δ)
    (h_pert : I_ex_star - 2 * ε * min v_star (V - v_star) ≤ p_ex_Sj)
    (h_ls :
      let C := 12 * α / ψ ^ 2
      let Δ := ψ * min v_star (V - v_star)
      let Hm := (M_tot / V) * (v_star - Δ) + C * f_sym V (v_star - Δ)
      let Hp := (M_tot / V) * (v_star + Δ) + C * f_sym V (v_star + Δ)
      p_ex_Sj ≤ α * s0_Sj + (1 - α) * ((Hm + Hp) / 2 + δ)) :
    False := by
  have hV : 0 < V := by linarith
  have hvbar_pos : 0 < min v_star (V - v_star) := lt_min hv0 (by linarith)
  set vbar := min v_star (V - v_star)
  set C := 12 * α / ψ ^ 2
  set Δ := ψ * vbar
  set F0 := f_sym V v_star
  set Fm := f_sym V (v_star - Δ)
  set Fp := f_sym V (v_star + Δ)
  set Lin := (M_tot / V) * v_star
  have hC_pos : 0 < C := div_pos (by linarith) (sq_pos_of_pos hψ0)
  -- Step 1: Curvature lower bound from Thm A6.6
  have h_curv : (ψ ^ 2 / 4) * vbar ≤ F0 - (Fm + Fp) / 2 :=
    sym_entropy_barrier_curvature V v_star ψ hv0 hvV (le_of_lt hψ0) hψ14
  have h_curv_C : (3 * α) * vbar ≤ C * (F0 - (Fm + Fp) / 2) := by
    have hmul := mul_le_mul_of_nonneg_left h_curv (le_of_lt hC_pos)
    have h_alg : C * ((ψ ^ 2 / 4) * vbar) = (3 * α) * vbar := by
      dsimp only [C]; field_simp [ne_of_gt hψ0]; ring
    linarith
  -- Step 2: Symmetric source excess s0_Sj - Lin <= vbar
  have h_src_excess : s0_Sj - Lin ≤ vbar := by
    apply le_min
    · have : 0 ≤ Lin := mul_nonneg (div_nonneg hM0 (le_of_lt hV)) (le_of_lt hv0)
      linarith
    · have hM_div : M_tot / V ≤ 1 := (div_le_one hV).mpr hMV
      have h_id : M_tot - Lin = (M_tot / V) * (V - v_star) := by
        dsimp only [Lin]; field_simp [ne_of_gt hV]; ring
      have h_le : (M_tot / V) * (V - v_star) ≤ 1 * (V - v_star) :=
        mul_le_mul_of_nonneg_right hM_div (by linarith)
      linarith
  -- Step 3: F0 >= 0 from Thm A6.7
  have hf_nn : 0 ≤ F0 := (sym_entropy_barrier_bounds V v_star hv0 hvV).1
  -- Step 4: Combine fixed-point + perturbation + curvature -> (3/2)*α*vbar + α*δ <= (3/2)*α*vbar -> False!
  have h_lin_avg :
      ((M_tot / V) * (v_star - Δ) + (M_tot / V) * (v_star + Δ)) / 2 = Lin := by
    dsimp only [Lin]; ring
  have h_ls_clean : p_ex_Sj ≤ α * s0_Sj + (1 - α) * (Lin + C * ((Fm + Fp) / 2) + δ) := by
    dsimp only at h_ls
    have h_eq : (((M_tot / V) * (v_star - Δ) + C * Fm) +
                 ((M_tot / V) * (v_star + Δ) + C * Fp)) / 2 =
                Lin + C * ((Fm + Fp) / 2) := by
      linarith [h_lin_avg]
    change p_ex_Sj ≤ α * s0_Sj +
      (1 - α) * ((((M_tot / V) * (v_star - Δ) + C * Fm) +
                  ((M_tot / V) * (v_star + Δ) + C * Fp)) / 2 + δ) at h_ls
    rw [h_eq] at h_ls
    exact h_ls
  have h_curv_1m : (3 / 2 * α) * vbar ≤ (1 - α) * (C * (F0 - (Fm + Fp) / 2)) := by
    have h1m : (1 : ℝ) / 2 ≤ 1 - α := by linarith
    have h3nn : 0 ≤ (3 * α) * vbar := mul_nonneg (by linarith) (le_of_lt hvbar_pos)
    have hstep1 := mul_le_mul_of_nonneg_left h_curv_C (by linarith : 0 ≤ 1 - α)
    have hstep2 := mul_le_mul_of_nonneg_right h1m h3nn
    linarith
  have h_eps_term : 2 * ε * vbar ≤ (α / 2) * vbar := by
    have := mul_le_mul_of_nonneg_right hε_ub (le_of_lt hvbar_pos)
    linarith
  have h_f_term : 0 ≤ α * (C * F0) := mul_nonneg (le_of_lt hα0) (mul_nonneg (le_of_lt hC_pos) hf_nn)
  have h_src_mul : α * (s0_Sj - Lin) ≤ α * vbar := mul_le_mul_of_nonneg_left h_src_excess (le_of_lt hα0)
  have h_αδ : 0 < α * δ := mul_pos hα0 hδ
  have h_expand :
      α * (Lin + C * F0 + δ) + (1 - α) * (C * (F0 - (Fm + Fp) / 2))
      = (Lin + C * F0 + δ) - (1 - α) * (Lin + C * ((Fm + Fp) / 2) + δ) := by ring
  linarith

end TrackA_SignedIPPRComplete
