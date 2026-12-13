import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

open BigOperators Finset Real

namespace TrackA_TruncatedDyadicSweep

/-!
# Track A Module 9: Complete Large-to-Small Induction for Truncated Dyadic Volume-Scale Sweep
Closes the final proof gap in Vertex-Split Signed-IPPR-EP (flagged in external review Point 3):
1. `truncated_sweep_l1_drift_step`: Tightened trigger Δ_k <= (φ*α / (600 * L_sc)) * 2^k bounds
   between-sweep curve drift + volume-shrinkage shift on [2^{k-1}, 2^k] by <= (0.015 / L_sc) * φ * v.
2. `truncated_sweep_upper_region_budget`: Large-to-small induction budget η_s = (L_sc - s)*(0.015/L_sc)
   satisfies η_k + η_step <= η_s for all k >= s + 1 and 0 <= η_s <= 0.015.
3. `truncated_sweep_giant_vertex_curvature_regime1`: Subcase 2b Regime (i) (v1 >= (3/4)*v*, v2 >= 2*v*):
   (1 - θ) * (ψ^2 / 4) * v1 >= (ψ^2 / 8) * v* with ZERO mixing assumption at v2!
4. `truncated_sweep_giant_vertex_jensen_regime2`: Subcase 2b Regime (ii) (v1 <= (3/4)*v*, v2 >= 2*v*):
   exact elementary entropy gap (3/5)*log(3/4) + (2/5)*log(2) = (1/5)*log(27/16) >= 11/135 >= ψ^2/8
   for all ψ ∈ [0, 1/4] (ZERO calculus!).
5. `truncated_sweep_lifted_max_principle`: Full Discrete Maximum Principle with lifted barrier
   H_η(v) = (M_tot/V + η*φ)*v + C*f_sym(V, v) (C = 24*α/ψ^2, η >= 0) on (0, 2^s), covering BOTH
   normal prefixes (v2 <= 2^{s+1}) and giant-vertex boundary prefixes (v2 > 2^{s+1}).
6. `truncated_sweep_lifted_trapped_contradiction`: Exact contradiction at trapped cut A with η <= 0.015:
   0.625*φ*v_A <= (0.125 + 0.015 + 0.480)*φ*v_A = 0.620*φ*v_A -> False!
-/

/-- Theorem A9.1 (Between-Sweep ℓ_1-Drift + Volume-Shrinkage Bound).
    With trigger Δ_k <= (φ*α / (600 * L_sc)) * pow2k and 0 <= pow2k / 2 <= v, total curve drift
    (4/α)*Δ_k + (1/10000)*(φ/L_sc)*v <= (15 / (1000 * L_sc)) * φ * v! -/
theorem truncated_sweep_l1_drift_step
    (Δ_k v pow2k φ α L_sc : ℝ)
    (hφ : 0 ≤ φ) (hα : 0 < α) (hL : 0 < L_sc) (hv0 : 0 ≤ v)
    (hv_lb : pow2k / 2 ≤ v)
    (hΔ : Δ_k ≤ (φ * α / (600 * L_sc)) * pow2k) :
    (4 / α) * Δ_k + (1 / 10000) * (φ / L_sc) * v ≤ (15 / (1000 * L_sc)) * φ * v := by
  have h1 : (4 / α) * Δ_k ≤ (4 / α) * ((φ * α / (600 * L_sc)) * pow2k) :=
    mul_le_mul_of_nonneg_left hΔ (by positivity)
  have h_alg : (4 / α) * ((φ * α / (600 * L_sc)) * pow2k) =
               (4 / (300 * L_sc)) * φ * (pow2k / 2) := by
    field_simp [ne_of_gt hα, ne_of_gt hL]; ring
  have h2 : (4 / (300 * L_sc)) * φ * (pow2k / 2) ≤ (4 / (300 * L_sc)) * φ * v :=
    mul_le_mul_of_nonneg_left hv_lb (by positivity)
  have h_diff : (15 / (1000 * L_sc)) * φ * v -
                ((4 / (300 * L_sc)) * φ * v + (1 / 10000) * (φ / L_sc) * v) =
                (47 / (30000 * L_sc)) * φ * v := by
    field_simp [ne_of_gt hL]; ring
  have h_nn : 0 ≤ (47 / (30000 * L_sc)) * φ * v := by positivity
  linarith

/-- Theorem A9.2 (Large-to-Small Inductive Drift Budget).
    Setting η(s) = ((L_sc - s) / L_sc) * (15/1000) and η_step = (15 / 1000) / L_sc,
    for every 0 <= s < k <= L_sc: η(k) + η_step <= η(s) and 0 <= η(s) <= 15/1000. -/
theorem truncated_sweep_upper_region_budget
    (s k L_sc : ℝ) (hL : 0 < L_sc) (hs0 : 0 ≤ s) (hsk : s + 1 ≤ k) (hkL : k ≤ L_sc) :
    let η_step := (15 / 1000) / L_sc
    let η_k := (L_sc - k) * η_step
    let η_s := (L_sc - s) * η_step
    η_k + η_step ≤ η_s ∧ 0 ≤ η_s ∧ η_s ≤ 15 / 1000 := by
  dsimp only
  have hstep_pos : 0 < (15 / 1000) / L_sc := div_pos (by norm_num) hL
  refine ⟨?_, ?_, ?_⟩
  · have : (L_sc - k) * ((15 / 1000) / L_sc) + (15 / 1000) / L_sc =
           (L_sc - k + 1) * ((15 / 1000) / L_sc) := by ring
    rw [this]
    exact mul_le_mul_of_nonneg_right (by linarith) (le_of_lt hstep_pos)
  · exact mul_nonneg (by linarith) (le_of_lt hstep_pos)
  · have h_le : L_sc - s ≤ L_sc := by linarith
    have hmul := mul_le_mul_of_nonneg_right h_le (le_of_lt hstep_pos)
    have h_alg : L_sc * ((15 / 1000) / L_sc) = 15 / 1000 := by field_simp [ne_of_gt hL]; ring
    linarith

/-- Theorem A9.3 (Subcase 2b Regime (i): Giant-Vertex Crossing with v1 >= (3/4)*v* and v2 >= 2*v*).
    If v* = (1 - θ)*v1 + θ*v2 with (3/4)*v* <= v1 <= v* and 2*v* <= v2 (0 < v*),
    then 1 - θ >= 4/5 and (1 - θ) * (ψ^2 / 4) * v1 >= (ψ^2 / 8) * v* (ZERO mixing needed at v2!). -/
theorem truncated_sweep_giant_vertex_curvature_regime1
    (v_star v1 v2 θ ψ : ℝ)
    (hv : 0 < v_star) (h1_lb : (3 / 4) * v_star ≤ v1) (h1_ub : v1 ≤ v_star)
    (h2_lb : 2 * v_star ≤ v2)
    (h_conv : v_star = (1 - θ) * v1 + θ * v2) :
    (ψ ^ 2 / 8) * v_star ≤ (1 - θ) * ((ψ ^ 2 / 4) * v1) := by
  have h_den : 0 < v2 - v1 := by linarith
  have h_1mθ_eq : 1 - θ = (v2 - v_star) / (v2 - v1) := by
    have : (1 - θ) * (v2 - v1) = v2 - v_star := by linarith
    exact eq_div_of_mul_eq (ne_of_gt h_den) this
  have h_1mθ_lb : 4 / 5 ≤ 1 - θ := by
    rw [h_1mθ_eq, le_div_iff₀ h_den]
    linarith
  have hv1_nn : 0 ≤ v1 := by linarith
  have hψ2_nn : 0 ≤ ψ ^ 2 := sq_nonneg ψ
  have h_step1 : (4 / 5) * ((ψ ^ 2 / 4) * v1) ≤ (1 - θ) * ((ψ ^ 2 / 4) * v1) :=
    mul_le_mul_of_nonneg_right h_1mθ_lb (by positivity)
  have h_step2 : (4 / 5) * ((ψ ^ 2 / 4) * ((3 / 4) * v_star)) ≤ (4 / 5) * ((ψ ^ 2 / 4) * v1) :=
    mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h1_lb (by positivity)) (by norm_num)
  have h_alg : (4 / 5) * ((ψ ^ 2 / 4) * ((3 / 4) * v_star)) = (3 / 20) * (ψ ^ 2 * v_star) := by ring
  have h_cmp : (ψ ^ 2 / 8) * v_star ≤ (3 / 20) * (ψ ^ 2 * v_star) := by nlinarith
  linarith

/-- Theorem A9.4 (Subcase 2b Regime (ii): Exact Elementary Jensen Entropy Gap on [(3/4)*v*, 2*v*]).
    For h(x) = x * log(V / x) at v* = (4/5)*((3/4)*v*) + (1/5)*(2*v*):
      h(v*) - ((4/5)*h((3/4)*v*) + (1/5)*h(2*v*)) = (1/5)*log(27/16)*v* >= (11/135)*v* >= (ψ^2/8)*v*
    for ALL ψ ∈ [0, 1/4]! (10.4x margin, zero calculus!) -/
theorem truncated_sweep_giant_vertex_jensen_regime2
    (V v_star ψ : ℝ) (hv : 0 < v_star) (hV : 0 < V) (hψ0 : 0 ≤ ψ) (hψ14 : ψ ≤ 1 / 4) :
    (ψ ^ 2 / 8) * v_star ≤
      v_star * Real.log (V / v_star) -
        ((4 / 5) * (((3 / 4) * v_star) * Real.log (V / ((3 / 4) * v_star))) +
         (1 / 5) * ((2 * v_star) * Real.log (V / (2 * v_star)))) := by
  have h34 : (0 : ℝ) < 3 / 4 := by norm_num
  have h2 : (0 : ℝ) < 2 := by norm_num
  have h_id :
      v_star * Real.log (V / v_star) -
        ((4 / 5) * (((3 / 4) * v_star) * Real.log (V / ((3 / 4) * v_star))) +
         (1 / 5) * ((2 * v_star) * Real.log (V / (2 * v_star)))) =
      v_star * ((3 / 5) * Real.log (3 / 4) + (2 / 5) * Real.log 2) := by
    rw [Real.log_div (ne_of_gt hV) (ne_of_gt hv),
        Real.log_div (ne_of_gt hV) (ne_of_gt (mul_pos h34 hv)),
        Real.log_div (ne_of_gt hV) (ne_of_gt (mul_pos h2 hv)),
        Real.log_mul (ne_of_gt h34) (ne_of_gt hv),
        Real.log_mul (ne_of_gt h2) (ne_of_gt hv)]
    ring
  rw [h_id]
  -- Elementary bound: (3/5)*log(3/4) + (2/5)*log(2) = -(1/5)*log(16/27) >= 11/135
  have h_log_id : (3 / 5 : ℝ) * Real.log (3 / 4) + (2 / 5) * Real.log 2 =
                  -(1 / 5) * Real.log (16 / 27) := by
    have h34_eq : Real.log (3 / 4 : ℝ) = Real.log 3 - 2 * Real.log 2 := by
      rw [Real.log_div (by norm_num) (by norm_num)]
      have h4 : (4 : ℝ) = 2 * 2 := by norm_num
      rw [h4, Real.log_mul (by norm_num) (by norm_num)]; ring
    have h1627_eq : Real.log (16 / 27 : ℝ) = 4 * Real.log 2 - 3 * Real.log 3 := by
      rw [Real.log_div (by norm_num) (by norm_num)]
      have h16 : (16 : ℝ) = 2 * (2 * (2 * 2)) := by norm_num
      have h27 : (27 : ℝ) = 3 * (3 * 3) := by norm_num
      rw [h16, h27,
          Real.log_mul (by norm_num) (by norm_num),
          Real.log_mul (by norm_num) (by norm_num),
          Real.log_mul (by norm_num) (by norm_num),
          Real.log_mul (by norm_num) (by norm_num),
          Real.log_mul (by norm_num) (by norm_num)]
      ring
    linarith
  rw [h_log_id]
  have hlog_ub : Real.log (16 / 27 : ℝ) ≤ (16 / 27 : ℝ) - 1 :=
    Real.log_le_sub_one_of_pos (by norm_num)
  have h_const : ψ ^ 2 / 8 ≤ -(1 / 5) * Real.log (16 / 27 : ℝ) := by
    have h1 : ψ ^ 2 / 8 ≤ 1 / 128 := by nlinarith
    have h2 : (11 / 135 : ℝ) ≤ -(1 / 5) * Real.log (16 / 27 : ℝ) := by linarith
    linarith
  nlinarith

/-- Theorem A9.5 (Lifted-Barrier Truncated Discrete Maximum Principle on (0, 2^s)).
    For ANY lifted barrier H_η(v) = (M_tot/V + η*φ)*v + C*f_sym(V, v) with C = 24*α/ψ^2, η*φ >= 0,
    if the global max δ = I_exact(v*) - H_η(v*) > 0 lies in (0, 2^s) and the averaged curvature +
    Jensen bound gives AvgF <= F0 - (ψ^2/8)*vbar (established by Thm A8.2 when v2 <= 2^{s+1} and
    by Thms A9.3–A9.4 when v2 > 2^{s+1} with ZERO mixing at v2!), then False! -/
theorem truncated_sweep_lifted_max_principle
    (V v_star M_tot η φ s0_w p_ex_w I_ex_star δ α ε ψ F0 AvgF : ℝ)
    (hv0 : 0 < v_star) (hvV : v_star < V)
    (hM0 : 0 ≤ M_tot) (hMV : M_tot ≤ V)
    (hηφ : 0 ≤ η * φ)
    (hα0 : 0 < α) (hα_half : α ≤ 1 / 2)
    (hε_ub : ε ≤ α / 4)
    (hψ0 : 0 < ψ)
    (hδ : 0 < δ)
    (hF0_nn : 0 ≤ F0)
    (hs0_v : s0_w ≤ v_star) (hs0_M : s0_w ≤ M_tot)
    (h_att : I_ex_star = (M_tot / V + η * φ) * v_star + (24 * α / ψ ^ 2) * F0 + δ)
    (h_pert : I_ex_star - 2 * ε * min v_star (V - v_star) ≤ p_ex_w)
    (h_avg_F : AvgF ≤ F0 - (ψ ^ 2 / 8) * min v_star (V - v_star))
    (h_ls : p_ex_w ≤ α * s0_w + (1 - α) * ((M_tot / V + η * φ) * v_star + (24 * α / ψ ^ 2) * AvgF + δ)) :
    False := by
  have hV : 0 < V := by linarith
  set vbar := min v_star (V - v_star)
  have hvbar_pos : 0 < vbar := lt_min hv0 (by linarith)
  set C := 24 * α / ψ ^ 2
  set Lin := (M_tot / V + η * φ) * v_star
  have hC_pos : 0 < C := div_pos (by linarith) (sq_pos_of_pos hψ0)
  have h_curv_C : 3 * (α * vbar) ≤ C * (F0 - AvgF) := by
    have h_diff : (ψ ^ 2 / 8) * vbar ≤ F0 - AvgF := by linarith
    have hmul := mul_le_mul_of_nonneg_left h_diff (le_of_lt hC_pos)
    have h_alg : C * ((ψ ^ 2 / 8) * vbar) = 3 * (α * vbar) := by
      dsimp only [C]; field_simp [ne_of_gt hψ0]; ring
    linarith
  -- Symmetric source excess s0_w - Lin <= s0_w - (M_tot/V)*v_star <= vbar (since η*φ*v_star >= 0!)
  have h_src_excess : s0_w - Lin ≤ vbar := by
    have hη_nn : 0 ≤ (η * φ) * v_star := mul_nonneg hηφ (le_of_lt hv0)
    have h_lin_ge : (M_tot / V) * v_star ≤ Lin := by dsimp only [Lin]; linarith
    apply le_min
    · have : 0 ≤ (M_tot / V) * v_star := mul_nonneg (div_nonneg hM0 (le_of_lt hV)) (le_of_lt hv0)
      linarith
    · have hM_div : M_tot / V ≤ 1 := (div_le_one hV).mpr hMV
      have h_id : M_tot - (M_tot / V) * v_star = (M_tot / V) * (V - v_star) := by
        field_simp [ne_of_gt hV]; ring
      have h_le : (M_tot / V) * (V - v_star) ≤ 1 * (V - v_star) :=
        mul_le_mul_of_nonneg_right hM_div (by linarith)
      linarith
  have h_curv_1m : (3 / 2) * (α * vbar) ≤ (1 - α) * (C * (F0 - AvgF)) := by
    have h1m : (1 : ℝ) / 2 ≤ 1 - α := by linarith
    have h3nn : 0 ≤ 3 * (α * vbar) := by have := mul_pos hα0 hvbar_pos; linarith
    have hstep1 := mul_le_mul_of_nonneg_left h_curv_C (by linarith : 0 ≤ 1 - α)
    have hstep2 := mul_le_mul_of_nonneg_right h1m h3nn
    have h_alg : (1 / 2) * (3 * (α * vbar)) = (3 / 2) * (α * vbar) := by ring
    rw [← h_alg]
    exact le_trans hstep2 hstep1
  have h_eps_term : 2 * ε * vbar ≤ (1 / 2) * (α * vbar) := by
    have := mul_le_mul_of_nonneg_right hε_ub (le_of_lt hvbar_pos)
    linarith
  have h_f_term : 0 ≤ α * (C * F0) := mul_nonneg (le_of_lt hα0) (mul_nonneg (le_of_lt hC_pos) hF0_nn)
  have h_src_mul : α * (s0_w - Lin) ≤ α * vbar := mul_le_mul_of_nonneg_left h_src_excess (le_of_lt hα0)
  have h_αδ : 0 < α * δ := mul_pos hα0 hδ
  have h_pert_clean : (Lin + C * F0 + δ) - 2 * ε * vbar ≤ p_ex_w := by
    rw [h_att] at h_pert; exact h_pert
  have h_ls_clean : p_ex_w ≤ α * s0_w + (1 - α) * (Lin + C * AvgF + δ) := h_ls
  have h_expand :
      α * Lin + α * (C * F0) + α * δ + (1 - α) * (C * (F0 - AvgF))
      = (Lin + C * F0 + δ) - (1 - α) * (Lin + C * AvgF + δ) := by ring
  have h_src_exp : α * s0_w - α * Lin = α * (s0_w - Lin) := by ring
  have h1 : (Lin + C * F0 + δ) - (1 - α) * (Lin + C * AvgF + δ) ≤ α * s0_w + 2 * ε * vbar := by
    linarith only [h_pert_clean, h_ls_clean]
  rw [← h_expand] at h1
  have h2 : α * (C * F0) + α * δ + (1 - α) * (C * (F0 - AvgF)) ≤ α * (s0_w - Lin) + 2 * ε * vbar := by
    linarith only [h1, h_src_exp]
  have h3 : (3 / 2) * (α * vbar) < α * (C * F0) + α * δ + (1 - α) * (C * (F0 - AvgF)) := by
    linarith only [h_curv_1m, h_f_term, h_αδ]
  have h4 : α * (s0_w - Lin) + 2 * ε * vbar ≤ (3 / 2) * (α * vbar) := by
    linarith only [h_src_mul, h_eps_term]
  exact lt_irrefl ((3 / 2) * (α * vbar)) (lt_of_lt_of_le h3 (le_trans h2 h4))

/-- Theorem A9.6 (Lifted Trapped-Mass Contradiction — Margin 0.620 < 0.625 Survives Full Drift!).
    With M_tot <= (φ/8)*V, cumulative large-to-small drift η <= 15/1000 = 0.015, ψ = φ/4,
    α = φ^3 / (800 * log_eV), C = 24*α/ψ^2:
      H_η(v_A) <= (0.125 + 0.015 + 0.480) * φ * v_A = 0.620 * φ * v_A < 0.625 * φ * v_A -> False! -/
theorem truncated_sweep_lifted_trapped_contradiction
    (φ V v_A M_tot η I_ex_A log_eV : ℝ)
    (hφ : 0 < φ) (hV : 0 < V) (hvA : 0 < v_A) (hlog : 0 < log_eV)
    (h_Mtot : M_tot ≤ (φ / 8) * V)
    (hη : η ≤ 15 / 1000)
    (h_trapped : (5 * φ / 8) * v_A ≤ I_ex_A)
    (h_barrier : let ψ := φ / 4
                 let α := φ ^ 3 / (800 * log_eV)
                 I_ex_A ≤ (M_tot / V + η * φ) * v_A + (24 * α / ψ ^ 2) * v_A * log_eV) :
    False := by
  dsimp only at h_barrier
  have hM_div : M_tot / V ≤ φ / 8 := (div_le_iff₀ hV).mpr h_Mtot
  have h_term1 : (M_tot / V + η * φ) * v_A ≤ (φ / 8 + (15 / 1000) * φ) * v_A := by
    have hηφ : η * φ ≤ (15 / 1000) * φ := mul_le_mul_of_nonneg_right hη (le_of_lt hφ)
    exact mul_le_mul_of_nonneg_right (by linarith) (le_of_lt hvA)
  have h_term2 : (24 * (φ ^ 3 / (800 * log_eV)) / (φ / 4) ^ 2) * v_A * log_eV =
                 (48 / 100) * φ * v_A := by
    field_simp [ne_of_gt hφ, ne_of_gt hlog]; ring
  nlinarith

end TrackA_TruncatedDyadicSweep
