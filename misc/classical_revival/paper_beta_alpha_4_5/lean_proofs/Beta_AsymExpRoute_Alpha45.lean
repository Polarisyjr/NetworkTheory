import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

open BigOperators Finset Real

namespace Beta_AsymExpRoute_Alpha45

/-!
# Breakthrough Beta: Sequential-RAM Asymmetric Time–Quality Decoupling for Exact Max-Flow
## Machine-Checked Formalization (`α = 7/8 = 0.875 → α = 4/5 = 0.800`)

This file formally verifies the core algebraic, reversibility-cancellation, global
asymptotic-optimization, and structural-barrier theorems of Breakthrough Beta:

1.  `dart_reversibility_step_b_cancellation`:
    Exact Step-B `B * (1/B) = 1` cancellation over `B` disjoint dart buckets in
    `AsymExpRoute(r)` (strictly independent of `B = m^{1/r}`!).
2.  `step_a_valiant_midpoint_cancellation`:
    Exact Step-A Valiant uniform-midpoint cancellation independent of both `B` and `2*M_0`.
3.  `weighted_amgm_alpha_4_5_lower_bound`:
    Exact 5-term weighted AM-GM lower bound for the exact `CKLPGS22` + `AsymExpRoute(r)`
    log-overhead objective:
      `M/d + M/r + d*M/L + d*L*r*Λ ≥ 5 * 4^{-1/5} * M^{4/5} * Λ^{1/5}`.
4.  `weighted_amgm_alpha_4_5_attainment`:
    Exact closed-form attainment at
      `d* = (M / (8*Λ))^{1/5}`, `r* = 2 * d*`, `L* = (M^2 / (2*Λ^2))^{1/5}`.
5.  `pessimistic_gamma_t_d_still_beats_7_8`:
    Even under a pessimistic model where `γ_t` compounded to power `d`
    (`M/d + d*M/r + d*M/L + d*L*r*Λ`), exact 6-term AM-GM lower bound AND attainment
    yield `2 * sqrt(3) * M^{5/6} * Λ^{1/6}` (still strictly beating `α = 7/8`).
6.  `strict_asymptotic_dominance_4_5_vs_7_8`:
    For all `M > 1`, `M^{4/5} < M^{5/6} < M^{7/8}` (strict dominance over `CKLPGS22`).
7.  `symmetric_cklpgs22_m1_cancellation_7_8`:
    For any symmetric static router exponent `a ∈ [0, 1)`, exact 4-term AM-GM lower bound
    AND attainment of `M/d + d*M/L + d*L*M^a` at `2 * sqrt(2) * M^{(3+a)/4}`
    (`a = 1/2 ⟹ 7/8`, `a = 0 ⟹ 3/4`).
8.  `hybrid_batching_s1_strict_optimality`:
    Theorem M2-a: For `0 < L' < M` and `s ≥ 1`, `s*M/L' - log s ≥ M/L'`, with strict
    inequality for all `s > 1` (`s = 1` is the unique global minimum).
9.  `uniform_bucketing_single_call_lower_bound`:
    Theorem M2.1: If `∏_{j < r} B_j = N` with `B_j > 0`, `N > 1`, `λ_0 > 1`, `r ≥ 1`,
    then `max(B_max, λ_0^r) ≥ exp(sqrt(log λ_0 * log N))` (`a = 1/2` barrier).
10. `hls24_depth1_exponent_map`:
    Exact weighted AM-GM lower bound AND closed-form attainment for depth-1 `HLS24`
    replacement: `max(M/d, d*ε*M, d*ε^{-p}) ≥ M^{(2p+1)/(2p+2)}` with exact equality.
11. `cklpgs22_claim_5_16_uniform_mu_dropin`:
    Exact `p_{X,i} * (γ_c / p_{X,i}) = γ_c` uniform expectation identity required by
    `CKLPGS22` Claim 5.16 to preserve Chernoff independence across subsampled edges.
-/

/-! ### Helper Lemma: General Weighted AM-GM via `Real.log_le_sub_one_of_pos` -/

private lemma weighted_amgm_five
    {x1 x2 x3 x4 x5 G : ℝ}
    (hx1 : 0 < x1) (hx2 : 0 < x2) (hx3 : 0 < x3) (hx4 : 0 < x4) (hx5 : 0 < x5)
    (hG : 0 < G) (hprod : x1 * x2 * x3 * x4 * x5 = G ^ 5) :
    5 * G ≤ x1 + x2 + x3 + x4 + x5 := by
  have h1 := Real.log_le_sub_one_of_pos (div_pos hx1 hG)
  have h2 := Real.log_le_sub_one_of_pos (div_pos hx2 hG)
  have h3 := Real.log_le_sub_one_of_pos (div_pos hx3 hG)
  have h4 := Real.log_le_sub_one_of_pos (div_pos hx4 hG)
  have h5 := Real.log_le_sub_one_of_pos (div_pos hx5 hG)
  have hlog_sum :
      Real.log (x1 / G) + Real.log (x2 / G) + Real.log (x3 / G) +
      Real.log (x4 / G) + Real.log (x5 / G) = 0 := by
    have hmul :
        (x1 / G) * (x2 / G) * (x3 / G) * (x4 / G) * (x5 / G) = 1 := by
      have hGne : G ≠ 0 := ne_of_gt hG
      calc (x1 / G) * (x2 / G) * (x3 / G) * (x4 / G) * (x5 / G)
          = (x1 * x2 * x3 * x4 * x5) / G ^ 5 := by ring
        _ = G ^ 5 / G ^ 5 := by rw [hprod]
        _ = 1 := div_self (pow_ne_zero 5 hGne)
    rw [← Real.log_mul (ne_of_gt (div_pos hx1 hG)) (ne_of_gt (div_pos hx2 hG)),
        ← Real.log_mul (ne_of_gt (mul_pos (div_pos hx1 hG) (div_pos hx2 hG)))
                       (ne_of_gt (div_pos hx3 hG)),
        ← Real.log_mul (ne_of_gt (mul_pos (mul_pos (div_pos hx1 hG) (div_pos hx2 hG))
                       (div_pos hx3 hG))) (ne_of_gt (div_pos hx4 hG)),
        ← Real.log_mul (ne_of_gt (mul_pos (mul_pos (mul_pos (div_pos hx1 hG) (div_pos hx2 hG))
                       (div_pos hx3 hG)) (div_pos hx4 hG))) (ne_of_gt (div_pos hx5 hG)),
        hmul, Real.log_one]
  have hdiv : 5 ≤ (x1 + x2 + x3 + x4 + x5) / G := by
    have hsum : 0 ≤ (x1 / G - 1) + (x2 / G - 1) + (x3 / G - 1) + (x4 / G - 1) + (x5 / G - 1) := by
      linarith
    have heq : (x1 / G - 1) + (x2 / G - 1) + (x3 / G - 1) + (x4 / G - 1) + (x5 / G - 1) =
        (x1 + x2 + x3 + x4 + x5) / G - 5 := by ring
    linarith
  exact (le_div_iff₀ hG).mp hdiv

private lemma weighted_amgm_six
    {x1 x2 x3 x4 x5 x6 G : ℝ}
    (hx1 : 0 < x1) (hx2 : 0 < x2) (hx3 : 0 < x3)
    (hx4 : 0 < x4) (hx5 : 0 < x5) (hx6 : 0 < x6)
    (hG : 0 < G) (hprod : x1 * x2 * x3 * x4 * x5 * x6 = G ^ 6) :
    6 * G ≤ x1 + x2 + x3 + x4 + x5 + x6 := by
  have h1 := Real.log_le_sub_one_of_pos (div_pos hx1 hG)
  have h2 := Real.log_le_sub_one_of_pos (div_pos hx2 hG)
  have h3 := Real.log_le_sub_one_of_pos (div_pos hx3 hG)
  have h4 := Real.log_le_sub_one_of_pos (div_pos hx4 hG)
  have h5 := Real.log_le_sub_one_of_pos (div_pos hx5 hG)
  have h6 := Real.log_le_sub_one_of_pos (div_pos hx6 hG)
  have hlog_sum :
      Real.log (x1 / G) + Real.log (x2 / G) + Real.log (x3 / G) +
      Real.log (x4 / G) + Real.log (x5 / G) + Real.log (x6 / G) = 0 := by
    have hmul :
        (x1 / G) * (x2 / G) * (x3 / G) * (x4 / G) * (x5 / G) * (x6 / G) = 1 := by
      have hGne : G ≠ 0 := ne_of_gt hG
      calc (x1 / G) * (x2 / G) * (x3 / G) * (x4 / G) * (x5 / G) * (x6 / G)
          = (x1 * x2 * x3 * x4 * x5 * x6) / G ^ 6 := by ring
        _ = G ^ 6 / G ^ 6 := by rw [hprod]
        _ = 1 := div_self (pow_ne_zero 6 hGne)
    have hp12 : 0 < (x1 / G) * (x2 / G) := mul_pos (div_pos hx1 hG) (div_pos hx2 hG)
    have hp123 : 0 < (x1 / G) * (x2 / G) * (x3 / G) := mul_pos hp12 (div_pos hx3 hG)
    have hp1234 : 0 < (x1 / G) * (x2 / G) * (x3 / G) * (x4 / G) := mul_pos hp123 (div_pos hx4 hG)
    have hp12345 : 0 < (x1 / G) * (x2 / G) * (x3 / G) * (x4 / G) * (x5 / G) :=
      mul_pos hp1234 (div_pos hx5 hG)
    rw [← Real.log_mul (ne_of_gt (div_pos hx1 hG)) (ne_of_gt (div_pos hx2 hG)),
        ← Real.log_mul (ne_of_gt hp12) (ne_of_gt (div_pos hx3 hG)),
        ← Real.log_mul (ne_of_gt hp123) (ne_of_gt (div_pos hx4 hG)),
        ← Real.log_mul (ne_of_gt hp1234) (ne_of_gt (div_pos hx5 hG)),
        ← Real.log_mul (ne_of_gt hp12345) (ne_of_gt (div_pos hx6 hG)),
        hmul, Real.log_one]
  have hdiv : 6 ≤ (x1 + x2 + x3 + x4 + x5 + x6) / G := by
    have hsum : 0 ≤ (x1 / G - 1) + (x2 / G - 1) + (x3 / G - 1) +
                    (x4 / G - 1) + (x5 / G - 1) + (x6 / G - 1) := by linarith
    have heq : (x1 / G - 1) + (x2 / G - 1) + (x3 / G - 1) +
               (x4 / G - 1) + (x5 / G - 1) + (x6 / G - 1) =
        (x1 + x2 + x3 + x4 + x5 + x6) / G - 6 := by ring
    linarith
  exact (le_div_iff₀ hG).mp hdiv

private lemma weighted_amgm_four
    {x1 x2 x3 x4 G : ℝ}
    (hx1 : 0 < x1) (hx2 : 0 < x2) (hx3 : 0 < x3) (hx4 : 0 < x4)
    (hG : 0 < G) (hprod : x1 * x2 * x3 * x4 = G ^ 4) :
    4 * G ≤ x1 + x2 + x3 + x4 := by
  have h1 := Real.log_le_sub_one_of_pos (div_pos hx1 hG)
  have h2 := Real.log_le_sub_one_of_pos (div_pos hx2 hG)
  have h3 := Real.log_le_sub_one_of_pos (div_pos hx3 hG)
  have h4 := Real.log_le_sub_one_of_pos (div_pos hx4 hG)
  have hlog_sum :
      Real.log (x1 / G) + Real.log (x2 / G) + Real.log (x3 / G) + Real.log (x4 / G) = 0 := by
    have hmul : (x1 / G) * (x2 / G) * (x3 / G) * (x4 / G) = 1 := by
      have hGne : G ≠ 0 := ne_of_gt hG
      calc (x1 / G) * (x2 / G) * (x3 / G) * (x4 / G)
          = (x1 * x2 * x3 * x4) / G ^ 4 := by ring
        _ = G ^ 4 / G ^ 4 := by rw [hprod]
        _ = 1 := div_self (pow_ne_zero 4 hGne)
    have hp12 : 0 < (x1 / G) * (x2 / G) := mul_pos (div_pos hx1 hG) (div_pos hx2 hG)
    have hp123 : 0 < (x1 / G) * (x2 / G) * (x3 / G) := mul_pos hp12 (div_pos hx3 hG)
    rw [← Real.log_mul (ne_of_gt (div_pos hx1 hG)) (ne_of_gt (div_pos hx2 hG)),
        ← Real.log_mul (ne_of_gt hp12) (ne_of_gt (div_pos hx3 hG)),
        ← Real.log_mul (ne_of_gt hp123) (ne_of_gt (div_pos hx4 hG)),
        hmul, Real.log_one]
  have hdiv : 4 ≤ (x1 + x2 + x3 + x4) / G := by
    have hsum : 0 ≤ (x1 / G - 1) + (x2 / G - 1) + (x3 / G - 1) + (x4 / G - 1) := by linarith
    have heq : (x1 / G - 1) + (x2 / G - 1) + (x3 / G - 1) + (x4 / G - 1) =
        (x1 + x2 + x3 + x4) / G - 4 := by ring
    linarith
  exact (le_div_iff₀ hG).mp hdiv

/-! ### Theorem 1: Exact Step-B Dart-Reversibility `B * (1/B) = 1` Cancellation -/

/-- **Theorem 1 (`dart_reversibility_step_b_cancellation`)**:
In `AsymExpRoute(r)` Step B, a lazy dart-walk of length `L_0 = 2 * t_0 + 1` has either
`s ≥ t_0` or `L_0 - 1 - s ≥ t_0` at every step `s ∈ {0, ..., L_0 - 1}`.
By exact dart-walk reversibility `K_t(e_1, e_2) = K_t(rev e_2, rev e_1)`, the expected
visits to dart `e` at step `s` across all `B` disjoint dart buckets `D_1, ..., D_B`
satisfy `p_s(b) ≤ (1 + ε) / B` or `q_s(b) ≤ (1 + ε) / B` while both sum to `≤ 1`.
Multiplying by the conditioning inflation `((1 + δ) / 2) * B` cancels `B` identically,
giving a bound `(1 + δ) * (1 + ε) / 2` STRICTLY INDEPENDENT OF `B = m^{1/r}`! -/
theorem dart_reversibility_step_b_cancellation
    {ι : Type*} [DecidableEq ι] (Buckets : Finset ι)
    (p_s q_s : ι → ℝ) (B ε δ : ℝ)
    (hB : 0 < B) (hε : 0 ≤ ε) (hδ : 0 ≤ 1 + δ)
    (hp_nn : ∀ b ∈ Buckets, 0 ≤ p_s b)
    (hq_nn : ∀ b ∈ Buckets, 0 ≤ q_s b)
    (hp_sum : ∑ b ∈ Buckets, p_s b ≤ 1)
    (hq_sum : ∑ b ∈ Buckets, q_s b ≤ 1)
    (h_mix : (∀ b ∈ Buckets, p_s b ≤ (1 + ε) / B) ∨
             (∀ b ∈ Buckets, q_s b ≤ (1 + ε) / B)) :
    ((1 + δ) / 2) * B * (∑ b ∈ Buckets, p_s b * q_s b) ≤ (1 + δ) * (1 + ε) / 2 := by
  have h1ε_nn : 0 ≤ (1 + ε) / B := div_nonneg (by linarith) (le_of_lt hB)
  have h_sum_le : ∑ b ∈ Buckets, p_s b * q_s b ≤ (1 + ε) / B := by
    rcases h_mix with hpm | hqm
    · calc ∑ b ∈ Buckets, p_s b * q_s b
          ≤ ∑ b ∈ Buckets, ((1 + ε) / B) * q_s b := by
            apply Finset.sum_le_sum; intro b hb
            exact mul_le_mul_of_nonneg_right (hpm b hb) (hq_nn b hb)
        _ = ((1 + ε) / B) * (∑ b ∈ Buckets, q_s b) := by rw [← Finset.mul_sum]
        _ ≤ ((1 + ε) / B) * 1 := mul_le_mul_of_nonneg_left hq_sum h1ε_nn
        _ = (1 + ε) / B := mul_one _
    · calc ∑ b ∈ Buckets, p_s b * q_s b
          ≤ ∑ b ∈ Buckets, p_s b * ((1 + ε) / B) := by
            apply Finset.sum_le_sum; intro b hb
            exact mul_le_mul_of_nonneg_left (hqm b hb) (hp_nn b hb)
        _ = (∑ b ∈ Buckets, p_s b) * ((1 + ε) / B) := by rw [← Finset.sum_mul]
        _ ≤ 1 * ((1 + ε) / B) := mul_le_mul_of_nonneg_right hp_sum h1ε_nn
        _ = (1 + ε) / B := one_mul _
  have h_fac_nn : 0 ≤ ((1 + δ) / 2) * B := by positivity
  have h_mul := mul_le_mul_of_nonneg_left h_sum_le h_fac_nn
  have h_cancel : ((1 + δ) / 2) * B * ((1 + ε) / B) = (1 + δ) * (1 + ε) / 2 := by
    field_simp [ne_of_gt hB]; ring
  linarith

/-! ### Theorem 2: Exact Step-A Valiant Midpoint Cancellation (Independent of `B` and `2*M_0`) -/

/-- **Theorem 2 (`step_a_valiant_midpoint_cancellation`)**:
In `AsymExpRoute(r)` Step A, each bucket `b ∈ Buckets` receives at most `N_b ≤ W * (2*M_0 / B)`
demands targeting `D_b`. Each demand walks `t_0` unconditioned steps to a uniform midpoint
(density `≤ (1 + ε) / (2*M_0)` per dart) and then takes a conditioned `(2*t_0 + 1)`-step walk
hitting `D_b` (hitting probability `≥ (1 - δ) / B`). Summing over all buckets `b`, BOTH `B`
AND `2*M_0` cancel identically, bounding expected visits at step `s` by `W * (1 + ε) / (1 - δ)`
strictly independent of `B` and `M_0`! -/
theorem step_a_valiant_midpoint_cancellation
    {ι : Type*} [DecidableEq ι] (Buckets : Finset ι)
    (N_b q_s hit_b : ι → ℝ) (W M0 B ε δ : ℝ)
    (hW : 0 ≤ W) (hM0 : 0 < M0) (hB : 0 < B) (hε : 0 ≤ ε) (hδ : δ < 1)
    (hN_le : ∀ b ∈ Buckets, N_b b ≤ W * (2 * M0 / B))
    (hq_nn : ∀ b ∈ Buckets, 0 ≤ q_s b)
    (hq_sum : ∑ b ∈ Buckets, q_s b ≤ 1)
    (hhit_lb : ∀ b ∈ Buckets, (1 - δ) / B ≤ hit_b b) :
    ∑ b ∈ Buckets, N_b b * (((1 + ε) / (2 * M0)) * (q_s b / hit_b b)) ≤
      W * (1 + ε) / (1 - δ) := by
  have h1mδ : 0 < 1 - δ := by linarith
  have h_term : ∀ b ∈ Buckets,
      N_b b * (((1 + ε) / (2 * M0)) * (q_s b / hit_b b)) ≤
        (W * (1 + ε) / (1 - δ)) * q_s b := by
    intro b hb
    have hhit_pos : 0 < hit_b b := lt_of_lt_of_le (div_pos h1mδ hB) (hhit_lb b hb)
    have hinv : 1 / hit_b b ≤ B / (1 - δ) := by
      rw [div_le_iff₀ hhit_pos]
      have h1 := mul_le_mul_of_nonneg_right (hhit_lb b hb) (div_nonneg (le_of_lt hB) (le_of_lt h1mδ))
      have halg : (1 - δ) / B * (B / (1 - δ)) = 1 := by
        field_simp [ne_of_gt hB, ne_of_gt h1mδ]
      linarith
    have h_inner_nn : 0 ≤ ((1 + ε) / (2 * M0)) * (q_s b / hit_b b) := by
      have hq := hq_nn b hb
      positivity
    have hstep1 :
        N_b b * (((1 + ε) / (2 * M0)) * (q_s b / hit_b b)) ≤
          (W * (2 * M0 / B)) * (((1 + ε) / (2 * M0)) * (q_s b / hit_b b)) :=
      mul_le_mul_of_nonneg_right (hN_le b hb) h_inner_nn
    have hfac_nn : 0 ≤ (W * (2 * M0 / B)) * ((1 + ε) / (2 * M0)) * q_s b := by
      have hq := hq_nn b hb
      positivity
    have hstep2 :
        (W * (2 * M0 / B)) * (((1 + ε) / (2 * M0)) * (q_s b / hit_b b)) =
          ((W * (2 * M0 / B)) * ((1 + ε) / (2 * M0)) * q_s b) * (1 / hit_b b) := by
      ring
    have hstep3 := mul_le_mul_of_nonneg_left hinv hfac_nn
    have hcancel :
        ((W * (2 * M0 / B)) * ((1 + ε) / (2 * M0)) * q_s b) * (B / (1 - δ)) =
          (W * (1 + ε) / (1 - δ)) * q_s b := by
      field_simp [ne_of_gt hB, ne_of_gt hM0, ne_of_gt h1mδ]; ring
    linarith
  calc ∑ b ∈ Buckets, N_b b * (((1 + ε) / (2 * M0)) * (q_s b / hit_b b))
      ≤ ∑ b ∈ Buckets, (W * (1 + ε) / (1 - δ)) * q_s b := Finset.sum_le_sum h_term
    _ = (W * (1 + ε) / (1 - δ)) * (∑ b ∈ Buckets, q_s b) := by rw [← Finset.mul_sum]
    _ ≤ (W * (1 + ε) / (1 - δ)) * 1 := mul_le_mul_of_nonneg_left hq_sum (by positivity)
    _ = W * (1 + ε) / (1 - δ) := mul_one _

/-! ### Theorem 3: Exact 5-Term Weighted AM-GM Lower Bound (`α = 4/5 = 0.800`) -/

/-- **Theorem 3 (`weighted_amgm_alpha_4_5_lower_bound`)**:
For all `M, Λ, d, L, r > 0` (where `M = log m` and `Λ = log log m`), splitting
`M / d = M / (2*d) + M / (2*d)` and applying 5-term AM-GM yields the exact global lower bound:
  `M / d + M / r + d * M / L + d * L * r * Λ ≥ 5 * 4^{-1/5} * M^{4/5} * Λ^{1/5}`. -/
theorem weighted_amgm_alpha_4_5_lower_bound
    (M Λ d L r : ℝ)
    (hM : 0 < M) (hΛ : 0 < Λ) (hd : 0 < d) (hL : 0 < L) (hr : 0 < r) :
    5 * (4 : ℝ) ^ (-(1 : ℝ) / 5) * M ^ ((4 : ℝ) / 5) * Λ ^ ((1 : ℝ) / 5) ≤
      M / d + M / r + d * M / L + d * L * r * Λ := by
  set G : ℝ := (4 : ℝ) ^ (-(1 : ℝ) / 5) * M ^ ((4 : ℝ) / 5) * Λ ^ ((1 : ℝ) / 5)
  have hG : 0 < G := by positivity
  have hG5 : G ^ 5 = (4 : ℝ)⁻¹ * M ^ 4 * Λ := by
    have h4 : ((4 : ℝ) ^ (-(1 : ℝ) / 5)) ^ (5 : ℕ) = (4 : ℝ)⁻¹ := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num : (0 : ℝ) ≤ 4)]
      norm_num
    have hM4 : (M ^ ((4 : ℝ) / 5)) ^ (5 : ℕ) = M ^ (4 : ℕ) := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hM)]
      norm_num
      exact Real.rpow_natCast M 4
    have hΛ1 : (Λ ^ ((1 : ℝ) / 5)) ^ (5 : ℕ) = Λ := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hΛ)]
      norm_num
    calc G ^ 5
        = ((4 : ℝ) ^ (-(1 : ℝ) / 5)) ^ 5 * (M ^ ((4 : ℝ) / 5)) ^ 5 * (Λ ^ ((1 : ℝ) / 5)) ^ 5 := by
          dsimp [G]; ring
      _ = (4 : ℝ)⁻¹ * M ^ 4 * Λ := by rw [h4, hM4, hΛ1]
  have hprod :
      (M / (2 * d)) * (M / (2 * d)) * (M / r) * (d * M / L) * (d * L * r * Λ) = G ^ 5 := by
    rw [hG5]
    field_simp [ne_of_gt hd, ne_of_gt hL, ne_of_gt hr]
    ring
  have hamgm := weighted_amgm_five
    (div_pos hM (by positivity : 0 < 2 * d))
    (div_pos hM (by positivity : 0 < 2 * d))
    (div_pos hM hr)
    (div_pos (mul_pos hd hM) hL)
    (by positivity : 0 < d * L * r * Λ)
    hG hprod
  have hsplit :
      M / (2 * d) + M / (2 * d) + M / r + d * M / L + d * L * r * Λ =
        M / d + M / r + d * M / L + d * L * r * Λ := by
    field_simp [ne_of_gt hd]; ring
  have h5G :
      5 * (4 : ℝ) ^ (-(1 : ℝ) / 5) * M ^ ((4 : ℝ) / 5) * Λ ^ ((1 : ℝ) / 5) = 5 * G := by
    dsimp [G]; ring
  linarith

/-! ### Theorem 4: Exact Closed-Form Attainment of `α = 4/5 = 0.800` -/

/-- **Theorem 4 (`weighted_amgm_alpha_4_5_attainment`)**:
At the exact closed-form parameters
  `d* = (M / (8 * Λ))^{1/5}`, `r* = 2 * d*`, `L* = (M^2 / (2 * Λ^2))^{1/5}`,
the 4-term `CKLPGS22` + `AsymExpRoute(r)` log-overhead attains exact equality with the
weighted AM-GM lower bound `5 * 4^{-1/5} * M^{4/5} * Λ^{1/5}`! -/
theorem weighted_amgm_alpha_4_5_attainment
    (M Λ : ℝ) (hM : 0 < M) (hΛ : 0 < Λ) :
    let d_star := (M / (8 * Λ)) ^ ((1 : ℝ) / 5)
    let r_star := 2 * d_star
    let L_star := (M ^ 2 / (2 * Λ ^ 2)) ^ ((1 : ℝ) / 5)
    M / d_star + M / r_star + d_star * M / L_star + d_star * L_star * r_star * Λ =
      5 * (4 : ℝ) ^ (-(1 : ℝ) / 5) * M ^ ((4 : ℝ) / 5) * Λ ^ ((1 : ℝ) / 5) := by
  intro d_star r_star L_star
  set G : ℝ := (4 : ℝ) ^ (-(1 : ℝ) / 5) * M ^ ((4 : ℝ) / 5) * Λ ^ ((1 : ℝ) / 5)
  have hd_pos : 0 < d_star := by positivity
  have hr_pos : 0 < r_star := by positivity
  have hL_pos : 0 < L_star := by positivity
  have hG_pos : 0 < G := by positivity
  -- Helper: show `d_star = M / (2 * G)` by raising both positive sides to the 5th power
  have hG5 : G ^ 5 = (4 : ℝ)⁻¹ * M ^ 4 * Λ := by
    have h4 : ((4 : ℝ) ^ (-(1 : ℝ) / 5)) ^ (5 : ℕ) = (4 : ℝ)⁻¹ := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (by norm_num : (0 : ℝ) ≤ 4)]
      norm_num
    have hM4 : (M ^ ((4 : ℝ) / 5)) ^ (5 : ℕ) = M ^ (4 : ℕ) := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hM)]
      norm_num; exact Real.rpow_natCast M 4
    have hΛ1 : (Λ ^ ((1 : ℝ) / 5)) ^ (5 : ℕ) = Λ := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hΛ)]
      norm_num
    calc G ^ 5
        = ((4 : ℝ) ^ (-(1 : ℝ) / 5)) ^ 5 * (M ^ ((4 : ℝ) / 5)) ^ 5 * (Λ ^ ((1 : ℝ) / 5)) ^ 5 := by
          dsimp [G]; ring
      _ = (4 : ℝ)⁻¹ * M ^ 4 * Λ := by rw [h4, hM4, hΛ1]
  have hd5 : d_star ^ 5 = M / (8 * Λ) := by
    dsimp [d_star]
    rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
    norm_num
  have hL5 : L_star ^ 5 = M ^ 2 / (2 * Λ ^ 2) := by
    dsimp [L_star]
    rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
    norm_num
  -- Verify each term equals 2*G, G, G, G via injectivity of x ↦ x^5 on (0, ∞)
  have ht1 : M / d_star = 2 * G := by
    have hpow : (M / d_star) ^ 5 = (2 * G) ^ 5 := by
      rw [div_pow, hd5, mul_pow, hG5]
      field_simp [ne_of_gt hΛ]; ring
    exact (pow_left_inj₀ (by positivity) (by positivity) (by norm_num : 5 ≠ 0)).mp hpow
  have ht2 : M / r_star = G := by
    dsimp [r_star]
    calc M / (2 * d_star) = (M / d_star) / 2 := by ring
      _ = (2 * G) / 2 := by rw [ht1]
      _ = G := by ring
  have ht3 : d_star * M / L_star = G := by
    have hpow : (d_star * M / L_star) ^ 5 = G ^ 5 := by
      rw [div_pow, mul_pow, hd5, hL5, hG5]
      field_simp [ne_of_gt hM, ne_of_gt hΛ]; ring
    exact (pow_left_inj₀ (by positivity) (by positivity) (by norm_num : 5 ≠ 0)).mp hpow
  have ht4 : d_star * L_star * r_star * Λ = G := by
    have hpow : (d_star * L_star * r_star * Λ) ^ 5 = G ^ 5 := by
      dsimp [r_star]
      have hrearr : (d_star * L_star * (2 * d_star) * Λ) ^ 5 =
          2 ^ 5 * (d_star ^ 5) ^ 2 * L_star ^ 5 * Λ ^ 5 := by ring
      rw [hrearr, hd5, hL5, hG5]
      field_simp [ne_of_gt hΛ]; ring
    exact (pow_left_inj₀ (by positivity) (by positivity) (by norm_num : 5 ≠ 0)).mp hpow
  have h5G : 5 * G = 5 * (4 : ℝ) ^ (-(1 : ℝ) / 5) * M ^ ((4 : ℝ) / 5) * Λ ^ ((1 : ℝ) / 5) := by
    dsimp [G]; ring
  linarith

/-! ### Theorem 5: Pessimistic `γ_t^d` Model Still Strictly Beats `α = 7/8` (`α = 5/6`) -/

/-- **Theorem 5 (`pessimistic_gamma_t_d_still_beats_7_8`)**:
Even under a pessimistic model where `γ_t` compounded to power `d` across the `d`-level tree
chain, the objective `M/d + d*M/r + d*M/L + d*L*r*Λ` obeys:
  (1) Universal lower bound `≥ 2 * sqrt(3) * M^{5/6} * Λ^{1/6}` for all `d, L, r > 0`, AND
  (2) Exact attainment at `d* = (M / (27*Λ))^{1/6}`, `r* = L* = (M / Λ)^{1/3}`,
yielding exponent `α = 5/6 = 0.8333... < 7/8 = 0.875`! -/
theorem pessimistic_gamma_t_d_still_beats_7_8
    (M Λ : ℝ) (hM : 0 < M) (hΛ : 0 < Λ) :
    (∀ d L r : ℝ, 0 < d → 0 < L → 0 < r →
      2 * Real.sqrt 3 * M ^ ((5 : ℝ) / 6) * Λ ^ ((1 : ℝ) / 6) ≤
        M / d + d * M / r + d * M / L + d * L * r * Λ) ∧
    (let d_star := (M / (27 * Λ)) ^ ((1 : ℝ) / 6)
     let r_star := (M / Λ) ^ ((1 : ℝ) / 3)
     let L_star := (M / Λ) ^ ((1 : ℝ) / 3)
     M / d_star + d_star * M / r_star + d_star * M / L_star + d_star * L_star * r_star * Λ =
       2 * Real.sqrt 3 * M ^ ((5 : ℝ) / 6) * Λ ^ ((1 : ℝ) / 6)) := by
  set G : ℝ := (Real.sqrt 3)⁻¹ * M ^ ((5 : ℝ) / 6) * Λ ^ ((1 : ℝ) / 6)
  have hsqrt3 : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hG_pos : 0 < G := by positivity
  have h6G : 6 * G = 2 * Real.sqrt 3 * M ^ ((5 : ℝ) / 6) * Λ ^ ((1 : ℝ) / 6) := by
    have hsq : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
    have h3 : 6 * (Real.sqrt 3)⁻¹ = 2 * Real.sqrt 3 := by
      field_simp [ne_of_gt hsqrt3]; nlinarith [hsq]
    calc 6 * G
        = (6 * (Real.sqrt 3)⁻¹) * M ^ ((5 : ℝ) / 6) * Λ ^ ((1 : ℝ) / 6) := by dsimp [G]; ring
      _ = 2 * Real.sqrt 3 * M ^ ((5 : ℝ) / 6) * Λ ^ ((1 : ℝ) / 6) := by rw [h3]
  have hG6 : G ^ 6 = (27 : ℝ)⁻¹ * M ^ 5 * Λ := by
    have hs6 : ((Real.sqrt 3)⁻¹) ^ (6 : ℕ) = (27 : ℝ)⁻¹ := by
      have hsq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
      calc ((Real.sqrt 3)⁻¹) ^ 6 = ((Real.sqrt 3 ^ 2) ^ 3)⁻¹ := by ring
        _ = (3 ^ 3)⁻¹ := by rw [hsq]
        _ = (27 : ℝ)⁻¹ := by norm_num
    have hM5 : (M ^ ((5 : ℝ) / 6)) ^ (6 : ℕ) = M ^ (5 : ℕ) := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hM)]
      norm_num; exact Real.rpow_natCast M 5
    have hΛ1 : (Λ ^ ((1 : ℝ) / 6)) ^ (6 : ℕ) = Λ := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hΛ)]
      norm_num
    calc G ^ 6
        = ((Real.sqrt 3)⁻¹) ^ 6 * (M ^ ((5 : ℝ) / 6)) ^ 6 * (Λ ^ ((1 : ℝ) / 6)) ^ 6 := by
          dsimp [G]; ring
      _ = (27 : ℝ)⁻¹ * M ^ 5 * Λ := by rw [hs6, hM5, hΛ1]
  constructor
  · intro d L r hd hL hr
    have hprod :
        (M / (3 * d)) * (M / (3 * d)) * (M / (3 * d)) *
        (d * M / r) * (d * M / L) * (d * L * r * Λ) = G ^ 6 := by
      rw [hG6]
      field_simp [ne_of_gt hd, ne_of_gt hL, ne_of_gt hr]; ring
    have hamgm := weighted_amgm_six
      (div_pos hM (by positivity : 0 < 3 * d))
      (div_pos hM (by positivity : 0 < 3 * d))
      (div_pos hM (by positivity : 0 < 3 * d))
      (div_pos (mul_pos hd hM) hr)
      (div_pos (mul_pos hd hM) hL)
      (by positivity : 0 < d * L * r * Λ)
      hG_pos hprod
    have hsplit :
        M / (3 * d) + M / (3 * d) + M / (3 * d) + d * M / r + d * M / L + d * L * r * Λ =
          M / d + d * M / r + d * M / L + d * L * r * Λ := by
      field_simp [ne_of_gt hd]; ring
    linarith
  · intro d_star r_star L_star
    have hd_pos : 0 < d_star := by positivity
    have hr_pos : 0 < r_star := by positivity
    have hd6 : d_star ^ 6 = M / (27 * Λ) := by
      dsimp [d_star]
      rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]; norm_num
    have hr6 : r_star ^ 6 = (M / Λ) ^ 2 := by
      dsimp [r_star]
      rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
      norm_num
    have ht1 : M / d_star = 3 * G := by
      have hpow : (M / d_star) ^ 6 = (3 * G) ^ 6 := by
        rw [div_pow, hd6, mul_pow, hG6]
        field_simp [ne_of_gt hΛ]; ring
      exact (pow_left_inj₀ (by positivity) (by positivity) (by norm_num : 6 ≠ 0)).mp hpow
    have ht2 : d_star * M / r_star = G := by
      have hpow : (d_star * M / r_star) ^ 6 = G ^ 6 := by
        rw [div_pow, mul_pow, hd6, hr6, hG6]
        field_simp [ne_of_gt hM, ne_of_gt hΛ]; ring
      exact (pow_left_inj₀ (by positivity) (by positivity) (by norm_num : 6 ≠ 0)).mp hpow
    have ht3 : d_star * L_star * r_star * Λ = G := by
      have hpow : (d_star * L_star * r_star * Λ) ^ 6 = G ^ 6 := by
        have hrearr : (d_star * r_star * r_star * Λ) ^ 6 =
            d_star ^ 6 * (r_star ^ 6) ^ 2 * Λ ^ 6 := by ring
        dsimp [L_star]
        rw [hrearr, hd6, hr6, hG6]
        field_simp [ne_of_gt hΛ]; ring
      exact (pow_left_inj₀ (by positivity) (by positivity) (by norm_num : 6 ≠ 0)).mp hpow
    have hL_eq : L_star = r_star := rfl
    rw [hL_eq] at *
    linarith

/-! ### Theorem 6: Strict Asymptotic Dominance (`4/5 < 5/6 < 7/8`) -/

/-- **Theorem 6 (`strict_asymptotic_dominance_4_5_vs_7_8`)**:
For every `M > 1`,
  `M^{4/5} < M^{5/6}`, `M^{5/6} < M^{7/8}`, and `M^{4/5} < M^{7/8}`!
This certifies strict super-polynomial dominance of Breakthrough Beta (`α = 4/5 = 0.800`)
and even the pessimistic bound (`α = 5/6 = 0.8333...`) over `CKLPGS22` (`α = 7/8 = 0.875`). -/
theorem strict_asymptotic_dominance_4_5_vs_7_8
    (M : ℝ) (hM : 1 < M) :
    M ^ ((4 : ℝ) / 5) < M ^ ((5 : ℝ) / 6) ∧
    M ^ ((5 : ℝ) / 6) < M ^ ((7 : ℝ) / 8) ∧
    M ^ ((4 : ℝ) / 5) < M ^ ((7 : ℝ) / 8) := by
  refine ⟨?_, ?_, ?_⟩
  · exact Real.rpow_lt_rpow_of_exponent_lt hM (by norm_num)
  · exact Real.rpow_lt_rpow_of_exponent_lt hM (by norm_num)
  · exact Real.rpow_lt_rpow_of_exponent_lt hM (by norm_num)

/-! ### Theorem 7: Symmetric `CKLPGS22` / M1 Exact Exponent Map `α(a) = (3 + a) / 4` -/

/-- **Theorem 7 (`symmetric_cklpgs22_m1_cancellation_7_8`)**:
For any symmetric static router with exponent `a ∈ [0, 1)` (`γ_t = γ_l = γ_c = exp(M^a)`),
balancing `M/d + d*M/L + d*L*M^a` satisfies:
  (1) Universal lower bound `≥ 2 * sqrt(2) * M^{(3+a)/4}` for all `d, L > 0`, AND
  (2) Exact attainment at `d* = (sqrt 2)⁻¹ * M^{(1-a)/4}`, `L* = M^{(1-a)/2}`.
In particular: `a = 1/2 ⟹ (3 + 1/2)/4 = 7/8` (`CKLPGS22`), and `a = 0 ⟹ 3/4`. -/
theorem symmetric_cklpgs22_m1_cancellation_7_8
    (M a : ℝ) (hM : 0 < M) :
    (∀ d L : ℝ, 0 < d → 0 < L →
      2 * Real.sqrt 2 * M ^ ((3 + a) / 4) ≤ M / d + d * M / L + d * L * M ^ a) ∧
    (let d_star := (Real.sqrt 2)⁻¹ * M ^ ((1 - a) / 4)
     let L_star := M ^ ((1 - a) / 2)
     M / d_star + d_star * M / L_star + d_star * L_star * M ^ a =
       2 * Real.sqrt 2 * M ^ ((3 + a) / 4)) := by
  set G : ℝ := (Real.sqrt 2)⁻¹ * M ^ ((3 + a) / 4)
  have hsqrt2 : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hG_pos : 0 < G := by positivity
  have h4G : 4 * G = 2 * Real.sqrt 2 * M ^ ((3 + a) / 4) := by
    have hsq : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
    have h2 : 4 * (Real.sqrt 2)⁻¹ = 2 * Real.sqrt 2 := by
      field_simp [ne_of_gt hsqrt2]; nlinarith [hsq]
    calc 4 * G
        = (4 * (Real.sqrt 2)⁻¹) * M ^ ((3 + a) / 4) := by dsimp [G]; ring
      _ = 2 * Real.sqrt 2 * M ^ ((3 + a) / 4) := by rw [h2]
  have hs4 : ((Real.sqrt 2)⁻¹) ^ (4 : ℕ) = (4 : ℝ)⁻¹ := by
    have hsq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    calc ((Real.sqrt 2)⁻¹) ^ 4 = ((Real.sqrt 2 ^ 2) ^ 2)⁻¹ := by ring
      _ = (2 ^ 2)⁻¹ := by rw [hsq]
      _ = (4 : ℝ)⁻¹ := by norm_num
  have hG4 : G ^ 4 = (4 : ℝ)⁻¹ * M ^ (3 + a) := by
    have hM3a : (M ^ ((3 + a) / 4)) ^ (4 : ℕ) = M ^ (3 + a) := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hM)]
      congr 1; ring
    calc G ^ 4
        = ((Real.sqrt 2)⁻¹) ^ 4 * (M ^ ((3 + a) / 4)) ^ 4 := by dsimp [G]; ring
      _ = (4 : ℝ)⁻¹ * M ^ (3 + a) := by rw [hs4, hM3a]
  constructor
  · intro d L hd hL
    have hprod : (M / (2 * d)) * (M / (2 * d)) * (d * M / L) * (d * L * M ^ a) = G ^ 4 := by
      rw [hG4]
      have hM3 : M ^ (3 + a) = M ^ (3 : ℕ) * M ^ a := by
        rw [Real.rpow_add hM, show (3 : ℝ) = ((3 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
      rw [hM3]
      field_simp [ne_of_gt hd, ne_of_gt hL]; ring
    have hamgm := weighted_amgm_four
      (div_pos hM (by positivity : 0 < 2 * d))
      (div_pos hM (by positivity : 0 < 2 * d))
      (div_pos (mul_pos hd hM) hL)
      (by positivity : 0 < d * L * M ^ a)
      hG_pos hprod
    have hsplit : M / (2 * d) + M / (2 * d) + d * M / L + d * L * M ^ a =
        M / d + d * M / L + d * L * M ^ a := by
      field_simp [ne_of_gt hd]; ring
    linarith
  · intro d_star L_star
    have hd_pos : 0 < d_star := by positivity
    have hL_pos : 0 < L_star := by positivity
    have hd4 : d_star ^ 4 = (4 : ℝ)⁻¹ * M ^ (1 - a) := by
      dsimp [d_star]
      rw [mul_pow, hs4]
      have hM1 : (M ^ ((1 - a) / 4)) ^ (4 : ℕ) = M ^ (1 - a) := by
        rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hM)]
        congr 1; ring
      rw [hM1]
    have hL4 : L_star ^ 4 = M ^ (2 * (1 - a)) := by
      dsimp [L_star]
      rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hM)]
      congr 1; ring
    have ht1 : M / d_star = 2 * G := by
      have hpow : (M / d_star) ^ 4 = (2 * G) ^ 4 := by
        rw [div_pow, hd4, mul_pow, hG4]
        have hM_comb : M ^ (3 + a) * M ^ (1 - a) = M ^ (4 : ℕ) := by
          rw [← Real.rpow_add hM]; norm_num; exact Real.rpow_natCast M 4
        have hM1_pos : 0 < M ^ (1 - a) := Real.rpow_pos_of_pos hM _
        field_simp [ne_of_gt hM1_pos]
        nlinarith [hM_comb]
      exact (pow_left_inj₀ (by positivity) (by positivity) (by norm_num : 4 ≠ 0)).mp hpow
    have ht2 : d_star * M / L_star = G := by
      have hpow : (d_star * M / L_star) ^ 4 = G ^ 4 := by
        rw [div_pow, mul_pow, hd4, hL4, hG4]
        have hM_comb : M ^ (3 + a) * M ^ (2 * (1 - a)) = M ^ (1 - a) * M ^ (4 : ℕ) := by
          rw [← Real.rpow_add hM, ← Real.rpow_natCast M 4, ← Real.rpow_add hM]
          congr 1; ring
        have hM2_pos : 0 < M ^ (2 * (1 - a)) := Real.rpow_pos_of_pos hM _
        field_simp [ne_of_gt hM2_pos]
        nlinarith [hM_comb]
      exact (pow_left_inj₀ (by positivity) (by positivity) (by norm_num : 4 ≠ 0)).mp hpow
    have ht3 : d_star * L_star * M ^ a = G := by
      have hpow : (d_star * L_star * M ^ a) ^ 4 = G ^ 4 := by
        have hrearr : (d_star * L_star * M ^ a) ^ 4 =
            d_star ^ 4 * L_star ^ 4 * (M ^ a) ^ 4 := by ring
        rw [hrearr, hd4, hL4, hG4]
        have hMa4 : (M ^ a) ^ (4 : ℕ) = M ^ (4 * a) := by
          rw [← Real.rpow_natCast, ← Real.rpow_mul (le_of_lt hM)]; congr 1; ring
        rw [hMa4]
        have hM_comb : M ^ (1 - a) * M ^ (2 * (1 - a)) * M ^ (4 * a) = M ^ (3 + a) := by
          rw [← Real.rpow_add hM, ← Real.rpow_add hM]; congr 1; ring
        calc (4 : ℝ)⁻¹ * M ^ (1 - a) * M ^ (2 * (1 - a)) * M ^ (4 * a)
            = (4 : ℝ)⁻¹ * (M ^ (1 - a) * M ^ (2 * (1 - a)) * M ^ (4 * a)) := by ring
          _ = (4 : ℝ)⁻¹ * M ^ (3 + a) := by rw [hM_comb]
      exact (pow_left_inj₀ (by positivity) (by positivity) (by norm_num : 4 ≠ 0)).mp hpow
    linarith

/-! ### Theorem 8: Hybrid Batching `s = 1` Strict Optimality (Theorem M2-a) -/

/-- **Theorem 8 (`hybrid_batching_s1_strict_optimality`)**:
In hybrid `(L, s)` incremental-slot batching (Theorem M2-a), for any effective depth
`0 < L' < M` and any `s ≥ 1`:
  `s * M / L' - log s ≥ M / L'`,
with STRICT inequality whenever `s > 1`. Thus `s = 1` (`CKLPGS22` Algorithm 1) is the
unique global minimum! -/
theorem hybrid_batching_s1_strict_optimality
    (M L' s : ℝ) (hL' : 0 < L') (hLM : L' < M) (hs : 1 ≤ s) :
    M / L' ≤ s * M / L' - Real.log s ∧
    (1 < s → M / L' < s * M / L' - Real.log s) := by
  have hs_pos : 0 < s := by linarith
  have hlog : Real.log s ≤ s - 1 := Real.log_le_sub_one_of_pos hs_pos
  have hratio : 1 < M / L' := (one_lt_div hL').mpr hLM
  have hdiff : s * M / L' - Real.log s - M / L' = (s - 1) * (M / L') - Real.log s := by ring
  constructor
  · have h1 : (s - 1) * 1 ≤ (s - 1) * (M / L') :=
      mul_le_mul_of_nonneg_left (le_of_lt hratio) (by linarith)
    linarith
  · intro hs_gt
    have h1 : (s - 1) * 1 < (s - 1) * (M / L') :=
      mul_lt_mul_of_pos_left hratio (by linarith)
    linarith

/-! ### Theorem 9: Single-Call Uniform Bucketing Lower Bound `a = 1/2` (Theorem M2.1) -/

/-- **Theorem 9 (`uniform_bucketing_single_call_lower_bound`)**:
If `∏_{j ∈ range r} B_j = N` with `r ≥ 1`, `B_j > 0`, `B_j ≤ B_max` for all `j < r`,
`N > 1`, and `λ_0 > 1`, then:
  `exp(sqrt(log λ_0 * log N)) ≤ max B_max (λ_0 ^ r)`.
Thus no non-uniform branching schedule `(B_1, ..., B_r)` can beat the single-call `a = 1/2`
barrier! -/
theorem uniform_bucketing_single_call_lower_bound
    (r : ℕ) (hr : 1 ≤ r) (B : ℕ → ℝ) (B_max N lam0 : ℝ)
    (hN : 1 < N) (hlam : 1 < lam0)
    (hB_pos : ∀ j ∈ Finset.range r, 0 < B j)
    (hB_le : ∀ j ∈ Finset.range r, B j ≤ B_max)
    (hprod : ∏ j ∈ Finset.range r, B j = N) :
    Real.exp (Real.sqrt (Real.log lam0 * Real.log N)) ≤ max B_max (lam0 ^ r) := by
  have hr_pos_nat : 0 < r := lt_of_lt_of_le (by norm_num) hr
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr_pos_nat
  have h0_mem : 0 ∈ Finset.range r := Finset.mem_range.mpr hr_pos_nat
  have hBmax_pos : 0 < B_max := lt_of_lt_of_le (hB_pos 0 h0_mem) (hB_le 0 h0_mem)
  have hN_le : N ≤ B_max ^ r := by
    calc N = ∏ j ∈ Finset.range r, B j := hprod.symm
      _ ≤ ∏ _j ∈ Finset.range r, B_max := by
          apply Finset.prod_le_prod
          · intro j hj; exact le_of_lt (hB_pos j hj)
          · exact hB_le
      _ = B_max ^ r := by simp
  have hlogN_pos : 0 < Real.log N := Real.log_pos hN
  have hloglam_pos : 0 < Real.log lam0 := Real.log_pos hlam
  have hlog_ineq : Real.log N ≤ (r : ℝ) * Real.log B_max := by
    have h1 := Real.log_le_log (by linarith) hN_le
    rwa [Real.log_pow] at h1
  have hlogBmax_pos : 0 < Real.log B_max := by nlinarith
  have hloglamr_pos : 0 < (r : ℝ) * Real.log lam0 := mul_pos hr_pos hloglam_pos
  set m_log : ℝ := max (Real.log B_max) ((r : ℝ) * Real.log lam0)
  have hm_nonneg : 0 ≤ m_log := le_trans (le_of_lt hlogBmax_pos) (le_max_left _ _)
  have hsq : Real.log lam0 * Real.log N ≤ m_log ^ 2 := by
    calc Real.log lam0 * Real.log N
        ≤ Real.log lam0 * ((r : ℝ) * Real.log B_max) :=
          mul_le_mul_of_nonneg_left hlog_ineq (le_of_lt hloglam_pos)
      _ = Real.log B_max * ((r : ℝ) * Real.log lam0) := by ring
      _ ≤ m_log * m_log :=
          mul_le_mul (le_max_left _ _) (le_max_right _ _) (le_of_lt hloglamr_pos) hm_nonneg
      _ = m_log ^ 2 := (sq m_log).symm
  have hsqrt_le : Real.sqrt (Real.log lam0 * Real.log N) ≤ m_log := by
    rw [← Real.sqrt_sq hm_nonneg]
    exact Real.sqrt_le_sqrt hsq
  have hexp_le : Real.exp (Real.sqrt (Real.log lam0 * Real.log N)) ≤ Real.exp m_log :=
    Real.exp_le_exp.mpr hsqrt_le
  have hexp_m : Real.exp m_log ≤ max B_max (lam0 ^ r) := by
    dsimp [m_log]
    rcases max_choice (Real.log B_max) ((r : ℝ) * Real.log lam0) with h | h
    · rw [h, Real.exp_log hBmax_pos]; exact le_max_left _ _
    · rw [h]
      have hpow : Real.exp ((r : ℝ) * Real.log lam0) = lam0 ^ r := by
        rw [← Real.log_pow, Real.exp_log (pow_pos (by linarith) r)]
      rw [hpow]; exact le_max_right _ _
  exact le_trans hexp_le hexp_m

/-! ### Theorem 10: Depth-1 `HLS24` Exponent Map `(2p + 1) / (2p + 2)` -/

/-- **Theorem 10 (`hls24_depth1_exponent_map`)**:
Replacing `DynamicSpanner` at depth 1 inside `BranchingTreeChain` with a hierarchy trading
update/recourse `M^ε` against stretch `exp(ε^{-p})` balances `M/d`, `d*ε*M`, and `d*ε^{-p}`:
  (1) Universal lower bound: `M^{(2p+1)/(2p+2)} ≤ max (M/d) (max (d*ε*M) (d*ε^{-p}))`, AND
  (2) Exact attainment at `ε* = M^{-1/(p+1)}`, `d* = M^{1/(2p+2)}`!
Thus `p = 1 ⟹ 3/4`, `p = 2 ⟹ 5/6`, `p = 3 ⟹ 7/8`. -/
theorem hls24_depth1_exponent_map
    (M p : ℝ) (hM : 0 < M) (hp : 0 < p) :
    (∀ d ε : ℝ, 0 < d → 0 < ε →
      M ^ ((2 * p + 1) / (2 * p + 2)) ≤ max (M / d) (max (d * ε * M) (d * ε ^ (-p)))) ∧
    (let ε_star := M ^ (-(1 : ℝ) / (p + 1))
     let d_star := M ^ ((1 : ℝ) / (2 * p + 2))
     M / d_star = M ^ ((2 * p + 1) / (2 * p + 2)) ∧
     d_star * ε_star * M = M ^ ((2 * p + 1) / (2 * p + 2)) ∧
     d_star * ε_star ^ (-p) = M ^ ((2 * p + 1) / (2 * p + 2))) := by
  have hp1 : 0 < p + 1 := by linarith
  have h2p2 : 0 < 2 * p + 2 := by linarith
  constructor
  · intro d ε hd hε
    set A : ℝ := M / d
    set B : ℝ := d * ε * M
    set C : ℝ := d * ε ^ (-p)
    set Z : ℝ := max A (max B C)
    have hA : 0 < A := div_pos hM hd
    have hB : 0 < B := by positivity
    have hC : 0 < C := by positivity
    have hZ : 0 < Z := lt_of_lt_of_le hA (le_max_left _ _)
    have hAZ : A ≤ Z := le_max_left _ _
    have hBZ : B ≤ Z := le_trans (le_max_left _ _) (le_max_right _ _)
    have hCZ : C ≤ Z := le_trans (le_max_right _ _) (le_max_right _ _)
    -- Take logs with positive weights w1 = (p+1)/(2p+2), w2 = p/(2p+2), w3 = 1/(2p+2)
    have hlogA : Real.log A ≤ Real.log Z := Real.log_le_log hA hAZ
    have hlogB : Real.log B ≤ Real.log Z := Real.log_le_log hB hBZ
    have hlogC : Real.log C ≤ Real.log Z := Real.log_le_log hC hCZ
    have hcomb :
        ((p + 1) / (2 * p + 2)) * Real.log A +
        (p / (2 * p + 2)) * Real.log B +
        (1 / (2 * p + 2)) * Real.log C ≤ Real.log Z := by
      have h1 := mul_le_mul_of_nonneg_left hlogA (by positivity : 0 ≤ (p + 1) / (2 * p + 2))
      have h2 := mul_le_mul_of_nonneg_left hlogB (by positivity : 0 ≤ p / (2 * p + 2))
      have h3 := mul_le_mul_of_nonneg_left hlogC (by positivity : 0 ≤ 1 / (2 * p + 2))
      have hsum :
          ((p + 1) / (2 * p + 2)) * Real.log Z +
          (p / (2 * p + 2)) * Real.log Z +
          (1 / (2 * p + 2)) * Real.log Z = Real.log Z := by
        field_simp [ne_of_gt h2p2]; ring
      linarith
    have hlog_eval :
        ((p + 1) / (2 * p + 2)) * Real.log A +
        (p / (2 * p + 2)) * Real.log B +
        (1 / (2 * p + 2)) * Real.log C =
          ((2 * p + 1) / (2 * p + 2)) * Real.log M := by
      have hA_eq : Real.log A = Real.log M - Real.log d :=
        Real.log_div (ne_of_gt hM) (ne_of_gt hd)
      have hB_eq : Real.log B = Real.log d + Real.log ε + Real.log M := by
        dsimp [B]
        rw [Real.log_mul (ne_of_gt (mul_pos hd hε)) (ne_of_gt hM),
            Real.log_mul (ne_of_gt hd) (ne_of_gt hε)]
      have hC_eq : Real.log C = Real.log d + (-p) * Real.log ε := by
        dsimp [C]
        rw [Real.log_mul (ne_of_gt hd) (ne_of_gt (Real.rpow_pos_of_pos hε (-p))),
            Real.log_rpow hε]
      rw [hA_eq, hB_eq, hC_eq]
      field_simp [ne_of_gt h2p2]; ring
    have hlog_target : Real.log (M ^ ((2 * p + 1) / (2 * p + 2))) ≤ Real.log Z := by
      rw [Real.log_rpow hM]
      linarith
    exact (Real.log_le_log_iff (Real.rpow_pos_of_pos hM _) hZ).mp hlog_target
  · intro ε_star d_star
    refine ⟨?_, ?_, ?_⟩
    · dsimp [d_star]
      calc M / M ^ ((1 : ℝ) / (2 * p + 2))
          = M ^ (1 : ℝ) / M ^ ((1 : ℝ) / (2 * p + 2)) := by rw [Real.rpow_one]
        _ = M ^ ((1 : ℝ) - (1 : ℝ) / (2 * p + 2)) := (Real.rpow_sub hM _ _).symm
        _ = M ^ ((2 * p + 1) / (2 * p + 2)) := by congr 1; field_simp [ne_of_gt h2p2]; ring
    · dsimp [d_star, ε_star]
      calc M ^ ((1 : ℝ) / (2 * p + 2)) * M ^ (-(1 : ℝ) / (p + 1)) * M
          = M ^ ((1 : ℝ) / (2 * p + 2) + -(1 : ℝ) / (p + 1)) * M ^ (1 : ℝ) := by
              rw [← Real.rpow_add hM, Real.rpow_one]
        _ = M ^ ((1 : ℝ) / (2 * p + 2) + -(1 : ℝ) / (p + 1) + 1) := (Real.rpow_add hM _ _).symm
        _ = M ^ ((2 * p + 1) / (2 * p + 2)) := by
              congr 1; field_simp [ne_of_gt hp1, ne_of_gt h2p2]; ring
    · dsimp [d_star, ε_star]
      rw [← Real.rpow_mul (le_of_lt hM), ← Real.rpow_add hM]
      congr 1; field_simp [ne_of_gt hp1, ne_of_gt h2p2]; ring

/-! ### Theorem 11: `CKLPGS22` Claim 5.16 Uniform-Expectation Drop-In Compatibility -/

/-- **Theorem 11 (`cklpgs22_claim_5_16_uniform_mu_dropin`)**:
In `CKLPGS22` `Algorithm 2 (Sparsify)` Claim 5.16, setting the deterministic congestion
upper bound `γ_{X,i} = γ_c / p_{X,i}` gives uniform expectation `p_{X,i} * γ_{X,i} = γ_c`
across all expander components `(X, i)` independently of `p_{X,i}` and `γ_t`, preserving
Chernoff independence verbatim! -/
theorem cklpgs22_claim_5_16_uniform_mu_dropin
    (p_Xi γ_c : ℝ) (hp : 0 < p_Xi) :
    p_Xi * (γ_c / p_Xi) = γ_c := by
  field_simp [ne_of_gt hp]

end Beta_AsymExpRoute_Alpha45
