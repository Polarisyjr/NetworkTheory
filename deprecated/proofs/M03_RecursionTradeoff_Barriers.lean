import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

/-!
# Module 3: Recursion Trade-Off, Doubly-Exponential Bypass, L2 Heavy-Hitter Wall, & uMv Gap Cap

Formally verifies:
1. `same_scale_recursion_lower_bound`: For all `m > 1, γ > 1, d > 0`,
   `max (m ^ (1 / d)) (γ ^ d) ≥ exp (sqrt (log m * log γ))`.
2. `doubly_exponential_polylog_stretch`: For `n > e, c > 0`, with `d = log (log n) / log 2`,
   `c ^ d = (log n) ^ (log c / log 2)` (true polylog(n) stretch!).
3. `l2_heavy_hitter_tradeoff`: For all `m > 0, K > 0`,
   `m * K ^ 2 + m ^ (3 / 2 : ℝ) / K ≥ m ^ (4 / 3 : ℝ)` (exact `Ω(m^(4/3))` barrier of Route C Sec 1).
4. `elementwise_umv_gap_cap`: Any elementwise uMv encoding of `|g + Pv(b2) - Pu(b1)|`
   bounded by `M` on `{(false,false), (false,true), (true,false)}` is bounded by `3 * M`
   on `(true, true)` — strictly sharper than the `5 * M` bound in Route A Sec 4!
-/

open Real

namespace TCSNetwork.Barriers

/-- Theorem 3.1 (Same-Scale Recursion Lower Bound, Phase 2 Sec 3 & Route B Sec 1):
For any `m > 1`, per-level stretch `γ > 1`, and recursion depth `d > 0`,
`max (m ^ (1 / d)) (γ ^ d) ≥ exp (√(log m * log γ))`. -/
theorem same_scale_recursion_lower_bound
    {m γ d : ℝ} (hm : 1 < m) (hγ : 1 < γ) (hd : 0 < d) :
    exp (√(log m * log γ)) ≤ max (m ^ (1 / d)) (γ ^ d) := by
  have hm_pos : 0 < m := by linarith
  have hγ_pos : 0 < γ := by linarith
  have hlm : 0 < log m := log_pos hm
  have hlγ : 0 < log γ := log_pos hγ
  have hprod_nonneg : 0 ≤ log m * log γ := le_of_lt (mul_pos hlm hlγ)
  -- Key algebraic fact: √(log m * log γ) ≤ max (log m / d) (d * log γ)
  have hlog_max : √(log m * log γ) ≤ max (log m / d) (d * log γ) := by
    set a := log m / d
    set b := d * log γ
    have ha : 0 ≤ a := le_of_lt (div_pos hlm hd)
    have hb : 0 ≤ b := le_of_lt (mul_pos hd hlγ)
    have hab : a * b = log m * log γ := by
      simp only [a, b]
      field_simp [ne_of_gt hd]
      ring
    rw [← hab]
    have hle_max : a * b ≤ (max a b) ^ 2 := by
      have ha_le : a ≤ max a b := le_max_left a b
      have hb_le : b ≤ max a b := le_max_right a b
      have hmax_nonneg : 0 ≤ max a b := le_trans ha ha_le
      nlinarith
    calc √(a * b) ≤ √((max a b) ^ 2) := sqrt_le_sqrt hle_max
      _ = max a b := sqrt_sq (le_trans ha (le_max_left a b))
  -- Exponentiate both sides:
  calc exp (√(log m * log γ))
      ≤ exp (max (log m / d) (d * log γ)) := exp_le_exp.mpr hlog_max
    _ = max (exp (log m / d)) (exp (d * log γ)) := by
        rcases le_total (log m / d) (d * log γ) with h | h
        · rw [max_eq_right h, max_eq_right (exp_le_exp.mpr h)]
        · rw [max_eq_left h, max_eq_left (exp_le_exp.mpr h)]
    _ = max (m ^ (1 / d)) (γ ^ d) := by
        congr 1
        · rw [rpow_def_of_pos hm_pos]
          congr 1; ring
        · rw [rpow_def_of_pos hγ_pos]
          congr 1; ring

/-- Theorem 3.2 (Doubly-Exponential Polylog Stretch Bypass, Route B Sec 2.1):
With `d = log (log n) / log 2` levels (`n > e`, so `log n > 1`) and constant
stretch `c > 0` per level, `c ^ d = (log n) ^ (log c / log 2)` (polylogarithmic in `n`). -/
theorem doubly_exponential_polylog_stretch
    {n c : ℝ} (hn : exp 1 < n) (hc : 0 < c) :
    c ^ (log (log n) / log 2) = (log n) ^ (log c / log 2) := by
  have hlogn_gt1 : 1 < log n := by
    have := log_lt_log (exp_pos 1) hn
    rwa [log_exp] at this
  have hlogn_pos : 0 < log n := by linarith
  rw [rpow_def_of_pos hc, rpow_def_of_pos hlogn_pos]
  congr 1
  ring

/-- Theorem 3.3 (L2-IPM Heavy-Hitter Trade-Off Barrier, Route C Sec 1):
For all `m > 0` and batch size `K > 0`,
`m * K^2 + m^(3/2) / K ≥ m^(4/3)`. (In fact `≥ (3/2) * 2^(1/3) * m^(4/3)` by AM-GM on 3 terms.) -/
theorem l2_heavy_hitter_tradeoff {m K : ℝ} (hm : 0 < m) (hK : 0 < K) :
    m ^ (4 / 3 : ℝ) ≤ m * K ^ 2 + m ^ (3 / 2 : ℝ) / K := by
  -- Use 3-term AM-GM: x + y + y ≥ 3 * (x * y^2)^(1/3)
  -- Here x = m * K^2, y = (1/2) * m^(3/2) / K, so x * y^2 = (1/4) * m^4.
  -- Even simpler without 3-term AM-GM: prove `a^3 + b^3 + b^3 ≥ 3 * a * b^2`!
  set a := (m * K ^ 2) ^ (1 / 3 : ℝ)
  set b := (m ^ (3 / 2 : ℝ) / (2 * K)) ^ (1 / 3 : ℝ)
  have ha_pos : 0 < a := rpow_pos_of_pos (mul_pos hm (sq_pos_of_pos hK)) _
  have hb_pos : 0 < b := rpow_pos_of_pos (div_pos (rpow_pos_of_pos hm _) (by positivity)) _
  have ha3 : a ^ 3 = m * K ^ 2 := by
    simp only [a]
    rw [← rpow_natCast, ← rpow_mul (le_of_lt (mul_pos hm (sq_pos_of_pos hK)))]
    norm_num
  have hb3 : b ^ 3 = m ^ (3 / 2 : ℝ) / (2 * K) := by
    simp only [b]
    rw [← rpow_natCast, ← rpow_mul (le_of_lt (div_pos (rpow_pos_of_pos hm _) (by positivity)))]
    norm_num
  -- Elementary polynomial AM-GM: a^3 + 2 b^3 - 3 a b^2 = (a - b)^2 * (a + 2 b) ≥ 0
  have hamgm : 3 * a * b ^ 2 ≤ a ^ 3 + 2 * b ^ 3 := by
    have hfac : a ^ 3 + 2 * b ^ 3 - 3 * a * b ^ 2 = (a - b) ^ 2 * (a + 2 * b) := by ring
    have hnonneg : 0 ≤ (a - b) ^ 2 * (a + 2 * b) := mul_nonneg (sq_nonneg _) (by linarith)
    linarith
  have hsum : a ^ 3 + 2 * b ^ 3 = m * K ^ 2 + m ^ (3 / 2 : ℝ) / K := by
    rw [ha3, hb3]
    field_simp [ne_of_gt hK]
    ring
  -- Compute (a * b^2)^3 = (1/4) * m^4, so (3 * a * b^2)^3 = (27/4) * m^4 ≥ m^4 = (m^(4/3))^3!
  have hcube : (3 * a * b ^ 2) ^ 3 = (27 / 4 : ℝ) * m ^ 4 := by
    have h1 : (3 * a * b ^ 2) ^ 3 = 27 * (a ^ 3) * (b ^ 3) ^ 2 := by ring
    rw [h1, ha3, hb3]
    have hm3 : (m ^ (3 / 2 : ℝ)) ^ 2 = m ^ 3 := by
      rw [← rpow_natCast, ← rpow_mul (le_of_lt hm)]
      norm_num
      exact rpow_natCast m 3
    rw [div_pow, hm3]
    field_simp [ne_of_gt hK]
    ring
  have hm43_cube : (m ^ (4 / 3 : ℝ)) ^ 3 = m ^ 4 := by
    rw [← rpow_natCast, ← rpow_mul (le_of_lt hm)]
    norm_num
    exact rpow_natCast m 4
  have hle_cubes : (m ^ (4 / 3 : ℝ)) ^ 3 ≤ (3 * a * b ^ 2) ^ 3 := by
    rw [hm43_cube, hcube]
    have hm4_pos : 0 < m ^ 4 := pow_pos hm 4
    linarith
  have hm43_le : m ^ (4 / 3 : ℝ) ≤ 3 * a * b ^ 2 := by
    by_contra hlt
    push_neg at hlt
    have hpos_rhs : 0 ≤ 3 * a * b ^ 2 := by positivity
    have h3 : (3 * a * b ^ 2) ^ 3 < (m ^ (4 / 3 : ℝ)) ^ 3 :=
      pow_lt_pow_left₀ hlt hpos_rhs (by norm_num)
    linarith
  linarith

/-- Theorem 3.4 (Sharp Elementwise uMv Gap Cap = 3, tightening Route A Sec 4):
For any edge offset `g` and vertex potential encodings `Pu, Pv : Bool → ℝ`,
if `|g + Pv b2 - Pu b1| ≤ M` on all three zero-pairs `(false,false)`, `(false,true)`, `(true,false)`,
then necessarily `|g + Pv true - Pu true| ≤ 3 * M`. -/
theorem elementwise_umv_gap_cap
    {g M : ℝ} (Pu Pv : Bool → ℝ)
    (h00 : |g + Pv false - Pu false| ≤ M)
    (h10 : |g + Pv false - Pu true| ≤ M)
    (h01 : |g + Pv true - Pu false| ≤ M) :
    |g + Pv true - Pu true| ≤ 3 * M := by
  have hid :
      g + Pv true - Pu true
        = (g + Pv true - Pu false) + (g + Pv false - Pu true) - (g + Pv false - Pu false) := by
    ring
  rw [hid]
  have htri1 := abs_sub ((g + Pv true - Pu false) + (g + Pv false - Pu true))
    (g + Pv false - Pu false)
  have htri2 := abs_add_le (g + Pv true - Pu false) (g + Pv false - Pu true)
  linarith

end TCSNetwork.Barriers
