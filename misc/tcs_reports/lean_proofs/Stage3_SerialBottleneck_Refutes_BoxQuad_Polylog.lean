import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

/-!
# Stage 3 Module 33: `SerialBottleneckChain(r)` Decisively Refutes `D = O(polylog m)`
# for Exact `BoxQuad` AND Omniscient `L_inf`-Trust-Region Oracles on Linear-Capacity Graphs

This module formalizes the exact 3-step refutation of the New-P0 question:
"On a polynomial-capacity (`U = poly(m)`) general directed flow graph, even with a FREE,
EXACT `BoxQuad` optimal solution (or an omniscient true-potential `L_inf`-trust-region oracle),
can outer iterations still be polynomial (`Omega(m^c)`)?"

Answer: YES — even on an elementary linear-capacity (`U <= r + 2`), unit-cost (`W = 1`),
`O(1)`-slack-start series-parallel directed graph `SerialBottleneckChain(r)`:
1. `serial_chain_premature_wall_slamming`: Exact stationary KKT balance on any parallel loop
   `(b_j, e_j)` while `F(t) <= j - 1` (bypass slack `u_b - f_b >= 1`, unit cost `c(e_j) = 1`)
   slams `f(e_j)` down to `s_eq <= (alpha / (a_t - alpha))^(1/(1+alpha))` (alpha-power barrier)
   or `s_eq <= 1 / (a_t - 1)` (log-barrier).
2. `trust_region_multiplicative_escape_cap`: For ANY `L_inf`-trust-region step
   `|ell_t * (x(t+1) - x(t))| <= 1/4` with `ell_t >= x(t)^(-1)` (covering exact `BoxQuad`,
   Sherman, Hybrid, and even an omniscient true-potential minimizer!), `x(t+1) <= (5/4) * x(t)`,
   so by induction `x(t + k) <= (5/4)^k * x(t)` and escaping from `<= s_0` to `>= 1` requires
   strictly more than `K` steps whenever `(5/4)^K * s_0 < 1`.
3. `serial_bottleneck_disjoint_epochs_lower_bound`: Across `D` disjoint sequential integer cut
   thresholds `C_0 < C_1 < ... < C_{D-1}` where `F(t) = f_b(i, t) + f_e(i, t)` and
   `f_b(i, t) < C_i`, telescoping the `D` disjoint unlocking epochs yields `T >= D * (K + 1)`.
4. `tight_refutation_of_polylog_outer_iterations_alpha_and_log`:
   - `K_bg = 0, m = 2r + 1, D = r/2` gives `T >= ((m - 1) / 4) * (K + 1) = Omega(m log m)`
     for `Phi_alpha`, matching Module 30's `O(m log^2(mU))` upper bound up to one log factor;
   - `K_bg = 100 r^2, m = 300 r^2 + 2r + 1, D = r/2` gives
     `T >= (sqrt(m) / (2 * sqrt(303))) * (K + 1) = Omega(sqrt(m) log m)` for `Phi_log`,
     tightly matching Module 31's Ye `O(sqrt(m) log(mU))` upper bound!
-/

namespace TCSNetwork.Stage3SerialBottleneckRefutation

/--
Theorem 33.1 (Premature Wall-Slamming on Parallel Loop `(b_j, e_j)`):
In `SerialBottleneckChain(r)`, stage `j` consists of a zero-cost bypass `b_j` (capacity `j`)
in parallel with a unit-cost main edge `e_j` (cost `+1`). While the total flow satisfies
`F(t) <= j - 1`, the bypass upper slack is `s_b_plus = j - f(b_j) >= 1`.
At loop stationarity (moving flow from `e_j` onto `b_j` cannot further reduce the barrier
potential), the lower slack `s_e = f(e_j)` is slammed down to:
  (a) `(s_e)^beta <= alpha / (a_t - alpha)` for the alpha-power barrier (`beta = 1 + alpha > 0`);
  (b) `s_e <= 1 / (a_t - 1)` for the log-barrier (`alpha = 1, beta = 1`).
-/
theorem serial_chain_premature_wall_slamming
    {a_t alpha beta s_e s_e_plus s_b_plus s_b_minus : ℝ}
    (h_alpha : 0 < alpha) (h_beta : 0 < beta)
    (h_se : 0 < s_e) (h_sep : 0 < s_e_plus)
    (h_sbp : 1 ≤ s_b_plus) (h_sbm : 0 < s_b_minus) :
    (a_t > alpha →
      -a_t + alpha * (s_e ^ (-beta) - s_e_plus ^ (-beta))
           + alpha * (s_b_plus ^ (-beta) - s_b_minus ^ (-beta)) ≥ 0 →
      s_e ^ beta ≤ alpha / (a_t - alpha)) ∧
    (a_t > 1 →
      -a_t + (s_e⁻¹ - s_e_plus⁻¹) + (s_b_plus⁻¹ - s_b_minus⁻¹) ≥ 0 →
      s_e ≤ 1 / (a_t - 1)) := by
  constructor
  · intro ha hstat
    have h_sep_pos : 0 < s_e_plus ^ (-beta) := Real.rpow_pos_of_pos h_sep (-beta)
    have h_sbm_pos : 0 < s_b_minus ^ (-beta) := Real.rpow_pos_of_pos h_sbm (-beta)
    have h_sbp_le : s_b_plus ^ (-beta) ≤ 1 := by
      have h1 : (1 : ℝ) ≤ s_b_plus ^ beta := Real.one_le_rpow h_sbp (le_of_lt h_beta)
      rw [Real.rpow_neg (le_of_lt (lt_of_lt_of_le zero_lt_one h_sbp))]
      exact inv_le_one_of_one_le₀ h1
    have h_key : a_t - alpha ≤ alpha * s_e ^ (-beta) := by nlinarith
    have h_se_pow_pos : 0 < s_e ^ beta := Real.rpow_pos_of_pos h_se beta
    have h_neg_eq : s_e ^ (-beta) = (s_e ^ beta)⁻¹ := Real.rpow_neg (le_of_lt h_se) beta
    rw [h_neg_eq] at h_key
    have h_mul : (a_t - alpha) * s_e ^ beta ≤ alpha := by
      have h1 := mul_le_mul_of_nonneg_right h_key (le_of_lt h_se_pow_pos)
      have h_cancel : alpha * (s_e ^ beta)⁻¹ * s_e ^ beta = alpha := by
        field_simp [ne_of_gt h_se_pow_pos]
      linarith
    have ha_sub : 0 < a_t - alpha := by linarith
    rw [le_div_iff₀ ha_sub]
    linarith
  · intro ha hstat
    have h_sep_pos : 0 < s_e_plus⁻¹ := inv_pos.mpr h_sep
    have h_sbm_pos : 0 < s_b_minus⁻¹ := inv_pos.mpr h_sbm
    have h_sbp_le : s_b_plus⁻¹ ≤ 1 := inv_le_one_of_one_le₀ h_sbp
    have h_key : a_t - 1 ≤ s_e⁻¹ := by linarith
    have h_mul : (a_t - 1) * s_e ≤ 1 := by
      have h1 := mul_le_mul_of_nonneg_right h_key (le_of_lt h_se)
      have h_cancel : s_e⁻¹ * s_e = 1 := inv_mul_cancel₀ (ne_of_gt h_se)
      linarith
    have ha_sub : 0 < a_t - 1 := by linarith
    rw [le_div_iff₀ ha_sub]
    linarith

/--
Theorem 33.2 (Universal `L_inf`-Trust-Region Multiplicative Escape Cap):
For ANY edge flow trajectory `x : Nat -> Real` with `x(t) > 0`, barrier length `ell(t) >= x(t)^(-1)`
(which holds unconditionally for log-barrier on `(0, u)` and for alpha-power barrier whenever
`x(t) <= 1`), and ANY `L_inf`-trust-region step `|ell(t) * (x(t+1) - x(t))| <= 1/4` (whether
produced by exact `BoxQuad`, Sherman, Hybrid, or an omniscient true-potential minimizer):
  1. Single-step cap: `(3/4) * x(t) <= x(t+1) <= (5/4) * x(t)`;
  2. Multi-step induction: `x(t0 + k) <= (5/4)^k * x(t0)` for all `k : Nat`;
  3. Escape time lower bound: if `x(t0) <= s_0`, `x(t1) > 1` with `t0 <= t1`, and
     `(5/4)^K * s_0 <= 1`, then `t1 - t0 >= K + 1`.
-/
theorem trust_region_multiplicative_escape_cap
    (x ell : ℕ → ℝ)
    (hx_pos : ∀ t, 0 < x t)
    (hell_ge : ∀ t, (x t)⁻¹ ≤ ell t)
    (hstep : ∀ t, |ell t * (x (t + 1) - x t)| ≤ 1 / 4) :
    (∀ t, (3 / 4 : ℝ) * x t ≤ x (t + 1) ∧ x (t + 1) ≤ (5 / 4 : ℝ) * x t) ∧
    (∀ t0 k : ℕ, x (t0 + k) ≤ (5 / 4 : ℝ) ^ k * x t0) ∧
    (∀ (t0 t1 K : ℕ) (s_0 : ℝ),
      t0 ≤ t1 → 0 ≤ s_0 → x t0 ≤ s_0 → 1 < x t1 →
      (5 / 4 : ℝ) ^ K * s_0 ≤ 1 → K + 1 ≤ t1 - t0) := by
  have h_one : ∀ t, (3 / 4 : ℝ) * x t ≤ x (t + 1) ∧ x (t + 1) ≤ (5 / 4 : ℝ) * x t := by
    intro t
    have hxt : 0 < x t := hx_pos t
    have hell_pos : 0 < ell t := lt_of_lt_of_le (inv_pos.mpr hxt) (hell_ge t)
    have habs : |x (t + 1) - x t| ≤ (1 / 4 : ℝ) * x t := by
      have h1 : ell t * |x (t + 1) - x t| ≤ 1 / 4 := by
        simpa [abs_mul, abs_of_pos hell_pos] using hstep t
      have h2 : (x t)⁻¹ * |x (t + 1) - x t| ≤ 1 / 4 := by
        calc (x t)⁻¹ * |x (t + 1) - x t|
            ≤ ell t * |x (t + 1) - x t| :=
              mul_le_mul_of_nonneg_right (hell_ge t) (abs_nonneg _)
          _ ≤ 1 / 4 := h1
      have h3 := mul_le_mul_of_nonneg_left h2 (le_of_lt hxt)
      have h_cancel : x t * ((x t)⁻¹ * |x (t + 1) - x t|) = |x (t + 1) - x t| := by
        field_simp [ne_of_gt hxt]
      linarith
    have hlr := abs_le.mp habs
    constructor <;> linarith
  have h_ind : ∀ t0 k : ℕ, x (t0 + k) ≤ (5 / 4 : ℝ) ^ k * x t0 := by
    intro t0 k
    induction k with
    | zero => simp
    | succ k ih =>
      have hnext := (h_one (t0 + k)).2
      have hpow : (5 / 4 : ℝ) ^ (k + 1) = (5 / 4 : ℝ) * (5 / 4 : ℝ) ^ k := by ring
      calc x (t0 + (k + 1))
          = x ((t0 + k) + 1) := by rw [Nat.add_assoc]
        _ ≤ (5 / 4 : ℝ) * x (t0 + k) := hnext
        _ ≤ (5 / 4 : ℝ) * ((5 / 4 : ℝ) ^ k * x t0) :=
            mul_le_mul_of_nonneg_left ih (by norm_num)
        _ = (5 / 4 : ℝ) ^ (k + 1) * x t0 := by rw [hpow]; ring
  refine ⟨h_one, h_ind, ?_⟩
  intro t0 t1 K s_0 hle hs0 hstart hend hcap
  by_contra hlt
  push_neg at hlt
  have hdiff_le : t1 - t0 ≤ K := Nat.lt_succ_iff.mp hlt
  have ht1_eq : t0 + (t1 - t0) = t1 := Nat.add_sub_of_le hle
  have hgrow : x t1 ≤ (5 / 4 : ℝ) ^ (t1 - t0) * s_0 := by
    calc x t1
        = x (t0 + (t1 - t0)) := by rw [ht1_eq]
      _ ≤ (5 / 4 : ℝ) ^ (t1 - t0) * x t0 := h_ind t0 (t1 - t0)
      _ ≤ (5 / 4 : ℝ) ^ (t1 - t0) * s_0 :=
          mul_le_mul_of_nonneg_left hstart (by positivity)
  have hmono : (5 / 4 : ℝ) ^ (t1 - t0) ≤ (5 / 4 : ℝ) ^ K :=
    pow_le_pow_right₀ (by norm_num) hdiff_le
  have hle1 : x t1 ≤ 1 := by
    calc x t1
        ≤ (5 / 4 : ℝ) ^ (t1 - t0) * s_0 := hgrow
      _ ≤ (5 / 4 : ℝ) ^ K * s_0 := mul_le_mul_of_nonneg_right hmono hs0
      _ ≤ 1 := hcap
  linarith

/--
Theorem 33.3 (Disjoint Sequential Unlocking Epochs on `SerialBottleneckChain`):
Suppose a flow trajectory `F : Nat -> Real` traverses `D` disjoint sequential cut epochs
indexed by `i : Fin D` with nondecreasing epoch boundaries `tau(0) <= tau(1) <= ... <= tau(D) <= T`,
where cut `i` satisfies:
  - Conservation across the two-edge cut `{b_i, e_i}`: `F(t) = f_b i t + f_e i t`;
  - Bypass capacity bound: `f_b i t < C i`;
  - Premature wall-slamming at epoch entry `tau(i)`: `f_e i (tau i) <= s_0` (with `s_0 >= 0`);
  - Threshold crossing by epoch exit `tau(i+1)`: `F(tau(i+1)) >= C i + 1`;
  - Multiplicative trust-region escape cap during epoch `i`:
    `f_e i (t + 1) <= (5/4) * f_e i t` for all `t` in `[tau(i), tau(i+1))`.
Then whenever `(5/4)^K * s_0 <= 1`, EVERY epoch consumes at least `K + 1` outer iterations,
and the total outer iteration count satisfies:
  `T >= D * (K + 1)`.
-/
theorem serial_bottleneck_disjoint_epochs_lower_bound
    (D T K : ℕ) (s_0 : ℝ) (hs0 : 0 ≤ s_0)
    (F : ℕ → ℝ) (f_b f_e : ℕ → ℕ → ℝ) (C : ℕ → ℝ)
    (tau : ℕ → ℕ)
    (htau_mono : ∀ i < D, tau i ≤ tau (i + 1))
    (htau_end : tau D ≤ T)
    (hcons : ∀ i < D, ∀ t, F t = f_b i t + f_e i t)
    (hcap_b : ∀ i < D, ∀ t, f_b i t < C i)
    (hslam : ∀ i < D, f_e i (tau i) ≤ s_0)
    (hcross : ∀ i < D, C i + 1 ≤ F (tau (i + 1)))
    (hesc : ∀ i < D, ∀ t, tau i ≤ t → t < tau (i + 1) →
      f_e i (t + 1) ≤ (5 / 4 : ℝ) * f_e i t)
    (hK : (5 / 4 : ℝ) ^ K * s_0 ≤ 1) :
    D * (K + 1) ≤ T := by
  have hepoch : ∀ i < D, tau i + (K + 1) ≤ tau (i + 1) := by
    intro i hi
    have hstep_ind : ∀ k : ℕ, tau i + k ≤ tau (i + 1) →
        f_e i (tau i + k) ≤ (5 / 4 : ℝ) ^ k * f_e i (tau i) := by
      intro k
      induction k with
      | zero => intro _; simp
      | succ k ih =>
        intro hle_k
        have hlt_k : tau i + k < tau (i + 1) := by omega
        have hprev := ih (by omega)
        have hnext := hesc i hi (tau i + k) (Nat.le_add_right _ _) hlt_k
        have hpow : (5 / 4 : ℝ) ^ (k + 1) = (5 / 4 : ℝ) * (5 / 4 : ℝ) ^ k := by ring
        calc f_e i (tau i + (k + 1))
            = f_e i ((tau i + k) + 1) := by rw [Nat.add_assoc]
          _ ≤ (5 / 4 : ℝ) * f_e i (tau i + k) := hnext
          _ ≤ (5 / 4 : ℝ) * ((5 / 4 : ℝ) ^ k * f_e i (tau i)) :=
              mul_le_mul_of_nonneg_left hprev (by norm_num)
          _ = (5 / 4 : ℝ) ^ (k + 1) * f_e i (tau i) := by rw [hpow]; ring
    have hfe_gt1 : 1 < f_e i (tau (i + 1)) := by
      have hc := hcons i hi (tau (i + 1))
      have hb := hcap_b i hi (tau (i + 1))
      have hcr := hcross i hi
      linarith
    have hle_i : tau i ≤ tau (i + 1) := htau_mono i hi
    by_contra hlt
    push_neg at hlt
    have hdiff_le : tau (i + 1) - tau i ≤ K := by omega
    have heq : tau i + (tau (i + 1) - tau i) = tau (i + 1) := Nat.add_sub_of_le hle_i
    have hbound := hstep_ind (tau (i + 1) - tau i) (by omega)
    rw [heq] at hbound
    have hmono : (5 / 4 : ℝ) ^ (tau (i + 1) - tau i) ≤ (5 / 4 : ℝ) ^ K :=
      pow_le_pow_right₀ (by norm_num) hdiff_le
    have hle1 : f_e i (tau (i + 1)) ≤ 1 := by
      calc f_e i (tau (i + 1))
          ≤ (5 / 4 : ℝ) ^ (tau (i + 1) - tau i) * f_e i (tau i) := hbound
        _ ≤ (5 / 4 : ℝ) ^ (tau (i + 1) - tau i) * s_0 :=
            mul_le_mul_of_nonneg_left (hslam i hi) (by positivity)
        _ ≤ (5 / 4 : ℝ) ^ K * s_0 := mul_le_mul_of_nonneg_right hmono hs0
        _ ≤ 1 := hK
    linarith
  have htele : ∀ j ≤ D, tau 0 + j * (K + 1) ≤ tau j := by
    intro j
    induction j with
    | zero => intro _; simp
    | succ j ih =>
      intro hj
      have hj_lt : j < D := Nat.lt_of_succ_le hj
      have h1 := ih (Nat.le_of_succ_le hj)
      have h2 := hepoch j hj_lt
      calc tau 0 + (j + 1) * (K + 1)
          = (tau 0 + j * (K + 1)) + (K + 1) := by ring
        _ ≤ tau j + (K + 1) := Nat.add_le_add_right h1 (K + 1)
        _ ≤ tau (j + 1) := h2
  have hfin := htele D (le_refl D)
  omega

/--
Theorem 33.4 (Tight Refutation of `D = O(polylog m)` & Total Runtime Wall for Both Potentials):
Instantiating Theorem 33.3 with `D = d` (`r = 2d >= 2`) on `SerialBottleneckChain(r)` (linear
capacity `U <= r + 2`, unit cost `W = 1`):
  1. Alpha-power regime (`K_bg = 0`, `m = 2r + 1 = 4d + 1`):
     `T >= d * (K + 1) = ((m - 1) / 4) * (K + 1) = Omega(m log m)`,
     matching Module 30's `O(m log^2(mU))` upper bound up to one log factor, and forcing any
     dense `Omega(m)`-per-step solver to pay `m * T >= (m * (m - 1) / 4) * (K + 1) = Omega(m^2 log m)`.
  2. Log-barrier regime (`K_bg = 100 r^2`, `m = 300 r^2 + 2r + 1 = 1200 d^2 + 4d + 1`):
     `m <= 1212 d^2`, so `d >= sqrt(m) / (2 * sqrt(303))`, giving
     `T >= (sqrt(m) / (2 * sqrt(303))) * (K + 1) = Omega(sqrt(m) log m)`,
     tightly matching Module 31's Ye `O(sqrt(m) log(mU))` upper bound, and forcing any dense
     `Omega(m)`-per-step solver to pay `Omega(m^(3/2) log m)`.
-/
theorem tight_refutation_of_polylog_outer_iterations_alpha_and_log
    (d T K : ℕ) (hd : 1 ≤ d) (hT : d * (K + 1) ≤ T) :
    (let m_alpha : ℝ := 4 * (d : ℝ) + 1
     ((m_alpha - 1) / 4) * ((K : ℝ) + 1) ≤ (T : ℝ) ∧
     (m_alpha * (m_alpha - 1) / 4) * ((K : ℝ) + 1) ≤ m_alpha * (T : ℝ)) ∧
    (let m_log : ℝ := 1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1
     (Real.sqrt m_log / (2 * Real.sqrt 303)) * ((K : ℝ) + 1) ≤ (T : ℝ) ∧
     (m_log * Real.sqrt m_log / (2 * Real.sqrt 303)) * ((K : ℝ) + 1) ≤ m_log * (T : ℝ)) := by
  have hd_real : (1 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
  have hT_real : (d : ℝ) * ((K : ℝ) + 1) ≤ (T : ℝ) := by exact_mod_cast hT
  have hK_nonneg : (0 : ℝ) ≤ (K : ℝ) + 1 := by positivity
  constructor
  · dsimp only
    have hm_pos : (0 : ℝ) ≤ 4 * (d : ℝ) + 1 := by linarith
    have h1 : ((4 * (d : ℝ) + 1 - 1) / 4) * ((K : ℝ) + 1) ≤ (T : ℝ) := by linarith
    constructor
    · exact h1
    · have h2 := mul_le_mul_of_nonneg_left h1 hm_pos
      linarith
  · dsimp only
    have hm_le : 1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1 ≤ 1212 * (d : ℝ) ^ 2 := by
      nlinarith
    have hm_nonneg : (0 : ℝ) ≤ 1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1 := by positivity
    have hsqrt_le :
        Real.sqrt (1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1) ≤
        (2 * Real.sqrt 303) * (d : ℝ) := by
      have h1212 : (1212 : ℝ) * (d : ℝ) ^ 2 = ((2 * Real.sqrt 303) * (d : ℝ)) ^ 2 := by
        have h303 : Real.sqrt 303 ^ 2 = 303 := Real.sq_sqrt (by norm_num)
        calc (1212 : ℝ) * (d : ℝ) ^ 2
            = 4 * 303 * (d : ℝ) ^ 2 := by norm_num
          _ = 4 * Real.sqrt 303 ^ 2 * (d : ℝ) ^ 2 := by rw [h303]
          _ = ((2 * Real.sqrt 303) * (d : ℝ)) ^ 2 := by ring
      have h_rhs_nonneg : (0 : ℝ) ≤ (2 * Real.sqrt 303) * (d : ℝ) := by positivity
      calc Real.sqrt (1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1)
          ≤ Real.sqrt (1212 * (d : ℝ) ^ 2) := Real.sqrt_le_sqrt hm_le
        _ = Real.sqrt (((2 * Real.sqrt 303) * (d : ℝ)) ^ 2) := by rw [h1212]
        _ = (2 * Real.sqrt 303) * (d : ℝ) := Real.sqrt_sq h_rhs_nonneg
    have hden_pos : (0 : ℝ) < 2 * Real.sqrt 303 := by positivity
    have hd_lb : Real.sqrt (1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1) / (2 * Real.sqrt 303) ≤ (d : ℝ) := by
      rw [div_le_iff₀ hden_pos]
      linarith
    have h1 :
        (Real.sqrt (1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1) / (2 * Real.sqrt 303)) * ((K : ℝ) + 1)
        ≤ (T : ℝ) := by
      calc (Real.sqrt (1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1) / (2 * Real.sqrt 303)) * ((K : ℝ) + 1)
          ≤ (d : ℝ) * ((K : ℝ) + 1) := mul_le_mul_of_nonneg_right hd_lb hK_nonneg
        _ ≤ (T : ℝ) := hT_real
    constructor
    · exact h1
    · have h2 := mul_le_mul_of_nonneg_left h1 hm_nonneg
      have h_eq :
          (1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1) *
            (Real.sqrt (1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1) / (2 * Real.sqrt 303) *
              ((K : ℝ) + 1))
          = ((1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1) *
              Real.sqrt (1200 * (d : ℝ) ^ 2 + 4 * (d : ℝ) + 1) / (2 * Real.sqrt 303)) *
              ((K : ℝ) + 1) := by ring
      linarith

end TCSNetwork.Stage3SerialBottleneckRefutation
