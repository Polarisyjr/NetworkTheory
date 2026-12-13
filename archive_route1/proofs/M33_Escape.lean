import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

namespace Route1.Escape

theorem slack_bound_if_stationary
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

theorem count_given_disjoint_escape_intervals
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

end Route1.Escape
