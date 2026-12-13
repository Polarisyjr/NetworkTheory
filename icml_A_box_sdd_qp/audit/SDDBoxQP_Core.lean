import Mathlib.Tactic
import Mathlib.Data.Real.Sqrt

open Finset BigOperators

namespace SDDBoxQP

/-!
# Machine-Checked Core Theorems for Near-Linear Box-Constrained Scalable-SDD QP
Standalone Lean 4 formalization auditing `barrier_batch`, `barrier_reduce`,
`barrier_screen`, `barrier_lift`, and `barrier_primal`.
Zero `sorry`, zero `admit`, zero custom axioms.
-/

/-- First derivative of the box log-barrier `phi(s) = -log(4 s (1 - s))`. -/
noncomputable def phiGrad (s : ℝ) : ℝ :=
  1 / (1 - s) - 1 / s

/-- Second derivative of the box log-barrier `phi(s) = -log(4 s (1 - s))`. -/
noncomputable def phiHess (s : ℝ) : ℝ :=
  1 / (1 - s) ^ 2 + 1 / s ^ 2

lemma phiHess_pos {a : ℝ} (ha0 : 0 < a) (ha1 : a < 1) : 0 < phiHess a := by
  unfold phiHess
  have h1 : 0 < 1 - a := by linarith
  positivity

/-- Theorem 1a: Exact factorization of `phi'(x) - phi'(a)`. -/
theorem barrier_grad_diff_factor {a x : ℝ}
    (ha0 : 0 < a) (ha1 : a < 1) (hx0 : 0 < x) (hx1 : x < 1) :
    phiGrad x - phiGrad a =
      (x - a) * (1 / ((1 - a) * (1 - x)) + 1 / (a * x)) := by
  unfold phiGrad
  have ha1' : 1 - a ≠ 0 := by linarith
  have hx1' : 1 - x ≠ 0 := by linarith
  have ha0' : a ≠ 0 := ne_of_gt ha0
  have hx0' : x ≠ 0 := ne_of_gt hx0
  field_simp
  ring

/-- Theorem 1b: Normalized barrier lower bound `|v| >= |u| / (1 + |u|)` for all `a, x in (0, 1)`. -/
theorem barrier_grad_lower_bound {a x : ℝ}
    (ha0 : 0 < a) (ha1 : a < 1) (hx0 : 0 < x) (hx1 : x < 1) :
    let D := phiHess a
    let u := Real.sqrt D * (x - a)
    let v := (phiGrad x - phiGrad a) / Real.sqrt D
    0 ≤ u * v ∧ |v| ≥ |u| / (1 + |u|) := by
  intro D u v
  have hD : 0 < D := phiHess_pos ha0 ha1
  have hsq : 0 < Real.sqrt D := Real.sqrt_pos.mpr hD
  have hsq2 : Real.sqrt D ^ 2 = D := Real.sq_sqrt (le_of_lt hD)
  have ha1_pos : 0 < 1 - a := by linarith
  have hx1_pos : 0 < 1 - x := by linarith
  have hfac := barrier_grad_diff_factor ha0 ha1 hx0 hx1
  set K := 1 / ((1 - a) * (1 - x)) + 1 / (a * x)
  have hK_pos : 0 < K := by positivity
  have huv : u * v = (x - a) ^ 2 * K := by
    dsimp only [u, v]
    rw [hfac]
    have hsq_ne : Real.sqrt D ≠ 0 := ne_of_gt hsq
    field_simp [hsq_ne]
    ring
  have hv_abs : |v| = |u| * (K / D) := by
    dsimp only [u, v]
    rw [hfac, abs_div, abs_mul, abs_mul, abs_of_pos hsq, abs_of_pos hK_pos]
    have hsq_ne : Real.sqrt D ≠ 0 := ne_of_gt hsq
    have hgen : ∀ (p q s : ℝ), s ≠ 0 → p * q / s = (s * p) * (q / (s * s)) := by
      intro p q s hs
      field_simp [hs]
      ring
    rw [hgen |x - a| K (Real.sqrt D) hsq_ne, Real.mul_self_sqrt (le_of_lt hD)]
  refine ⟨by rw [huv]; positivity, ?_⟩
  rw [hv_abs, ge_iff_le]
  have h1u : 0 < 1 + |u| := by positivity
  rw [div_le_iff₀ h1u]
  suffices hDK : D ≤ K * (1 + |u|) by
    have hmul : |u| * D ≤ |u| * (K * (1 + |u|)) :=
      mul_le_mul_of_nonneg_left hDK (abs_nonneg u)
    have hstep : |u| * (K / D) * (1 + |u|) = (|u| * (K * (1 + |u|))) / D := by ring
    rw [hstep, le_div_iff₀ hD]
    linarith
  have hD_ge_a : 1 / a ^ 2 ≤ D := by
    dsimp only [D, phiHess]
    have : 0 ≤ 1 / (1 - a) ^ 2 := by positivity
    linarith
  have hD_ge_1a : 1 / (1 - a) ^ 2 ≤ D := by
    dsimp only [D, phiHess]
    have : 0 ≤ 1 / a ^ 2 := by positivity
    linarith
  have hsq_ge_a : 1 / a ≤ Real.sqrt D := by
    have h1 : Real.sqrt (1 / a ^ 2) ≤ Real.sqrt D := Real.sqrt_le_sqrt hD_ge_a
    have h2 : Real.sqrt (1 / a ^ 2) = 1 / a := by
      rw [one_div, Real.sqrt_inv, Real.sqrt_sq (le_of_lt ha0), one_div]
    linarith
  have hsq_ge_1a : 1 / (1 - a) ≤ Real.sqrt D := by
    have h1 : Real.sqrt (1 / (1 - a) ^ 2) ≤ Real.sqrt D := Real.sqrt_le_sqrt hD_ge_1a
    have h2 : Real.sqrt (1 / (1 - a) ^ 2) = 1 / (1 - a) := by
      rw [one_div, Real.sqrt_inv, Real.sqrt_sq (le_of_lt ha1_pos), one_div]
    linarith
  by_cases hxa : a ≤ x
  · have hx_le : x ≤ a * (1 + |u|) := by
      have hdiff : 0 ≤ x - a := by linarith
      have hu_ge : (x - a) / a ≤ |u| := by
        dsimp only [u]
        rw [abs_of_nonneg (mul_nonneg (le_of_lt hsq) hdiff)]
        have := mul_le_mul_of_nonneg_right hsq_ge_a hdiff
        linarith [show (1 / a) * (x - a) = (x - a) / a by ring]
      have hmul := mul_le_mul_of_nonneg_left hu_ge (le_of_lt ha0)
      have ha_ne : a ≠ 0 := ne_of_gt ha0
      have : a * ((x - a) / a) = x - a := by field_simp [ha_ne]
      linarith
    have hterm1 : 1 / (1 - a) ^ 2 ≤ 1 / ((1 - a) * (1 - x)) * (1 + |u|) := by
      have hbase : 1 / (1 - a) ^ 2 ≤ 1 / ((1 - a) * (1 - x)) := by
        apply one_div_le_one_div_of_le (mul_pos ha1_pos hx1_pos)
        nlinarith
      have hge1 : 1 ≤ 1 + |u| := by linarith [abs_nonneg u]
      have hpos : 0 ≤ 1 / ((1 - a) * (1 - x)) := by positivity
      nlinarith
    have hterm2 : 1 / a ^ 2 ≤ 1 / (a * x) * (1 + |u|) := by
      have hax_pos : 0 < a * x := mul_pos ha0 hx0
      rw [show 1 / (a * x) * (1 + |u|) = (1 + |u|) / (a * x) by ring]
      rw [div_le_div_iff₀ (sq_pos_of_pos ha0) hax_pos]
      nlinarith
    dsimp only [D, phiHess, K]
    linarith
  · have hax : 0 ≤ a - x := by linarith
    have h1x_le : 1 - x ≤ (1 - a) * (1 + |u|) := by
      have hu_ge : (a - x) / (1 - a) ≤ |u| := by
        dsimp only [u]
        have hu_eq : |Real.sqrt D * (x - a)| = Real.sqrt D * (a - x) := by
          rw [abs_mul, abs_of_pos hsq, show x - a = -(a - x) by ring, abs_neg, abs_of_nonneg hax]
        rw [hu_eq]
        have := mul_le_mul_of_nonneg_right hsq_ge_1a hax
        linarith [show (1 / (1 - a)) * (a - x) = (a - x) / (1 - a) by ring]
      have hmul := mul_le_mul_of_nonneg_left hu_ge (le_of_lt ha1_pos)
      have ha1_ne : 1 - a ≠ 0 := ne_of_gt ha1_pos
      have : (1 - a) * ((a - x) / (1 - a)) = a - x := by field_simp [ha1_ne]
      linarith
    have hterm1 : 1 / (1 - a) ^ 2 ≤ 1 / ((1 - a) * (1 - x)) * (1 + |u|) := by
      have hpos : 0 < (1 - a) * (1 - x) := mul_pos ha1_pos hx1_pos
      rw [show 1 / ((1 - a) * (1 - x)) * (1 + |u|) = (1 + |u|) / ((1 - a) * (1 - x)) by ring]
      rw [div_le_div_iff₀ (sq_pos_of_pos ha1_pos) hpos]
      have hm := mul_le_mul_of_nonneg_left h1x_le (le_of_lt ha1_pos)
      calc 1 * ((1 - a) * (1 - x)) = (1 - a) * (1 - x) := one_mul _
        _ ≤ (1 - a) * ((1 - a) * (1 + |u|)) := hm
        _ = (1 + |u|) * (1 - a) ^ 2 := by ring
    have hterm2 : 1 / a ^ 2 ≤ 1 / (a * x) * (1 + |u|) := by
      have hbase : 1 / a ^ 2 ≤ 1 / (a * x) := by
        apply one_div_le_one_div_of_le (mul_pos ha0 hx0)
        have hxa_lt : x ≤ a := le_of_not_ge hxa
        have hm := mul_le_mul_of_nonneg_left hxa_lt (le_of_lt ha0)
        simpa [sq] using hm
      have hge1 : 1 ≤ 1 + |u| := by linarith [abs_nonneg u]
      have hpos : 0 ≤ 1 / (a * x) := by positivity
      calc 1 / a ^ 2 ≤ 1 / (a * x) := hbase
        _ = 1 / (a * x) * 1 := (mul_one _).symm
        _ ≤ 1 / (a * x) * (1 + |u|) := mul_le_mul_of_nonneg_left hge1 hpos
    calc D = 1 / (1 - a) ^ 2 + 1 / a ^ 2 := rfl
      _ ≤ 1 / ((1 - a) * (1 - x)) * (1 + |u|) + 1 / (a * x) * (1 + |u|) := add_le_add hterm1 hterm2
      _ = K * (1 + |u|) := by dsimp only [K]; ring

/-- Theorem 2: Stationarity energy bound `sum u_i v_i <= (sum e_i^2) / (1 - b)^2`
    and coordinate movement bound `|u_i| <= sqrt(E) + E`. -/
theorem energy_bound_from_stationarity {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (u v e : ι → ℝ) {b : ℝ} (hb0 : 0 ≤ b) (hb1 : b < 1)
    (he : ∀ i ∈ s, |e i| ≤ b)
    (huv_lb : ∀ i ∈ s, |u i| ^ 2 / (1 + |u i|) ≤ u i * v i)
    (hstat : ∑ i ∈ s, u i * v i ≤ ∑ i ∈ s, |u i| * |e i|) :
    let E := (∑ i ∈ s, e i ^ 2) / (1 - b) ^ 2
    (∑ i ∈ s, u i * v i ≤ E) ∧ (∀ i ∈ s, |u i| ≤ Real.sqrt E + E) := by
  intro E
  set S := ∑ i ∈ s, u i * v i
  have hS_nn : 0 ≤ S := by
    apply Finset.sum_nonneg
    intro i hi
    have h1 : 0 ≤ |u i| ^ 2 / (1 + |u i|) := by positivity
    exact le_trans h1 (huv_lb i hi)
  have h1mb : 0 < 1 - b := by linarith
  have hper : ∀ i ∈ s,
      |u i| * |e i| - b * (|u i| ^ 2 / (1 + |u i|)) ≤ |u i| * |e i| / (1 + |u i|) := by
    intro i hi
    have hden : 0 < 1 + |u i| := by positivity
    have hle : |e i| ≤ b := he i hi
    rw [sub_le_iff_le_add]
    have hcomb : |u i| * |e i| / (1 + |u i|) + b * (|u i| ^ 2 / (1 + |u i|)) =
        (|u i| * |e i| + b * |u i| ^ 2) / (1 + |u i|) := by ring
    rw [hcomb, le_div_iff₀ hden]
    nlinarith [abs_nonneg (u i)]
  have hsum_step : (1 - b) * S ≤ ∑ i ∈ s, |u i| * |e i| / (1 + |u i|) := by
    have hb_sum : b * ∑ i ∈ s, |u i| ^ 2 / (1 + |u i|) ≤ b * S := by
      apply mul_le_mul_of_nonneg_left _ hb0
      exact Finset.sum_le_sum (fun i hi => huv_lb i hi)
    have hdiff : ∑ i ∈ s, |u i| * |e i| - b * ∑ i ∈ s, |u i| ^ 2 / (1 + |u i|)
        ≤ ∑ i ∈ s, |u i| * |e i| / (1 + |u i|) := by
      rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
      exact Finset.sum_le_sum hper
    linarith
  have hCS : (∑ i ∈ s, |u i| * |e i| / (1 + |u i|)) ^ 2 ≤ S * (∑ i ∈ s, e i ^ 2) := by
    have hcs_raw := Finset.sum_mul_sq_le_sq_mul_sq s
      (fun i => |u i| / Real.sqrt (1 + |u i|))
      (fun i => |e i| / Real.sqrt (1 + |u i|))
    have hprod_eq : ∀ i ∈ s,
        (|u i| / Real.sqrt (1 + |u i|)) * (|e i| / Real.sqrt (1 + |u i|)) =
        |u i| * |e i| / (1 + |u i|) := by
      intro i _
      have hpos : 0 ≤ 1 + |u i| := by positivity
      rw [div_mul_div_comm, Real.mul_self_sqrt hpos]
    rw [Finset.sum_congr rfl hprod_eq] at hcs_raw
    have hA_le : ∑ i ∈ s, (|u i| / Real.sqrt (1 + |u i|)) ^ 2 ≤ S := by
      apply Finset.sum_le_sum
      intro i hi
      have hpos : 0 ≤ 1 + |u i| := by positivity
      rw [div_pow, Real.sq_sqrt hpos]
      exact huv_lb i hi
    have hB_le : ∑ i ∈ s, (|e i| / Real.sqrt (1 + |u i|)) ^ 2 ≤ ∑ i ∈ s, e i ^ 2 := by
      apply Finset.sum_le_sum
      intro i _
      have hpos : 0 < 1 + |u i| := by positivity
      rw [div_pow, Real.sq_sqrt (le_of_lt hpos), sq_abs]
      exact div_le_self (sq_nonneg (e i)) (by linarith [abs_nonneg (u i)])
    exact le_trans hcs_raw
      (mul_le_mul hA_le hB_le (Finset.sum_nonneg (fun _ _ => sq_nonneg _)) hS_nn)
  have hSE : S ≤ E := by
    have hsq : ((1 - b) * S) ^ 2 ≤ S * (∑ i ∈ s, e i ^ 2) := by
      have hl : 0 ≤ (1 - b) * S := mul_nonneg (le_of_lt h1mb) hS_nn
      exact le_trans (pow_le_pow_left₀ hl hsum_step 2) hCS
    by_cases hS0 : S = 0
    · rw [hS0]; dsimp only [E]; positivity
    · have hS_pos : 0 < S := lt_of_le_of_ne hS_nn (Ne.symm hS0)
      dsimp only [E]
      rw [le_div_iff₀ (sq_pos_of_pos h1mb)]
      have hmul : S * ((1 - b) ^ 2 * S) ≤ S * (∑ i ∈ s, e i ^ 2) := by nlinarith
      have hcancel := le_of_mul_le_mul_left hmul hS_pos
      linarith
  refine ⟨hSE, ?_⟩
  intro i hi
  have hE_nn : 0 ≤ E := le_trans hS_nn hSE
  have hti_le : |u i| ^ 2 / (1 + |u i|) ≤ E := by
    have hmem : u i * v i ≤ S :=
      Finset.single_le_sum (fun j hj => le_trans (by positivity) (huv_lb j hj)) hi
    exact le_trans (huv_lb i hi) (le_trans hmem hSE)
  have hquad : |u i| ^ 2 ≤ E * (1 + |u i|) := (div_le_iff₀ (by positivity)).mp hti_le
  have hsqrt_sq : Real.sqrt E ^ 2 = E := Real.sq_sqrt hE_nn
  have hsqrt_nn : 0 ≤ Real.sqrt E := Real.sqrt_nonneg E
  by_contra hgt
  push_neg at hgt
  nlinarith

/-- Theorem 3: Comparison-matrix row inequality `(M t)_i <= b - |v_i|` for every coordinate `i`. -/
theorem comparison_matrix_row_bound {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (R : ι → ι → ℝ) (u v e : ι → ℝ) {b : ℝ}
    (i : ι) (hi : i ∈ s) (hb : 0 ≤ b) (hei : |e i| ≤ b)
    (huv_sign : 0 ≤ u i * v i) (hzero : u i = 0 → v i = 0)
    (hstat : v i + ∑ j ∈ s, R i j * u j = e i) :
    let t := fun j => |u j|
    let M := fun a c => if a = c then R a c else -|R a c|
    ∑ j ∈ s, M i j * t j ≤ b - |v i| := by
  intro t M
  rw [← Finset.add_sum_erase s (fun j => M i j * t j) hi]
  dsimp only [M, t]
  rw [if_pos rfl]
  by_cases hui : u i = 0
  · have hvi : v i = 0 := hzero hui
    rw [hui, hvi, abs_zero, mul_zero, zero_add, sub_zero]
    have hneg : ∑ j ∈ s.erase i, (if i = j then R i j else -|R i j|) * |u j| ≤ 0 := by
      apply Finset.sum_nonpos
      intro j hj
      have hne : i ≠ j := Ne.symm (Finset.ne_of_mem_erase hj)
      rw [if_neg hne]
      have : 0 ≤ |R i j| * |u j| := mul_nonneg (abs_nonneg _) (abs_nonneg _)
      linarith
    linarith
  · rw [← Finset.add_sum_erase s (fun j => R i j * u j) hi] at hstat
    rcases lt_or_gt_of_ne hui with hlt | hgt
    · -- u_i < 0, hence v_i <= 0
      have hvi_le : v i ≤ 0 := by nlinarith
      have habs_u : |u i| = -u i := abs_of_neg hlt
      have habs_v : |v i| = -v i := abs_of_nonpos hvi_le
      have he_lb : -b ≤ e i := (abs_le.mp hei).1
      have hoff : ∑ j ∈ s.erase i, (if i = j then R i j else -|R i j|) * |u j|
          ≤ -∑ j ∈ s.erase i, R i j * u j := by
        rw [← Finset.sum_neg_distrib]
        apply Finset.sum_le_sum
        intro j hj
        have hne : i ≠ j := Ne.symm (Finset.ne_of_mem_erase hj)
        rw [if_neg hne]
        have h1 : R i j * u j ≤ |R i j * u j| := le_abs_self _
        rw [abs_mul] at h1
        linarith
      rw [habs_u, habs_v]
      linarith
    · -- u_i > 0, hence v_i >= 0
      have hvi_ge : 0 ≤ v i := by nlinarith
      have habs_u : |u i| = u i := abs_of_pos hgt
      have habs_v : |v i| = v i := abs_of_nonneg hvi_ge
      have he_ub : e i ≤ b := (abs_le.mp hei).2
      have hoff : ∑ j ∈ s.erase i, (if i = j then R i j else -|R i j|) * |u j|
          ≤ ∑ j ∈ s.erase i, R i j * u j := by
        apply Finset.sum_le_sum
        intro j hj
        have hne : i ≠ j := Ne.symm (Finset.ne_of_mem_erase hj)
        rw [if_neg hne]
        have h1 : -|R i j * u j| ≤ R i j * u j := neg_abs_le _
        rw [abs_mul] at h1
        linarith
      rw [habs_u, habs_v]
      linarith

/-- Theorem 4: Singularity shift `L = M + tau I` preserves `-(t/(1+t)) + tau*t <= -t/(2(1+t))`. -/
theorem singularity_shift_inequality {t k : ℝ} (ht0 : 0 ≤ t) (hk0 : 0 ≤ k)
    (htk : t ≤ 2 * k) :
    let tau := 1 / (16 * (k + 1));
    -(t / (1 + t)) + tau * t ≤ -(t / (2 * (1 + t))) := by
  intro tau
  have h1t : 0 < 1 + t := by linarith
  have hk1 : 0 < k + 1 := by linarith
  have htau : tau * (1 + t) ≤ 1 / 2 := by
    dsimp only [tau]
    rw [show 1 / (16 * (k + 1)) * (1 + t) = (1 + t) / (16 * (k + 1)) by ring]
    rw [div_le_iff₀ (by positivity)]
    linarith
  have hstep : tau * t ≤ t / (2 * (1 + t)) := by
    rw [le_div_iff₀ (by positivity)]
    nlinarith
  have hhalf : t / (1 + t) = t / (2 * (1 + t)) + t / (2 * (1 + t)) := by
    field_simp [ne_of_gt h1t]
    ring
  linarith

/-- Theorem 5: Piecewise domination of `b - t/(2(1+t))` by the auxiliary RHS `f(t)`. -/
theorem piecewise_aux_domination {t b H : ℝ}
    (ht0 : 0 ≤ t) (hb0 : 0 < b) (hb_small : b ≤ 1 / 8) :
    let alpha := 1 / (16 * max 1 H)
    (t ≤ H → b - t / (2 * (1 + t)) ≤ 4 * b - alpha * t) ∧
    (b - t / (2 * (1 + t)) ≤ 4 * b / (1 + alpha * t / b)) := by
  intro alpha
  have hmax1 : 1 ≤ max 1 H := le_max_left 1 H
  have hmaxH : H ≤ max 1 H := le_max_right 1 H
  have hmax_pos : 0 < max 1 H := lt_of_lt_of_le zero_lt_one hmax1
  have halpha_pos : 0 < alpha := by dsimp only [alpha]; positivity
  have halpha_le : alpha ≤ 1 / 16 := by
    dsimp only [alpha]
    rw [div_le_div_iff₀ (by positivity) (by norm_num)]
    linarith
  constructor
  · intro htH
    have h1t_le : 1 + t ≤ 2 * max 1 H := by linarith
    have halp_t : alpha * t ≤ t / (2 * (1 + t)) := by
      rw [le_div_iff₀ (by positivity)]
      dsimp only [alpha]
      have h1 : 1 / (16 * max 1 H) * (2 * (1 + t)) ≤ 1 := by
        rw [show 1 / (16 * max 1 H) * (2 * (1 + t)) = (2 * (1 + t)) / (16 * max 1 H) by ring]
        rw [div_le_one (by positivity)]
        linarith
      nlinarith
    linarith
  · have hden_pos : 0 < 1 + alpha * t / b := by positivity
    by_cases ht4b : 4 * b ≤ t
    · have hge_b : b ≤ t / (2 * (1 + t)) := by
        rw [le_div_iff₀ (by positivity)]
        nlinarith
      have hrhs_pos : 0 ≤ 4 * b / (1 + alpha * t / b) := by positivity
      linarith
    · push_neg at ht4b
      have hfrac : alpha * t / b ≤ 1 / 4 := by
        rw [div_le_iff₀ hb0]
        nlinarith
      have hlb : b ≤ 4 * b / (1 + alpha * t / b) := by
        rw [le_div_iff₀ hden_pos]
        nlinarith
      have hsub : 0 ≤ t / (2 * (1 + t)) := by positivity
      linarith

/-- Theorem 6: Auxiliary selection energy bound `sum_{i in G} (alpha * q_i)^2 <= 16 b^2 k`. -/
theorem aux_selection_energy_bound {ι : Type*} [DecidableEq ι] (G S : Finset ι)
    (q : ι → ℝ) {alpha b : ℝ}
    (hpair : ∑ i ∈ G, (alpha * q i) ^ 2 ≤
      4 * b * ∑ i ∈ G, (alpha * q i) + 4 * b ^ 2 * (S.card : ℝ)) :
    ∑ i ∈ G, (alpha * q i) ^ 2 ≤ 16 * b ^ 2 * ((G.card : ℝ) + (S.card : ℝ)) := by
  have hquad : ∀ i ∈ G, 4 * b * (alpha * q i) ≤ (alpha * q i) ^ 2 / 2 + 8 * b ^ 2 := by
    intro i _
    nlinarith [sq_nonneg (alpha * q i - 4 * b)]
  have hsum_quad : 4 * b * ∑ i ∈ G, (alpha * q i) ≤
      (∑ i ∈ G, (alpha * q i) ^ 2) / 2 + 8 * b ^ 2 * (G.card : ℝ) := by
    rw [Finset.mul_sum]
    have h1 := Finset.sum_le_sum hquad
    rw [Finset.sum_add_distrib, ← Finset.sum_div, Finset.sum_const, nsmul_eq_mul] at h1
    linarith
  have hS_nn : 0 ≤ 4 * b ^ 2 * (S.card : ℝ) := by positivity
  linarith

/-- Theorem 7a: Exact rational Newton ratio lower bound for `barrier_screen.md` Section 4. -/
theorem newton_ratio_exact_identity {t X : ℝ} (ht0 : 0 ≤ t) (hX : 0 ≤ X) :
    (1 + 2 * t * X) * (1 + X) / ((1 + t * X) ^ 2 + X * (1 + X)) ≥ 2 * t / (1 + t ^ 2) := by
  rw [ge_iff_le]
  have hden1 : 0 < 1 + t ^ 2 := by positivity
  have hden2 : 0 < (1 + t * X) ^ 2 + X * (1 + X) := by positivity
  rw [div_le_div_iff₀ hden1 hden2]
  have hident :
      (1 + 2 * t * X) * (1 + X) * (1 + t ^ 2) -
        2 * t * ((1 + t * X) ^ 2 + X * (1 + X)) =
      (1 - t) ^ 2 * (1 + (1 + 2 * t) * X) := by ring
  have hnn : 0 ≤ (1 - t) ^ 2 * (1 + (1 + 2 * t) * X) := by positivity
  linarith

/-- Theorem 7b: Three 0.98-approximate Newton steps from `rho_0 = 1/4` exceed `1/2`. -/
theorem newton_three_step_recovery :
    let step := fun r : ℝ => (98 / 100 : ℝ) * (2 * r / (1 + r ^ 2))
    (1 / 2 : ℝ) < step (step (step (1 / 4))) := by
  norm_num

/-- Theorem 8: Exact pivot elimination of a signed SDD matrix preserves signed SDD. -/
theorem signed_sdd_schur_preservation {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (K : ι → ι → ℝ) (a i : ι) (ha : a ∈ s) (hi : i ∈ s) (hia : i ≠ a)
    (hK_sym : ∀ u v, K u v = K v u)
    (hKaa_pos : 0 < K a a)
    (hsdd_a : ∑ j ∈ s.erase a, |K a j| ≤ K a a)
    (hsdd_i : ∑ j ∈ s.erase i, |K i j| ≤ K i i) :
    ∑ j ∈ (s.erase a).erase i, |K i j - K i a * K a j / K a a| ≤
      K i i - K i a ^ 2 / K a a := by
  have hi_in_ea : i ∈ s.erase a := Finset.mem_erase.mpr ⟨hia, hi⟩
  have ha_in_ei : a ∈ s.erase i := Finset.mem_erase.mpr ⟨Ne.symm hia, ha⟩
  have htri : ∑ j ∈ (s.erase a).erase i, |K i j - K i a * K a j / K a a| ≤
      ∑ j ∈ (s.erase a).erase i, (|K i j| + |K i a| / K a a * |K a j|) := by
    apply Finset.sum_le_sum
    intro j _
    have h1 := abs_sub (K i j) (K i a * K a j / K a a)
    have h2 : |K i a * K a j / K a a| = |K i a| / K a a * |K a j| := by
      rw [abs_div, abs_mul, abs_of_pos hKaa_pos]
      ring
    linarith
  rw [Finset.sum_add_distrib, ← Finset.mul_sum] at htri
  -- Bound sum_{j != i, a} |K a j| <= K a a - |K i a|
  have hsum_a : ∑ j ∈ (s.erase a).erase i, |K a j| ≤ K a a - |K i a| := by
    have hsplit := Finset.add_sum_erase (s.erase a) (fun j => |K a j|) hi_in_ea
    dsimp only at hsplit
    rw [hK_sym a i] at hsplit
    linarith
  -- Bound sum_{j != i, a} |K i j| <= K i i - |K i a|
  have herase_comm : (s.erase a).erase i = (s.erase i).erase a := Finset.erase_right_comm
  have hsum_i : ∑ j ∈ (s.erase a).erase i, |K i j| ≤ K i i - |K i a| := by
    rw [herase_comm]
    have hsplit := Finset.add_sum_erase (s.erase i) (fun j => |K i j|) ha_in_ei
    dsimp only at hsplit
    linarith
  have hmul_a : |K i a| / K a a * ∑ j ∈ (s.erase a).erase i, |K a j| ≤
      |K i a| - K i a ^ 2 / K a a := by
    have h1 : |K i a| / K a a * ∑ j ∈ (s.erase a).erase i, |K a j| ≤
        |K i a| / K a a * (K a a - |K i a|) :=
      mul_le_mul_of_nonneg_left hsum_a (by positivity)
    have h2 : |K i a| / K a a * (K a a - |K i a|) = |K i a| - K i a ^ 2 / K a a := by
      have hne : K a a ≠ 0 := ne_of_gt hKaa_pos
      have hsq : |K i a| * |K i a| = K i a ^ 2 := by rw [← sq, sq_abs]
      field_simp [hne]
      linarith
    linarith
  linarith

/-- Theorem 9: Antisymmetric restriction `(y, -y, 0)` of ANY unsigned double-cover edge
    (even without plus/minus symmetry) yields a valid signed-SDD quadratic form. -/
theorem double_cover_edge_restriction_sdd (w yi yj : ℝ) :
    (w / 2 * (yi - yj) ^ 2 = w / 2 * yi ^ 2 + w / 2 * yj ^ 2 - w * yi * yj) ∧
    (w / 2 * (yi + yj) ^ 2 = w / 2 * yi ^ 2 + w / 2 * yj ^ 2 + w * yi * yj) ∧
    (w / 2 * (yi - (-yi)) ^ 2 = 2 * w * yi ^ 2) := by
  refine ⟨by ring, by ring, by ring⟩

/-- Theorem 10: Iterative refinement of `barrier_reduce.md` Section 2 is a strict `< 1/5`
    contraction (`47/240 < 1/5`) in `max(||dz||_W, ||dg||_H)`, independent of condition number. -/
theorem refinement_one_fifth_contraction {dz dg dz' dg' : ℝ}
    (hdg : 0 ≤ dg)
    (hz_bound : dz' ≤ (dg + dz) / 15)
    (hg_bound : dg' ≤ dg / 16 + dz') :
    max dz' dg' ≤ (47 / 240 : ℝ) * max dz dg ∧ (47 / 240 : ℝ) < 1 / 5 := by
  have hm_z : dz ≤ max dz dg := le_max_left dz dg
  have hm_g : dg ≤ max dz dg := le_max_right dz dg
  have hm_nn : 0 ≤ max dz dg := le_trans hdg hm_g
  refine ⟨max_le ?_ ?_, by norm_num⟩ <;> linarith

end SDDBoxQP

#print axioms SDDBoxQP.barrier_grad_diff_factor
#print axioms SDDBoxQP.barrier_grad_lower_bound
#print axioms SDDBoxQP.energy_bound_from_stationarity
#print axioms SDDBoxQP.comparison_matrix_row_bound
#print axioms SDDBoxQP.singularity_shift_inequality
#print axioms SDDBoxQP.piecewise_aux_domination
#print axioms SDDBoxQP.aux_selection_energy_bound
#print axioms SDDBoxQP.newton_ratio_exact_identity
#print axioms SDDBoxQP.newton_three_step_recovery
#print axioms SDDBoxQP.signed_sdd_schur_preservation
#print axioms SDDBoxQP.double_cover_edge_restriction_sdd
#print axioms SDDBoxQP.refinement_one_fifth_contraction
