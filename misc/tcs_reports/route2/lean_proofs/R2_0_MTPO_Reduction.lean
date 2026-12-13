import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Route 2 Module 0: MTPO → Approximate MFMC Reduction & Residual Convergence

Formally verifies all outer reduction theorems from `ref/Route2_Roadmap.md` (§4.2, §5)
plus the first Stage R2-1 single-hop label-bucketing barrier:

1. `mtpo_lemma1_edge_usage_bound`:
   Under δ = 1/(2αm) and self-induced ×2 updates on paths of weight ≤ 1, every edge
   satisfies 2^(k_e) ≤ 4αm, so k_e ≤ K whenever 4αm ≤ 2^K, and ∑_e k_e ≤ m * K.
2. `mtpo_lemma2_flow_lower_bound`:
   If W ≤ 1/(2α) + T and W ≥ F*/α with F* ≥ 1, α > 0, then T ≥ F*/(2α).
3. `mtpo_lemma3_capacity_and_ratio`:
   Scaled flow f = x / K satisfies f_e ≤ 1 and |f| = T/K ≥ F*/(2αK).
4. `mtpo_lemma4_cut_sweep_existence`:
   If the length-weighted sum of threshold cut capacities over a partition of [0, D]
   is at most W, and D > 1/α with W ≤ 1/(2α) + T and T ≥ 1, then there exists a
   threshold cut with capacity ≤ (3/2) * α * K * (T / K).
5. `mtpo_lemma4_edge_crossing_bound`:
   For any edge (u, v) with d(v) ≤ d(u) + ℓ_e, the total width of threshold intervals
   [r_i, r_{i+1}] that the edge crosses (d(u) ≤ r_i ∧ r_i < d(v)) is at most ℓ_e.
6. `residual_floor_convergence_step`:
   With β ≥ 1 and integer residual max-flow R ≥ 2β, pushing ⌊R / β⌋ units leaves
   R' = R - ⌊R / β⌋ ≤ (1 - 1 / (2β)) * R.
7. `single_hop_label_bucket_barrier`:
   Both additive bucketing (L * τ ≤ 1/2 ⇒ 1/τ ≥ 2L) and multiplicative bucketing
   ((1 + ε)^L ≤ α with ε ≥ 0 ⇒ 1 + L * ε ≤ α) force Ω(L / α) buckets on length-L paths.
-/

open scoped BigOperators

namespace TCSNetwork.Route2.R2_0

/-- Lemma 1 (Edge Usage & Total Output Size):
If δ = 1 / (2 * α * m) and δ * 2^(k e) ≤ 2 for every edge e : Fin m,
and 4 * α * m ≤ 2^K, then k e ≤ K for every e and ∑ e, k e ≤ m * K. -/
theorem mtpo_lemma1_edge_usage_bound {m K : ℕ} {α : ℝ}
    (hm : 0 < m) (hα : 0 < α)
    (k : Fin m → ℕ)
    (hstep : ∀ e : Fin m, (1 / (2 * α * (m : ℝ))) * (2 : ℝ) ^ (k e) ≤ 2)
    (hK : 4 * α * (m : ℝ) ≤ (2 : ℝ) ^ K) :
    (∀ e : Fin m, k e ≤ K) ∧ (∑ e : Fin m, k e ≤ m * K) := by
  have hm_pos : (0 : ℝ) < (m : ℝ) := by exact_mod_cast hm
  have hden_pos : (0 : ℝ) < 2 * α * (m : ℝ) := by positivity
  have hbound : ∀ e : Fin m, k e ≤ K := by
    intro e
    have h1 : (2 : ℝ) ^ (k e) ≤ 4 * α * (m : ℝ) := by
      have hmul := mul_le_mul_of_nonneg_left (hstep e) (le_of_lt hden_pos)
      have hcancel : (2 * α * (m : ℝ)) * ((1 / (2 * α * (m : ℝ))) * (2 : ℝ) ^ (k e)) = (2 : ℝ) ^ (k e) := by
        field_simp [ne_of_gt hden_pos]
      linarith
    have h2 : (2 : ℝ) ^ (k e) ≤ (2 : ℝ) ^ K := le_trans h1 hK
    have h2_nat : (2 : ℕ) ^ (k e) ≤ (2 : ℕ) ^ K := by exact_mod_cast h2
    by_contra hgt
    push_neg at hgt
    have hlt : (2 : ℕ) ^ K < (2 : ℕ) ^ (k e) := Nat.pow_lt_pow_right (by norm_num) hgt
    omega
  refine ⟨hbound, ?_⟩
  calc ∑ e : Fin m, k e
      ≤ ∑ _e : Fin m, K := Finset.sum_le_sum (fun e _ => hbound e)
    _ = m * K := by simp [Finset.sum_const, smul_eq_mul]

/-- Lemma 2 (Total Routed Path Flow Lower Bound):
If W ≤ 1/(2α) + T and W ≥ F*/α with F* ≥ 1 and α > 0, then T ≥ F*/(2α). -/
theorem mtpo_lemma2_flow_lower_bound {α W T Fstar : ℝ}
    (hα : 0 < α) (hF : 1 ≤ Fstar)
    (hW_up : W ≤ 1 / (2 * α) + T)
    (hW_lo : Fstar / α ≤ W) :
    Fstar / (2 * α) ≤ T := by
  have h1 : Fstar / α ≤ 1 / (2 * α) + T := le_trans hW_lo hW_up
  have h2 : 1 / (2 * α) ≤ Fstar / (2 * α) := by
    exact div_le_div_of_nonneg_right hF (by positivity)
  have h3 : Fstar / α - Fstar / (2 * α) = Fstar / (2 * α) := by
    field_simp [ne_of_gt hα]
    ring
  linarith

/-- Lemma 3 (Capacity Feasibility & Approximation Guarantee):
Scaling x_e ≤ K by K > 0 gives f_e = x_e / K ≤ 1, and |f| = T / K ≥ F* / (2αK). -/
theorem mtpo_lemma3_capacity_and_ratio {m : ℕ} {α T Fstar K : ℝ}
    (hα : 0 < α) (hK : 0 < K)
    (x : Fin m → ℝ) (hx : ∀ e : Fin m, x e ≤ K)
    (hT : Fstar / (2 * α) ≤ T) :
    (∀ e : Fin m, x e / K ≤ 1) ∧ (Fstar / (2 * α * K) ≤ T / K) := by
  constructor
  · intro e
    exact (div_le_one hK).mpr (hx e)
  · have hdiv := div_le_div_of_nonneg_right hT (le_of_lt hK)
    have heq : (Fstar / (2 * α)) / K = Fstar / (2 * α * K) := by
      field_simp [ne_of_gt hα, ne_of_gt hK]
    linarith

/-- Lemma 4a (Edge Threshold Crossing Width Bound):
Given strictly increasing breakpoints r(0) < r(1) < ... < r(q) and edge (u, v) with
d_v ≤ d_u + ℓ_e (ℓ_e ≥ 0), if every interval i ∈ Fin q where the edge crosses r_i
satisfies d_u ≤ r_i and r_{i+1} ≤ d_v (true when breakpoints include all distances),
then the sum of widths (r_{i+1} - r_i) over crossing intervals is at most ℓ_e. -/
theorem mtpo_lemma4_edge_crossing_bound {q : ℕ}
    (r : Fin (q + 1) → ℝ)
    (hr_mono : ∀ i j : Fin (q + 1), i ≤ j → r i ≤ r j)
    (d_u d_v ℓ_e : ℝ) (hℓ : 0 ≤ ℓ_e) (htri : d_v ≤ d_u + ℓ_e)
    (cross : Fin q → Prop) [DecidablePred cross]
    (hcross : ∀ i : Fin q, cross i → d_u ≤ r i.castSucc ∧ r i.succ ≤ d_v) :
    ∑ i ∈ Finset.univ.filter cross, (r i.succ - r i.castSucc) ≤ ℓ_e := by
  set S := Finset.univ.filter cross
  by_cases hne : S.Nonempty
  · -- Pick min and max index in S
    let i_min := S.min' hne
    let i_max := S.max' hne
    have hmin_mem : i_min ∈ S := Finset.min'_mem S hne
    have hmax_mem : i_max ∈ S := Finset.max'_mem S hne
    have hmin_c : d_u ≤ r i_min.castSucc := (hcross i_min (Finset.mem_filter.mp hmin_mem).2).1
    have hmax_c : r i_max.succ ≤ d_v := (hcross i_max (Finset.mem_filter.mp hmax_mem).2).2
    -- Every i ∈ S sits in the Finset.Icc i_min i_max, and each term r(i+1) - r(i) ≥ 0
    have hsub : S ⊆ Finset.Icc i_min i_max := by
      intro i hi
      exact Finset.mem_Icc.mpr ⟨Finset.min'_le S i hi, Finset.le_max' S i hi⟩
    have hnonneg : ∀ i : Fin q, 0 ≤ r i.succ - r i.castSucc := by
      intro i
      have hle : i.castSucc ≤ i.succ := by
        change (i : ℕ) ≤ (i : ℕ) + 1
        omega
      linarith [hr_mono i.castSucc i.succ hle]
    have hle_icc :
        ∑ i ∈ S, (r i.succ - r i.castSucc) ≤
        ∑ i ∈ Finset.Icc i_min i_max, (r i.succ - r i.castSucc) :=
      Finset.sum_le_sum_of_subset_of_nonneg hsub (fun i _ _ => hnonneg i)
    -- Telescope ∑_{i = i_min}^{i_max} (r(i+1) - r(i)) = r(i_max+1) - r(i_min)
    have htele :
        ∑ i ∈ Finset.Icc i_min i_max, (r i.succ - r i.castSucc) =
        r i_max.succ - r i_min.castSucc := by
      have hmin_le_max : (i_min : ℕ) ≤ (i_max : ℕ) := Finset.min'_le S i_max hmax_mem
      have hsum_eq :
          ∑ i ∈ Finset.Icc i_min i_max, (r i.succ - r i.castSucc) =
          ∑ k ∈ Finset.Icc (i_min : ℕ) (i_max : ℕ),
            (if hk : k < q then r ⟨k + 1, by omega⟩ - r ⟨k, by omega⟩ else 0) := by
        refine Finset.sum_nbij (fun i : Fin q => (i : ℕ)) ?_ ?_ ?_ ?_
        · intro i hi
          rw [Finset.mem_Icc] at hi ⊢
          exact ⟨hi.1, hi.2⟩
        · intro i₁ _ i₂ _ h
          exact Fin.ext h
        · intro k hk
          simp only [Finset.mem_coe, Finset.mem_Icc] at hk
          have hkq : k < q := lt_of_le_of_lt hk.2 i_max.isLt
          refine ⟨⟨k, hkq⟩, ?_, rfl⟩
          simp only [Finset.mem_coe, Finset.mem_Icc]
          exact ⟨hk.1, hk.2⟩
        · intro i _
          simp [i.isLt]
          rfl
      rw [hsum_eq]
      let rf : ℕ → ℝ := fun k => if hk : k ≤ q then r ⟨k, Nat.lt_succ_of_le hk⟩ else 0
      have htele_rf : ∀ a b : ℕ, a ≤ b →
          ∑ k ∈ Finset.Icc a b, (rf (k + 1) - rf k) = rf (b + 1) - rf a := by
        intro a b
        induction b with
        | zero =>
          intro hab
          have ha0 : a = 0 := by omega
          subst ha0
          simp
        | succ b ih =>
          intro hab
          by_cases hlt : a ≤ b
          · rw [Finset.sum_Icc_succ_top (by omega), ih hlt]
            ring
          · have haeq : a = b + 1 := by omega
            subst haeq
            simp
      have hcongr :
          ∑ k ∈ Finset.Icc (i_min : ℕ) (i_max : ℕ),
            (if hk : k < q then r ⟨k + 1, by omega⟩ - r ⟨k, by omega⟩ else 0) =
          ∑ k ∈ Finset.Icc (i_min : ℕ) (i_max : ℕ), (rf (k + 1) - rf k) := by
        apply Finset.sum_congr rfl
        intro k hk
        rw [Finset.mem_Icc] at hk
        have hkq : k < q := lt_of_le_of_lt hk.2 i_max.isLt
        have hk1 : k + 1 ≤ q := hkq
        have hk0 : k ≤ q := le_of_lt hkq
        simp [rf, hkq, hk1, hk0]
      rw [hcongr, htele_rf (i_min : ℕ) (i_max : ℕ) hmin_le_max]
      have hmax1 : (i_max : ℕ) + 1 ≤ q := i_max.isLt
      have hmin0 : (i_min : ℕ) ≤ q := le_of_lt i_min.isLt
      simp [rf, hmax1, hmin0]
      rfl
    linarith
  · rw [Finset.not_nonempty_iff_eq_empty] at hne
    rw [hne, Finset.sum_empty]
    exact hℓ

/-- Lemma 4b (Deterministic Sweep Cut Certificate):
If q ≥ 1 intervals have positive lengths w_i ≥ 0 summing to D > 1/α, and
∑_i w_i * c_i ≤ W ≤ 1/(2α) + T with T ≥ 1, K > 0, then ∃ i with
c_i ≤ (3/2) * α * K * (T / K). -/
theorem mtpo_lemma4_cut_sweep_existence {q : ℕ} {α D W T K : ℝ}
    (hα1 : 1 ≤ α) (hK : 0 < K) (hT : 1 ≤ T)
    (hD : 1 / α < D)
    (w c : Fin q → ℝ)
    (hw_nonneg : ∀ i : Fin q, 0 ≤ w i)
    (hw_sum : ∑ i : Fin q, w i = D)
    (havg : ∑ i : Fin q, w i * c i ≤ W)
    (hW : W ≤ 1 / (2 * α) + T) :
    ∃ i : Fin q, c i ≤ (3 / 2 : ℝ) * α * K * (T / K) := by
  have hα : 0 < α := by linarith
  have hD_pos : 0 < D := lt_trans (by positivity) hD
  have hex : ∃ i : Fin q, c i ≤ W / D := by
    by_contra hnone
    push_neg at hnone
    have hex_w : ∃ i : Fin q, 0 < w i := by
      by_contra hzero
      push_neg at hzero
      have hsum0 : ∑ i : Fin q, w i = 0 :=
        Finset.sum_eq_zero (fun i _ => le_antisymm (hzero i) (hw_nonneg i))
      linarith
    rcases hex_w with ⟨i0, hi0⟩
    have hlt : ∑ i : Fin q, w i * (W / D) < ∑ i : Fin q, w i * c i := by
      apply Finset.sum_lt_sum
      · intro i _
        exact mul_le_mul_of_nonneg_left (le_of_lt (hnone i)) (hw_nonneg i)
      · exact ⟨i0, Finset.mem_univ i0, mul_lt_mul_of_pos_left (hnone i0) hi0⟩
    have hlhs : ∑ i : Fin q, w i * (W / D) = W := by
      rw [← Finset.sum_mul, hw_sum]
      field_simp [ne_of_gt hD_pos]
    linarith
  rcases hex with ⟨i, hi⟩
  refine ⟨i, ?_⟩
  have hbound : W / D ≤ (3 / 2 : ℝ) * α * T := by
    by_cases hWn : 0 ≤ W
    · have hinv : 1 / D ≤ α := by
        rw [div_le_iff₀ hD_pos]
        have hmul := mul_lt_mul_of_pos_left hD hα
        have h1 : α * (1 / α) = 1 := by field_simp [ne_of_gt hα]
        linarith
      have h1 : W / D ≤ α * W := by
        calc W / D = W * (1 / D) := by ring
          _ ≤ W * α := mul_le_mul_of_nonneg_left hinv hWn
          _ = α * W := by ring
      have h2 : α * W ≤ α * (1 / (2 * α) + T) := mul_le_mul_of_nonneg_left hW (le_of_lt hα)
      have h3 : α * (1 / (2 * α) + T) = 1 / 2 + α * T := by
        field_simp [ne_of_gt hα]
        ring
      have h4 : (1 : ℝ) ≤ α * T := by nlinarith
      linarith
    · have hneg : W / D < 0 := div_neg_of_neg_of_pos (lt_of_not_ge hWn) hD_pos
      have hrhs_pos : 0 < (3 / 2 : ℝ) * α * T := by positivity
      linarith
  have heq : (3 / 2 : ℝ) * α * K * (T / K) = (3 / 2 : ℝ) * α * T := by
    field_simp [ne_of_gt hK]
    ring
  linarith

/-- Section 5 (Residual Convergence Step under Integer Floor Rounding):
For β ≥ 1 and residual integer max-flow R ≥ 2β, pushing an integral flow of value
at least ⌊R / β⌋ reduces the residual max-flow to R' ≤ (1 - 1 / (2β)) * R. -/
theorem residual_floor_convergence_step {R β p : ℝ}
    (hβ : 1 ≤ β) (hR : 2 * β ≤ R)
    (hp : R / β - 1 ≤ p) :
    R - p ≤ (1 - 1 / (2 * β)) * R := by
  have hβ_pos : 0 < β := by linarith
  have h1 : 1 ≤ R / (2 * β) := by
    rw [le_div_iff₀ (by positivity)]
    linarith
  have h2 : R / β - R / (2 * β) = R / (2 * β) := by
    field_simp [ne_of_gt hβ_pos]
    ring
  have h3 : (1 - 1 / (2 * β)) * R = R - R / (2 * β) := by
    field_simp [ne_of_gt hβ_pos]
    ring
  linarith

/-- Stage R2-1 Theoretical Diagnostic (Single-Hop Label Bucketing Barrier):
On a path of L hops:
(a) Additive label quantum τ > 0 with total error L * τ ≤ 1/2 forces 1/τ ≥ 2L buckets.
(b) Multiplicative step (1 + ε) (ε ≥ 0) with (1 + ε)^L ≤ α forces L * ε ≤ α - 1
    (hence ε ≤ (α - 1)/L, forcing Ω(L / α) geometric buckets). -/
theorem single_hop_label_bucket_barrier {L : ℕ} {τ ε α : ℝ}
    (hτ : 0 < τ) (hε : 0 ≤ ε)
    (hadd : (L : ℝ) * τ ≤ 1 / 2)
    (hmul : (1 + ε) ^ L ≤ α) :
    2 * (L : ℝ) ≤ 1 / τ ∧ (L : ℝ) * ε ≤ α - 1 := by
  constructor
  · rw [le_div_iff₀ hτ]
    linarith
  · -- Bernoulli's inequality: 1 + L * ε ≤ (1 + ε)^L
    have hbern_all : ∀ k : ℕ, 1 + (k : ℝ) * ε ≤ (1 + ε) ^ k := by
      intro k
      induction k with
      | zero => simp
      | succ k ih =>
        push_cast
        have h1 : (1 + ε) ^ (k + 1) = (1 + ε) ^ k * (1 + ε) := pow_succ (1 + ε) k
        rw [h1]
        have h2 : (1 + (k : ℝ) * ε) * (1 + ε) ≤ (1 + ε) ^ k * (1 + ε) :=
          mul_le_mul_of_nonneg_right ih (by linarith)
        have h3 : (1 + (k : ℝ) * ε) * (1 + ε) = 1 + ((k : ℝ) + 1) * ε + (k : ℝ) * (ε * ε) := by ring
        have h4 : 0 ≤ (k : ℝ) * (ε * ε) := by positivity
        linarith
    have hbern := hbern_all L
    linarith

end TCSNetwork.Route2.R2_0
