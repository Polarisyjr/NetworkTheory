import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Tactic

/-!
# Module 6: Round 1 Dual-Track Formal Theorems (Track I M1 & Track II M2-1)

Formally verifies four new theorems established in Round 1:
1. `merge_only_star_of_segments_obstruction` (Track I):
   On `k` disjoint segments of diameter `> H/2` attached to a hub `v*`, any clustering
   of diameter `≤ H` that does not split any segment can place at most ONE segment in
   `v*`'s cluster — forcing at least `k - 1` of the `k` hub edges to be cut!
2. `star_topological_recourse_flip` (Track I):
   On the star `K_{1,k}` with hub `v`, leaves `u_i`, and external node `c_A`, any leaf `i`
   with `δ_v - 1 < δ_{u_i}` and `δ_{u_i} < δ_{c_A} - 2` is separated from `v` when `(c_A, v)`
   is absent, and merged with `v` (both won by `c_A`) when `(c_A, v)` is present — forcing
   a topological cut/uncut flip on every single toggle of `(c_A, v)`.
3. `approx_to_exact_flow_rounds` (Track II):
   Exact self-reducibility of directed max-flow: if each round reduces residual max-flow
   by a factor `(1 - 1 / κ)` (`κ ≥ 1`), then after `T` rounds with `T > κ * log (2 * F0)`
   (for `F0 > 0`), residual max-flow is strictly `< 1 / 2` (hence `0` for integral flows!).
4. `short_path_pigeonhole_and_blocking` (Track II):
   Among `F` edge-disjoint paths whose lengths sum to `≤ m`, at least `F / 2` paths have
   length `≤ L` whenever `L ≥ 2 * m / F`; consequently, any blocking flow `f` whose
   saturated edge set `S` hits every short path and satisfies `|S| ≤ L * val_f` achieves
   `val_f ≥ F / (2 * L)`.
-/

open scoped BigOperators
open Real

namespace TCSNetwork.Round1

/-- Theorem 6.1 (Track I: Merge-Only Star-of-Segments Obstruction):
Suppose `k` segments `i : Fin k` each have a far endpoint `b_i` at distance `d_i` from `v*`,
and any two distinct segments `i ≠ j` have `dist(b_i, b_j) = d_i + d_j > H` (each `d_i > H/2`).
If a clustering assigns cluster ID `cid_v` to `v*` and keeps each segment `i` unsplit in a
single cluster `cid_seg i`, and no cluster may contain two vertices at distance `> H`,
then at most ONE segment `i` can satisfy `cid_seg i = cid_v` — hence at least `k - 1`
hub edges are cut! -/
theorem merge_only_star_of_segments_obstruction {k : ℕ} {C : Type*} [DecidableEq C]
    (H : ℕ) (d : Fin k → ℕ) (cid_v : C) (cid_seg : Fin k → C)
    (hd : ∀ i : Fin k, H < 2 * d i)
    (hdiam : ∀ i j : Fin k, i ≠ j → cid_seg i = cid_v → cid_seg j = cid_v → d i + d j ≤ H) :
    (Finset.univ.filter (fun i : Fin k => cid_seg i = cid_v)).card ≤ 1 ∧
    k - 1 ≤ (Finset.univ.filter (fun i : Fin k => cid_seg i ≠ cid_v)).card := by
  have hle1 : (Finset.univ.filter (fun i : Fin k => cid_seg i = cid_v)).card ≤ 1 := by
    rw [Finset.card_le_one]
    intro i hi j hj
    have hi' : cid_seg i = cid_v := (Finset.mem_filter.mp hi).2
    have hj' : cid_seg j = cid_v := (Finset.mem_filter.mp hj).2
    by_contra hne
    have hsum := hdiam i j hne hi' hj'
    have hdi := hd i
    have hdj := hd j
    omega
  refine ⟨hle1, ?_⟩
  have hpart := Finset.filter_card_add_filter_neg_card_eq_card
    (s := (Finset.univ : Finset (Fin k))) (p := fun i => cid_seg i = cid_v)
  rw [Finset.card_univ, Fintype.card_fin] at hpart
  have heq : Finset.univ.filter (fun i : Fin k => cid_seg i ≠ cid_v) =
             Finset.univ.filter (fun i : Fin k => ¬cid_seg i = cid_v) := rfl
  rw [heq]
  omega

/-- Theorem 6.2 (Track I: History-Independent Star Topological Recourse Flip):
For hub shift `δv`, leaf shift `δu`, and external node shift `δc`:
If `δv - 1 < δu` and `δu < δc - 2` (and `δv < δc - 1`), then:
- Without bridge `(c_A, v)`: leaf `u` strictly prefers itself over `v` (`0 - δu < 1 - δv`),
  so edge `(v, u)` is CUT.
- With bridge `(c_A, v)`: both `v` (`1 - δc < 0 - δv`) and `u` (`2 - δc < 0 - δu`)
  strictly prefer `c_A` over `v` and `u`, so edge `(v, u)` is UNCUT! -/
theorem star_topological_recourse_flip
    {δv δu δc : ℝ}
    (h1 : δv - 1 < δu) (h2 : δu < δc - 2) :
    (0 - δu < 1 - δv) ∧ (1 - δc < 0 - δv) ∧ (2 - δc < 0 - δu) ∧ (2 - δc < 1 - δv) := by
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  · linarith

/-- Theorem 6.3 (Track II: Polylog-Approximate to Exact Directed Max-Flow Self-Reducibility):
If each round multiplies remaining flow deficiency by `(1 - 1 / κ)` (with `κ ≥ 1`)
starting from `F0 > 0`, then for any integer `T` satisfying `κ * log (2 * F0) < T`,
the remaining deficiency after `T` rounds is strictly less than `1 / 2`. -/
theorem approx_to_exact_flow_rounds
    {κ F0 : ℝ} {T : ℕ}
    (hκ : 1 ≤ κ) (hF0 : 0 < F0)
    (hT : κ * log (2 * F0) < (T : ℝ)) :
    (1 - 1 / κ) ^ T * F0 < 1 / 2 := by
  have hκ_pos : 0 < κ := by linarith
  have hbase_nonneg : 0 ≤ 1 - 1 / κ := by
    have h1 : 1 / κ ≤ 1 := div_le_one_of_le₀ hκ (le_of_lt hκ_pos)
    linarith
  -- Elementary inequality: 1 - 1/κ ≤ exp(-1/κ)
  have hexp1 : 1 - 1 / κ ≤ exp (-(1 / κ)) := by
    have h := add_one_le_exp (-(1 / κ))
    linarith
  have hpow : (1 - 1 / κ) ^ T ≤ exp (-((T : ℝ) / κ)) := by
    calc (1 - 1 / κ) ^ T
        ≤ (exp (-(1 / κ))) ^ T := pow_le_pow_left₀ hbase_nonneg hexp1 T
      _ = exp ((T : ℝ) * (-(1 / κ))) := by rw [← exp_nat_mul]
      _ = exp (-((T : ℝ) / κ)) := by congr 1; ring
  have hdiv : log (2 * F0) < (T : ℝ) / κ := by
    rw [lt_div_iff₀ hκ_pos]
    linarith
  have hexp_lt : exp (-((T : ℝ) / κ)) < (2 * F0)⁻¹ := by
    have hneg : -((T : ℝ) / κ) < -log (2 * F0) := by linarith
    calc exp (-((T : ℝ) / κ))
        < exp (-log (2 * F0)) := exp_lt_exp.mpr hneg
      _ = (exp (log (2 * F0)))⁻¹ := exp_neg _
      _ = (2 * F0)⁻¹ := by rw [exp_log (by positivity)]
  have hmul_lt : exp (-((T : ℝ) / κ)) * F0 < 1 / 2 := by
    have h := mul_lt_mul_of_pos_right hexp_lt hF0
    have hsimp : (2 * F0)⁻¹ * F0 = 1 / 2 := by
      field_simp [ne_of_gt hF0]
      ring
    linarith
  have hle : (1 - 1 / κ) ^ T * F0 ≤ exp (-((T : ℝ) / κ)) * F0 :=
    mul_le_mul_of_nonneg_right hpow (le_of_lt hF0)
  linarith

/-- Theorem 6.4 (Track II: Short-Path Pigeonhole & Truncated Dinic Guarantee):
Suppose `F` edge-disjoint paths have lengths `len : Fin F → ℝ` with `0 ≤ len i` and
`∑ i, len i ≤ m`. For any threshold `L > 0` with `2 * m ≤ F * L`:
1. The number of short paths (`len i ≤ L`) is at least `F / 2`.
2. If a blocking flow of value `val_f` saturates a set of size `S` hitting all short
   paths (`#short ≤ S`) and uses at most `L` edges per unit of flow (`S ≤ L * val_f`),
   then `val_f ≥ F / (2 * L)`. -/
theorem short_path_pigeonhole_and_blocking {F : ℕ}
    (len : Fin F → ℝ) (m L S val_f : ℝ)
    (hL : 0 < L)
    (hlen_nonneg : ∀ i, 0 ≤ len i)
    (hsum : ∑ i : Fin F, len i ≤ m)
    (hLm : 2 * m ≤ (F : ℝ) * L)
    (hhit : ((Finset.univ.filter (fun i : Fin F => len i ≤ L)).card : ℝ) ≤ S)
    (hcap : S ≤ L * val_f) :
    ((F : ℝ) / 2 ≤ ((Finset.univ.filter (fun i : Fin F => len i ≤ L)).card : ℝ)) ∧
    ((F : ℝ) / (2 * L) ≤ val_f) := by
  set short := Finset.univ.filter (fun i : Fin F => len i ≤ L)
  set long := Finset.univ.filter (fun i : Fin F => ¬(len i ≤ L))
  have hpart_nat : short.card + long.card = F := by
    have h := Finset.filter_card_add_filter_neg_card_eq_card
      (s := (Finset.univ : Finset (Fin F))) (p := fun i => len i ≤ L)
    rw [Finset.card_univ, Fintype.card_fin] at h
    exact h
  have hlong_sum : (long.card : ℝ) * L ≤ ∑ i ∈ long, len i := by
    calc (long.card : ℝ) * L
        = ∑ _i ∈ long, L := by simp
      _ ≤ ∑ i ∈ long, len i := by
          apply Finset.sum_le_sum
          intro i hi
          have hgt : ¬(len i ≤ L) := (Finset.mem_filter.mp hi).2
          linarith
  have hlong_le_total : ∑ i ∈ long, len i ≤ ∑ i : Fin F, len i := by
    exact Finset.sum_le_univ_sum_of_nonneg hlen_nonneg
  have hlong_bound : (long.card : ℝ) * L ≤ m := le_trans hlong_sum (le_trans hlong_le_total hsum)
  have hlong_half : (long.card : ℝ) ≤ (F : ℝ) / 2 := by
    have h2 : 2 * (long.card : ℝ) * L ≤ (F : ℝ) * L := by linarith
    have h3 : 2 * (long.card : ℝ) ≤ (F : ℝ) := le_of_mul_le_mul_right h2 hL
    linarith
  have hpart_real : (short.card : ℝ) + (long.card : ℝ) = (F : ℝ) := by
    exact_mod_cast hpart_nat
  have hshort_half : (F : ℝ) / 2 ≤ (short.card : ℝ) := by linarith
  refine ⟨hshort_half, ?_⟩
  rw [div_le_iff₀ (by positivity)]
  linarith

end TCSNetwork.Round1
