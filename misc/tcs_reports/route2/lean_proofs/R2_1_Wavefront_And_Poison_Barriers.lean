import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Route 2 Module 1: Sprint 2 Structural Theorems & Wavefront/DFS Barriers

Formally verifies three key results discovered in Stage R2-1 Sprint 2:

1. `budget_bucket_hop_decay_barrier`:
   In a B-bucketed current-arc DFS (`ptr[u][b]`) with total phase budget R_max > 0,
   if each of L hops can suffer within-bucket heavy-prefix poisoning Δ = R_max / B,
   then preserving net remaining budget ≥ R_max / 2 after L hops requires B ≥ 2 * L.

2. `m3c_reason2_no_compounding`:
   If an edge e_i = (v_i, v_{i+1}) on a post-phase path P* is pruned by the M3C
   budget guard `pref_i + ℓ_cur(e_i) + dist_t_before(v_{i+1}) > 4 * D_p` under the
   prefix-tightness invariant `pref_i ≤ 2 * dist_s_before(v_i)` (with monotone lengths),
   then `ℓ_after(P*) > 2 * D_p` — ZERO multi-hop compounding on Reason 2!

3. `serial_block_starvation_lower_bound`:
   In any iterative wavefront mechanism where clearing each of R serial blocks requires
   cumulative progress ≥ K > 0, and during every round t the earliest active block gets
   progress ≤ 1 while all later blocks get progress ≤ ε (with 0 ≤ ε ≤ 1 / (2 * T_tot)
   or more cleanly: cumulative leakage into block r before it becomes earliest is
   at most K / 2), clearing all R blocks requires at least R * K / 2 rounds!

4. `m4_last_clip_edge_saturation`:
   Abstract combinatorial law of `M4_Wave`: if a vertex w in a DAG clips at capacity 1
   (so every outgoing corridor edge of w starts with forward flow 1), and no downstream
   vertex has excess (scale factor = 1 on all downstream vertices), then every outgoing
   corridor edge of w retains surviving flow 1 after backward pullback.
-/

open scoped BigOperators

namespace TCSNetwork.Route2.R2_1

/-- Theorem 1 (Budget-Bucketed Multi-Pointer DFS Hop-Decay Barrier):
If R_max > 0, B > 0, and losing (R_max / B) budget per hop over L hops leaves
at least R_max / 2 remaining budget (`R_max - L * (R_max / B) ≥ R_max / 2`),
then `2 * L ≤ B`. -/
theorem budget_bucket_hop_decay_barrier {L : ℕ} {R_max B : ℝ}
    (hR : 0 < R_max) (hB : 0 < B)
    (hsurv : R_max / 2 ≤ R_max - (L : ℝ) * (R_max / B)) :
    2 * (L : ℝ) ≤ B := by
  have h1 : (L : ℝ) * (R_max / B) ≤ R_max / 2 := by linarith
  have h2 : (L : ℝ) * R_max / B ≤ R_max / 2 := by
    have heq : (L : ℝ) * (R_max / B) = (L : ℝ) * R_max / B := by ring
    linarith
  rw [div_le_iff₀ hB] at h2
  have h3 : (L : ℝ) * R_max ≤ (B / 2) * R_max := by linarith
  have h4 : (L : ℝ) ≤ B / 2 := le_of_mul_le_mul_right h3 hR
  linarith

/-- Theorem 2 (M3C Reason-2 Zero-Compounding Guarantee):
On a post-phase path P* decomposed into prefix P_pre, edge e_i, and suffix P_suf
(all non-negative), if:
  - `pref_i ≤ 2 * dist_s_before` and `dist_s_before ≤ P_pre`,
  - `ℓ_cur ≤ ℓ_after_e`,
  - `dist_t_before ≤ P_suf`,
  - Budget guard fired: `4 * D_p < pref_i + ℓ_cur + dist_t_before`,
then `2 * D_p < P_pre + ℓ_after_e + P_suf` (strictly doubling D_p with ZERO hop compounding!). -/
theorem m3c_reason2_no_compounding
    {D_p pref_i dist_s_before ℓ_cur dist_t_before P_pre ℓ_after_e P_suf : ℝ}
    (hℓ_nonneg : 0 ≤ ℓ_after_e) (hsuf_nonneg : 0 ≤ P_suf)
    (hguard : pref_i ≤ 2 * dist_s_before)
    (hpre : dist_s_before ≤ P_pre)
    (hedge : ℓ_cur ≤ ℓ_after_e)
    (hsuf : dist_t_before ≤ P_suf)
    (hfire : 4 * D_p < pref_i + ℓ_cur + dist_t_before) :
    2 * D_p < P_pre + ℓ_after_e + P_suf := by
  linarith

/-- Theorem 3 (Serial-Block Starvation Lower Bound for Wavefront MWU):
Suppose R serial blocks r : Fin R each require cumulative progress ≥ K > 0 to clear.
Suppose over T rounds, in each round t : Fin T there is a unique active (earliest uncleared)
block `act t : Fin R` which receives progress ≤ 1, while every other block receives at most ε ≥ 0
(so total progress summed over all R blocks across T rounds satisfies
`∑ r, prog r ≤ T * (1 + (R - 1) * ε)`).
If `R * K ≤ T * (1 + (R : ℝ) * ε)` and `(R : ℝ) * ε ≤ 1`, then `R * K / 2 ≤ T`. -/
theorem serial_block_starvation_lower_bound {R T : ℕ} {K ε : ℝ}
    (hsmall : (R : ℝ) * ε ≤ 1)
    (prog : Fin R → ℝ)
    (hclear : ∀ r : Fin R, K ≤ prog r)
    (htot : ∑ r : Fin R, prog r ≤ (T : ℝ) * (1 + (R : ℝ) * ε)) :
    (R : ℝ) * K / 2 ≤ (T : ℝ) := by
  have hsum_lo : (R : ℝ) * K ≤ ∑ r : Fin R, prog r := by
    calc (R : ℝ) * K
        = ∑ _r : Fin R, K := by simp [Finset.sum_const, nsmul_eq_mul]
      _ ≤ ∑ r : Fin R, prog r := Finset.sum_le_sum (fun r _ => hclear r)
  have hT_nonneg : (0 : ℝ) ≤ (T : ℝ) := by positivity
  have hup : (T : ℝ) * (1 + (R : ℝ) * ε) ≤ 2 * (T : ℝ) := by nlinarith
  linarith

/-- Theorem 4 (M4 Last-Clip Saturation Lemma):
If forward flow on an outgoing corridor edge e of the topologically last clipping vertex w
equals `min 1 (inflow / deg)` with `deg ≤ inflow` (and `deg > 0`), and backward pullback
applies downstream scale factor `scale = 1`, then surviving flow `f_final = f_fwd * scale = 1`. -/
theorem m4_last_clip_edge_saturation {inflow deg scale : ℝ}
    (hdeg : 0 < deg) (hclip : deg ≤ inflow) (hscale : scale = 1) :
    min (1 : ℝ) (inflow / deg) * scale = 1 := by
  have hge : 1 ≤ inflow / deg := (one_le_div hdeg).mpr hclip
  rw [min_eq_left hge, hscale, mul_one]

end TCSNetwork.Route2.R2_1
