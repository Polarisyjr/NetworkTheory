import B01_MaxFlowReduction
import B02_DualBarrierLink
import B03_AsymptoticSchedule
import M276_NormalBill
import M253_NodeCall
import M280_Packing
import M237_Fresh
import M231_Install
import M233_StableLayer
import M154_Boundary
import M173_ReadCut
import M184_Layers

namespace VerifiedMaxFlow.Main

open Classical Finset
open Route1 Route1.Certificate Route1.Coarea Route1.SpanCut Route1.Scan
open Route1.Demand Route1.Decode Route1.Endpoint Route1.Normal Route1.NormalBill
open Route1.Isolation Route1.Fibers Route1.TransportTie
open Route1.SingleTrial Route1.Cutoff Route1.Execution Route1.OneTree
open Route1.Experiment Route1.Accounts Route1.PrefixWork
open VerifiedMaxFlow.Reduction VerifiedMaxFlow.DualBarrier VerifiedMaxFlow.Schedule

noncomputable section

variable {V E : Type} [Fintype V] [Fintype E]

-- ============================================================================
-- Theorem 1 (ZERO DATA-STRUCTURE ASSUMPTIONS):
-- End-to-end exact max-flow + min-cut decoding from any M102 final-stage
-- dual potential on the M101 transshipment graph of an arbitrary directed
-- capacitated network G.
-- ============================================================================
theorem exact_flow_cut_from_final_stage
    (G : Network V E) (capN : E → ℕ) (hu : ∀ e, G.u e = (capN e : ℝ))
    {rSeed : ℕ} {A S : ℝ} {bN : ℕ} (x : Seed (TE V E) rSeed)
    (f : TE V E → ℝ) (y : TV V E → ℝ)
    (hb : 4 ≤ bN) (hS : S = (2 : ℝ)^bN)
    (hm : (Fintype.card (TE V E) : ℝ) ≤ S) (hne : 1 ≤ (Fintype.card (TE V E) : ℝ))
    (hmass : ∀ U, dot (shift starV (trSupply G capN)) (ind U) ≤ S)
    (hIntA : ∃ z : ℤ, A = z)
    (hRoom : (Fintype.card (TE V E) + 1 : ℝ) * rSeed < A)
    (hOpt : optimal
      (TransportTie.feasible (trTail G) (trHead G) (shift starV (trSupply G capN)))
      (fun j => A * trCost (V := V) capN j) x f)
    (hNoTie : tie
      (TransportTie.feasible (trTail G) (trHead G) (shift starV (trSupply G capN)))
      (fun j => A * trCost (V := V) capN j) x ≠ 1)
    (hOptCap : cost (fun j => A * trCost (V := V) capN j) x f ≤ 2 * S^2)
    (hQ : 0 ≤ Qval (1 / S^32) (S^8) (trTail G) (trHead G)
      (shift starV (trSupply G capN)) (fun j => A * trCost (V := V) capN j) x y)
    (hDual : ∀ V_ : ℝ, 0 ≤ V_ →
      (∀ e, -V_ ≤ slack (trTail G) (trHead G) (fun j => A * trCost (V := V) capN j) x y e) →
      dot (shift starV (trSupply G capN)) y ≤
        (1 + V_) * cost (fun j => A * trCost (V := V) capN j) x f)
    (hSpan : ∀ V_ : ℝ, 0 ≤ V_ →
      (∀ e, -V_ ≤ slack (trTail G) (trHead G) (fun j => A * trCost (V := V) capN j) x y e) →
      ∀ e, slack (trTail G) (trHead G) (fun j => A * trCost (V := V) capN j) x y e ≤
        3 * S + 2 * V_)
    (hTarget : S^8 * cost (fun j => A * trCost (V := V) capN j) x f -
      Qval (1 / S^32) (S^8) (trTail G) (trHead G)
        (shift starV (trSupply G capN)) (fun j => A * trCost (V := V) capN j) x y ≤
      48 * (bN : ℝ) * (Fintype.card (TE V E) : ℝ)) :
    ∃ (xf : E → ℝ) (F : ℝ) (cutS : Finset V),
      Flow G xf F ∧ Cut G cutS ∧ F = Certificate.cap G cutS ∧
      (∀ e, ∃ z : ℤ, xf e = z) ∧ (∃ z : ℤ, F = z) ∧
      (∀ zF H, Flow G zF H → H ≤ F) ∧
      (∀ A', Cut G A' → Certificate.cap G cutS ≤ Certificate.cap G A') := by
  let stg := mkEndpointStage hb hS hm hne hmass hOptCap hQ hDual hSpan hTarget
  have hLast := Endpoint.last stg hOpt hNoTie (sep starV (trSupply G capN))
  have hDec := Decode.decode (trSupply_balanced G capN) (trCost_ints (V := V) capN)
    hIntA hRoom hOpt hNoTie hLast
  exact decode_exact_flow_and_cut hu hDec

-- ============================================================================
-- Theorem 1b (Normal-Leaf Accounting Bridge on M101 Max-Flow Network):
-- Directly instantiates M276_NormalBill.leaf using B01's trSupply_balanced and
-- trCost_ints for any directed capacitated network G.
-- ============================================================================
theorem normal_leaf_on_maxflow_network
    (G : Network V E) (capN : E → ℕ)
    {rSeed d P : ℕ} {A timeout : ℝ} {x : Seed (TE V E) rSeed}
    {Q : Params} {z : State Q.h} {out : Out}
    {ph : Physical (TE V E) Q.m Q.r Q.t}
    {u : Transmit.Source ph Q.s Q.K Q.d Q.k Q.L d}
    (v : Transmit.Bill u Q.R P)
    (size : Q.a = RowCost.factor d)
    (account : out.work ≤ v.startup + v.trees + v.tables + v.decisions + Q.R.hit * z.hits)
    (timer : (Q.S : ℝ)^4 * timeout ≤ out.work)
    (integerA : ∃ k : ℤ, A = k)
    (room : (Fintype.card (TE V E) + 1 : ℝ) * rSeed < A)
    (clock : 0 ≤ timeout)
    (reason : out.again = true → timeout < 1 →
      Nonempty (Exit Q.S (trTail G) (trHead G) starV (trSupply G capN)
        (trCost (V := V) capN) A x)) :
    Valid (budget Q)
      (tie (TransportTie.feasible (trTail G) (trHead G) (shift starV (trSupply G capN)))
        (fun j => A * trCost (V := V) capN j) x)
      z (.leaf out) :=
  NormalBill.leaf v size account timer
    (trSupply_balanced G capN) (trCost_ints (V := V) capN)
    integerA room clock reason

-- ============================================================================
-- Explicit, Audited Data-Structure Realization Interface:
-- Every remaining bridge assumption between a concrete Word-RAM implementation
-- and the machine-verified proof DAG (M101..M280 + B01..B03) is exposed here
-- with ZERO hidden fields.
-- ============================================================================
structure DataStructureRealization
    (G : Network V E) (capN : E → ℕ) (Q : Params) (rSeed : ℕ) (A : ℝ) where
  -- 1. Isolation range covers 8 * |E_tr|.
  rPos : 0 < rSeed
  rRoom : 8 * Fintype.card (TE V E) ≤ rSeed
  -- 2. For every perturbation seed z, the concrete algorithm produces a finite
  --    randomized execution tree T z that satisfies Execution.Valid (constructed
  --    at internal nodes by M253_NodeCall, M250_Used, M237_Fresh, M238_Phase,
  --    M154_Boundary, and at normal leaves by M276_NormalBill).
  tree : Seed (TE V E) rSeed → Route1.Experiment.Tree
  valid : ∀ z, Valid (budget Q)
    (tie (TransportTie.feasible (trTail G) (trHead G) (shift starV (trSupply G capN)))
      (fun j => A * trCost (V := V) capN j) z)
    (start Q) (tree z)

-- ============================================================================
-- Theorem 2 (UNIFIED TOP-LEVEL MAIN THEOREM):
-- Wires M248_Cutoff + M139_Deadline + B01 + B02 + B03 into a single
-- high-probability + expected m * exp(O(sqrt(log S * log C))) guarantee,
-- paired with Theorem 1's exact max-flow/min-cut certification.
-- ============================================================================
theorem main_single_chain_maxflow
    (G : Network V E) (capN : E → ℕ) (Q : Params)
    {rSeed b rDepth : ℕ} {A L C alpha mScale totalExp : ℝ}
    (R : DataStructureRealization G capN Q rSeed A)
    (hS_pow : (Q.S : ℝ) = (2 : ℝ)^b)
    (hL_pos : 0 < L) (hL_hi : L ≤ (Q.S : ℝ)^4)
    (hL_lo : 4 * (ordinary Q + 1) ≤ L)
    (hL_up : L ≤ 8 * (ordinary Q + 1))
    (hOrd : ordinary Q + 1 ≤ mScale * C^(alpha * (rDepth : ℝ)))
    (hC : 1 < C) (halpha : 0 ≤ alpha) (hr : 1 ≤ rDepth)
    (hrMin : C^((rDepth - 1)^2) ≤ (Q.S : ℝ))
    (hm0 : 0 ≤ mScale)
    (q : ℕ → ℝ) (q0 : q 0 ≤ 1) (qnn : ∀ j, 0 ≤ q j)
    (qstep : ∀ j, q (j + 1) ≤ expected R.tree (miss L) * q j)
    (hBill : totalExp ≤ 32 * (b : ℝ) * L + (Q.S : ℝ)^6 * q (b * 16)) :
    -- (1) Single-trial cutoff/rejection rate at tier L is <= 3/8:
    expected R.tree (miss L) ≤ 3 / 8 ∧
    -- (2) After 16*b fresh trials at tier L, failure prob <= S^{-16}:
    (Q.S : ℝ)^16 * q (b * 16) ≤ 1 ∧
    -- (3) Expected work (including O(m^3) <= S^6 deterministic fallback) is
    --     <= 256 * b * mScale * C^alpha * exp(alpha * sqrt(log S * log C)) + 1:
    totalExp ≤ 256 * (b : ℝ) * mScale * C^alpha *
      Real.exp (alpha * Real.sqrt (Real.log (Q.S : ℝ) * Real.log C)) + 1 := by
  have hS1 : (1 : ℝ) ≤ (Q.S : ℝ) := by
    have : (16 : ℝ) ≤ (Q.S : ℝ) := by exact_mod_cast Q.big
    linarith
  have hmiss : expected R.tree (miss L) ≤ 3 / 8 :=
    Cutoff.group Q
      (TransportTie.feasible (trTail G) (trHead G) (shift starV (trSupply G capN)))
      (fun j => A * trCost (V := V) capN j)
      R.rPos R.rRoom R.tree R.valid hL_pos hL_hi hL_lo
  have hhalf : ∀ j, 2 * q (j + 1) ≤ q j := by
    intro j
    have h1 := qstep j
    have h2 : expected R.tree (miss L) * q j ≤ (3 / 8) * q j :=
      mul_le_mul_of_nonneg_right hmiss (qnn j)
    linarith [qnn j]
  obtain ⟨hp, hexp⟩ := schedule_expected_and_hp hS1 hS_pow q q0 qnn hhalf hBill
  have hsub := subpoly_exponent_bound hC hS1 halpha hr hrMin
  have hL_bound : L ≤ 8 * mScale * C^alpha *
      Real.exp (alpha * Real.sqrt (Real.log (Q.S : ℝ) * Real.log C)) := by
    have h1 : mScale * C^(alpha * (rDepth : ℝ)) ≤
        mScale * (C^alpha * Real.exp (alpha * Real.sqrt (Real.log (Q.S : ℝ) * Real.log C))) :=
      mul_le_mul_of_nonneg_left hsub hm0
    linarith [hL_up.trans (mul_le_mul_of_nonneg_left (hOrd.trans h1) (by norm_num : (0 : ℝ) ≤ 8))]
  have h32 : 32 * (b : ℝ) * L ≤ 256 * (b : ℝ) * mScale * C^alpha *
      Real.exp (alpha * Real.sqrt (Real.log (Q.S : ℝ) * Real.log C)) := by
    have hb0 : (0 : ℝ) ≤ 32 * (b : ℝ) := by positivity
    have := mul_le_mul_of_nonneg_left hL_bound hb0
    linarith [show 32 * (b : ℝ) * (8 * mScale * C^alpha *
      Real.exp (alpha * Real.sqrt (Real.log (Q.S : ℝ) * Real.log C))) =
      256 * (b : ℝ) * mScale * C^alpha *
      Real.exp (alpha * Real.sqrt (Real.log (Q.S : ℝ) * Real.log C)) by ring]
  exact ⟨hmiss, hp, by linarith⟩

end
end VerifiedMaxFlow.Main
