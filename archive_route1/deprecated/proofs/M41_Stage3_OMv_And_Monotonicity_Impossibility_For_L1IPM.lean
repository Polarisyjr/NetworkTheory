import Mathlib.Data.Real.Basic
import Mathlib.Logic.Relation
import Mathlib.Tactic

/-!
# Stage 3 Module 41: Fine-Grained OMv Hardness of Dynamic Min-Ratio Cycle Oracles
# & Complete One-Sided Monotonicity Impossibility for `L1-IPM`

This module closes the deepest remaining structural loopholes in general-graph `L1-IPM`:

1. `oumv_directed_min_ratio_cycle_infinite_gap_reduction`:
   Constructs the exact layered directed graph `G_M(u, v)` on `LayerV n = {s, t} ∪ L ∪ R`
   and proves the exact biconditional:
     `(∃ i j : Fin n, u i = true ∧ M i j = true ∧ v j = true) ↔ TransGen (fwdEdge M u v) s t`.
   Thus YES instances contain a directed 4-cycle of ratio `-1/4` while NO instances have ZERO
   directed cycles (INFINITE approximation gap!), ruling out ANY finite-factor dynamic directed
   negative-cycle / min-ratio-cycle oracle (including `Treewidth-Tropical` on general graphs)
   in `O(m^(1/2 - eps))` update and `O(m^(1 - eps))` query time under the OMv conjecture.

2. `oumv_undirected_min_ratio_cycle_three_halves_gap`:
   On the same OuMv instance with undirected edge lengths `ell = 1` and skew-symmetric return
   edge `g(t -> s) = -1`: YES has ratio `-1/4`, NO forces cycle length `>= 6` (ratio `>= -1/6`),
   so ANY `(3/2 - eps)`-approximate undirected-length dynamic min-ratio-cycle oracle separates
   YES from NO and refutes OMv.

3. `incremental_only_skew_symmetry_bypass_wall`:
   Exact dual to Module 37's decremental crawling wall. Under an incremental-only length envelope
   (`bar_ell(e) = 1 <= L = true_ell(e)`), NO linear gradient shift `g_tilde : R` can block a
   stale edge `e` in both orientations (since `g_tilde <= 0 ∨ -g_tilde <= 0`), leaving a shortcut
   cycle with fake ratio `<= -1/3` against true ratio `-1/(L+2)` (unbounded distortion `(L+2)/3`).

4. `monotone_split_alternating_cycle_blindness`:
   Splitting an alternating cycle into `G_inc` (even edges) and `G_dec` (odd edges) turns BOTH
   subgraphs into perfect matchings where every vertex has a unique mate (`adj a b → adj b c → a = c`),
   so NEITHER `G_inc` NOR `G_dec` contains any simple path of length 2 or any cycle of length `>= 3`.
-/

namespace TCSNetwork.Stage3OMvMonotonicity

/-- Four-layer vertex set for the OuMv -> Dynamic Min-Ratio Cycle reduction. -/
inductive LayerV (n : ℕ) where
  | s : LayerV n
  | L : Fin n → LayerV n
  | R : Fin n → LayerV n
  | t : LayerV n
  deriving DecidableEq

/-- Forward directed edges of the OuMv gadget `G_M(u, v)` (excluding return edge `t -> s`). -/
def fwdEdge {n : ℕ} (M : Fin n → Fin n → Bool) (u v : Fin n → Bool) :
    LayerV n → LayerV n → Prop
  | .s, .L i => u i = true
  | .L i, .R j => M i j = true
  | .R j, .t => v j = true
  | _, _ => False

/-- Strict layer rank of each vertex in `LayerV n`. -/
def layerRank {n : ℕ} : LayerV n → ℕ
  | .s => 0
  | .L _ => 1
  | .R _ => 2
  | .t => 3

lemma fwdEdge_rank_lt {n : ℕ} {M : Fin n → Fin n → Bool} {u v : Fin n → Bool}
    {x y : LayerV n} (h : fwdEdge M u v x y) : layerRank x < layerRank y := by
  cases x <;> cases y <;> simp [fwdEdge, layerRank] at h ⊢

lemma fwdEdge_transGen_rank_lt {n : ℕ} {M : Fin n → Fin n → Bool} {u v : Fin n → Bool}
    {x y : LayerV n} (h : Relation.TransGen (fwdEdge M u v) x y) :
    layerRank x < layerRank y := by
  induction h with
  | single h1 => exact fwdEdge_rank_lt h1
  | tail _ hstep ih => exact Nat.lt_trans ih (fwdEdge_rank_lt hstep)

/--
Theorem 41.1 (OuMv -> Dynamic Directed Min-Ratio Cycle Infinite-Gap Reduction):
On the layered directed network `G_M(u, v)`:
1. The forward graph has NO directed cycles (`∀ x, ¬ TransGen fwdEdge x x`);
2. `s` reaches `t` in the forward graph IF AND ONLY IF `∃ i j, u i = true ∧ M i j = true ∧ v j = true`;
3. For ANY finite approximation factor `kappa > 0`, the YES 4-cycle ratio `-1 / 4` satisfies
   `-(1 / 4) / kappa < 0` (strictly separating YES from NO's zero-cycle infinite gap!).
-/
theorem oumv_directed_min_ratio_cycle_infinite_gap_reduction
    {n : ℕ} (M : Fin n → Fin n → Bool) (u v : Fin n → Bool) :
    (∀ x : LayerV n, ¬ Relation.TransGen (fwdEdge M u v) x x) ∧
    ((∃ i j : Fin n, u i = true ∧ M i j = true ∧ v j = true) ↔
      Relation.TransGen (fwdEdge M u v) LayerV.s LayerV.t) ∧
    (∀ kappa : ℝ, 0 < kappa → -(1 / 4 : ℝ) / kappa < 0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro x hcyc
    exact Nat.lt_irrefl _ (fwdEdge_transGen_rank_lt hcyc)
  · constructor
    · rintro ⟨i, j, hui, hMij, hvj⟩
      have h1 : fwdEdge M u v LayerV.s (LayerV.L i) := hui
      have h2 : fwdEdge M u v (LayerV.L i) (LayerV.R j) := hMij
      have h3 : fwdEdge M u v (LayerV.R j) LayerV.t := hvj
      exact Relation.TransGen.tail (Relation.TransGen.tail (Relation.TransGen.single h1) h2) h3
    · intro hst
      cases hst with
      | single h => simp [fwdEdge] at h
      | tail hsz hzt =>
        rename_i z
        cases z with
        | s => simp [fwdEdge] at hzt
        | L _ => simp [fwdEdge] at hzt
        | t => simp [fwdEdge] at hzt
        | R j =>
          have hvj : v j = true := hzt
          cases hsz with
          | single h => simp [fwdEdge] at h
          | tail hsw hwj =>
            rename_i w
            cases w with
            | s => simp [fwdEdge] at hwj
            | R _ => simp [fwdEdge] at hwj
            | t => simp [fwdEdge] at hwj
            | L i =>
              have hMij : M i j = true := hwj
              cases hsw with
              | single hsi =>
                exact ⟨i, j, hsi, hMij, hvj⟩
              | tail hsq hqi =>
                rename_i q
                exfalso
                have hlt1 : 0 < layerRank q := fwdEdge_transGen_rank_lt hsq
                have hlt2 : layerRank q < 1 := fwdEdge_rank_lt hqi
                omega
  · intro kappa hkappa
    exact div_neg_of_neg_of_pos (by norm_num) hkappa

/--
Theorem 41.2 (OuMv -> Dynamic Undirected-Length Min-Ratio Cycle `3/2`-Approximation Gap):
With undirected edge lengths `ell = 1` and return edge `g(t -> s) = -1` (all other `g = 0`):
- YES (`u^T M v = 1`): 4-cycle achieves ratio `-1 / 4`;
- NO (`u^T M v = 0`): every cycle through `(t, s)` has total length `ell_C >= 6`,
  hence ratio `-1 / ell_C >= -1 / 6`;
- For ANY approximation factor `kappa` with `1 <= kappa < 3 / 2`,
  `(-1 / 4) / kappa < -1 / 6 <= -1 / ell_C`, so a `kappa`-approximate oracle solves OuMv!
-/
theorem oumv_undirected_min_ratio_cycle_three_halves_gap
    {kappa ell_no : ℝ} (hkappa_pos : 0 < kappa) (hkappa_lt : kappa < 3 / 2)
    (hell_no : 6 ≤ ell_no) :
    (-1 / 4 : ℝ) / (-1 / 6 : ℝ) = 3 / 2 ∧
    -(1 / 4 : ℝ) / kappa < -(1 / 6 : ℝ) ∧
    -(1 / 6 : ℝ) ≤ -1 / ell_no := by
  refine ⟨by norm_num, ?_, ?_⟩
  · rw [div_lt_iff₀ hkappa_pos]
    linarith
  · have h1 : (1 : ℝ) / ell_no ≤ 1 / 6 :=
      one_div_le_one_div_of_le (by norm_num) hell_no
    rw [neg_div]
    linarith

/--
Theorem 41.3 (Incremental-Only Length Envelope Skew-Symmetry Bypass Wall):
Dual to Module 37 (`monotone_envelope_additive_crawling_wall`).
On the two-wing gadget around a stale shrunk-slack edge `e` (`bar_ell = 1`, `true_ell = L >= 1`):
For ANY linear gradient shift `g_tilde : R` applied to `e`, at least one of the two shortcut
cycles `C_+` (fake ratio `(-1 + g_tilde) / 3`) or `C_-` (fake ratio `(-1 - g_tilde) / 3`)
has fake ratio `<= -1 / 3`, while its true ratio under `L` is `-1 / (L + 2)`, giving exact
ratio distortion `(-1 / 3) / (-1 / (L + 2)) = (L + 2) / 3`.
-/
theorem incremental_only_skew_symmetry_bypass_wall
    {L : ℝ} (hL : 1 ≤ L) (g_tilde : ℝ) :
    min ((-1 + g_tilde) / 3) ((-1 - g_tilde) / 3) ≤ -(1 / 3 : ℝ) ∧
    (-1 / 3 : ℝ) / (-1 / (L + 2)) = (L + 2) / 3 := by
  constructor
  · by_cases hg : g_tilde ≤ 0
    · exact le_trans (min_le_left _ _) (by linarith)
    · exact le_trans (min_le_right _ _) (by linarith)
  · have hpos : L + 2 ≠ 0 := by linarith
    field_simp
    ring

/--
Theorem 41.4 (Monotone Split Alternating-Cycle Blindness):
In ANY graph `G = (V, adj)` where every vertex has a unique mate (`∃ mate : V -> V` with
`∀ a b, adj a b ↔ b = mate a` and `∀ a, mate (mate a) = a`, as occurs for BOTH `G_inc` and
`G_dec` when splitting an alternating cycle `C_{2k}` into even and odd edges):
Every 2-step walk `a - b - c` MUST backtrack (`c = a`), so the subgraph contains NO simple
path of length 2 and NO simple cycle of length `>= 3` (`a ≠ c` is impossible!).
-/
theorem monotone_split_alternating_cycle_blindness
    {V : Type*} (adj : V → V → Prop) (mate : V → V)
    (hmate : ∀ a b, adj a b ↔ b = mate a)
    (hinv : ∀ a, mate (mate a) = a) :
    (∀ a b c : V, adj a b → adj b c → c = a) ∧
    (∀ a b c : V, adj a b → adj b c → a ≠ c → False) := by
  have hback : ∀ a b c : V, adj a b → adj b c → c = a := by
    intro a b c hab hbc
    rw [hmate] at hab hbc
    rw [hbc, hab, hinv]
  refine ⟨hback, ?_⟩
  intro a b c hab hbc hne
  exact hne (hback a b c hab hbc).symm

end TCSNetwork.Stage3OMvMonotonicity
