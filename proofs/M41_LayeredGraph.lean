import Mathlib.Data.Real.Basic
import Mathlib.Logic.Relation
import Mathlib.Tactic

namespace Route1.LayeredGraph

inductive LayerV (n : ℕ) where
  | s : LayerV n
  | L : Fin n → LayerV n
  | R : Fin n → LayerV n
  | t : LayerV n
  deriving DecidableEq

def fwdEdge {n : ℕ} (M : Fin n → Fin n → Bool) (u v : Fin n → Bool) :
    LayerV n → LayerV n → Prop
  | .s, .L i => u i = true
  | .L i, .R j => M i j = true
  | .R j, .t => v j = true
  | _, _ => False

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

theorem layered_reachability_iff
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

theorem ratio_gap_if_length_at_least_six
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

theorem skew_shift_minimum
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

theorem two_steps_in_matching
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

end Route1.LayeredGraph
