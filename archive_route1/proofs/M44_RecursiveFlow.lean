import Mathlib.Data.Real.Basic
import Mathlib.Data.List.FinRange
import Mathlib.Tactic

namespace Route1.RecursiveFlow

inductive SPGraph where
  | edge (cap : ℝ) : SPGraph
  | series (G1 G2 : SPGraph) : SPGraph
  | parallel (G1 G2 : SPGraph) : SPGraph

def SPGraph.validCap : SPGraph → Prop
  | .edge c => 0 ≤ c
  | .series G1 G2 => G1.validCap ∧ G2.validCap
  | .parallel G1 G2 => G1.validCap ∧ G2.validCap

def SPGraph.maxFlowCap : SPGraph → ℝ
  | .edge c => c
  | .series G1 G2 => min G1.maxFlowCap G2.maxFlowCap
  | .parallel G1 G2 => G1.maxFlowCap + G2.maxFlowCap

inductive SPFlow where
  | leaf (val : ℝ) : SPFlow
  | series (F1 F2 : SPFlow) : SPFlow
  | parallel (F1 F2 : SPFlow) : SPFlow

def SPGraph.routeFlow : SPGraph → ℝ → SPFlow
  | .edge _, d => .leaf d
  | .series G1 G2, d => .series (G1.routeFlow d) (G2.routeFlow d)
  | .parallel G1 G2, d =>
      let d1 := min d G1.maxFlowCap
      .parallel (G1.routeFlow d1) (G2.routeFlow (d - d1))

def SPFlow.feasibleFor : SPGraph → SPFlow → ℝ → Prop
  | .edge c, .leaf f, d => 0 ≤ f ∧ f ≤ c ∧ f = d
  | .series G1 G2, .series F1 F2, d => F1.feasibleFor G1 d ∧ F2.feasibleFor G2 d
  | .parallel G1 G2, .parallel F1 F2, d =>
      ∃ d1 d2 : ℝ, d1 + d2 = d ∧ F1.feasibleFor G1 d1 ∧ F2.feasibleFor G2 d2
  | _, _, _ => False

lemma sp_maxFlowCap_nonneg {G : SPGraph} (h : G.validCap) : 0 ≤ G.maxFlowCap := by
  induction G with
  | edge c => exact h
  | series G1 G2 ih1 ih2 =>
      exact le_min (ih1 h.1) (ih2 h.2)
  | parallel G1 G2 ih1 ih2 =>
      exact add_nonneg (ih1 h.1) (ih2 h.2)

theorem recursive_route_feasible
    (G : SPGraph) (hval : G.validCap) (d : ℝ) (hd0 : 0 ≤ d) (hdcap : d ≤ G.maxFlowCap) :
    (G.routeFlow d).feasibleFor G d := by
  induction G generalizing d with
  | edge c =>
      exact ⟨hd0, hdcap, rfl⟩
  | series G1 G2 ih1 ih2 =>
      simp only [SPGraph.routeFlow, SPFlow.feasibleFor]
      have hcap1 : d ≤ G1.maxFlowCap := le_trans hdcap (min_le_left _ _)
      have hcap2 : d ≤ G2.maxFlowCap := le_trans hdcap (min_le_right _ _)
      exact ⟨ih1 hval.1 d hd0 hcap1, ih2 hval.2 d hd0 hcap2⟩
  | parallel G1 G2 ih1 ih2 =>
      simp only [SPGraph.routeFlow, SPFlow.feasibleFor]
      refine ⟨min d G1.maxFlowCap, d - min d G1.maxFlowCap, by ring, ?_, ?_⟩
      · have h1_nonneg : 0 ≤ min d G1.maxFlowCap :=
          le_min hd0 (sp_maxFlowCap_nonneg hval.1)
        exact ih1 hval.1 (min d G1.maxFlowCap) h1_nonneg (min_le_right _ _)
      · have h2_nonneg : 0 ≤ d - min d G1.maxFlowCap := by
          have : min d G1.maxFlowCap ≤ d := min_le_left _ _
          linarith
        have h2_cap : d - min d G1.maxFlowCap ≤ G2.maxFlowCap := by
          rcases le_total d G1.maxFlowCap with hle | hle
          · rw [min_eq_left hle]
            have h2pos := sp_maxFlowCap_nonneg hval.2
            linarith
          · rw [min_eq_right hle]
            simp only [SPGraph.maxFlowCap] at hdcap
            linarith
        exact ih2 hval.2 (d - min d G1.maxFlowCap) h2_nonneg h2_cap

def tropicalRelax {k : ℕ} (D : Fin k → Fin k → ℝ) (m : Fin k) : Fin k → Fin k → ℝ :=
  fun i j => min (D i j) (D i m + D m j)

def execFloydWarshallList {k : ℕ} (W : Fin k → Fin k → ℝ) (pivots : List (Fin k)) :
    Fin k → Fin k → ℝ :=
  pivots.foldl tropicalRelax W

def execFloydWarshall {k : ℕ} (W : Fin k → Fin k → ℝ) : Fin k → Fin k → ℝ :=
  execFloydWarshallList W (List.finRange k)

def execRank1Decrease {k : ℕ} (D : Fin k → Fin k → ℝ) (u0 v0 : Fin k) (w' : ℝ) :
    Fin k → Fin k → ℝ :=
  fun i j => min (D i j) (D i u0 + w' + D v0 j)

lemma tropicalRelax_preserves_johnson {k : ℕ} {D : Fin k → Fin k → ℝ} {phi : Fin k → ℝ}
    (hJ : ∀ u v, 0 ≤ D u v + phi u - phi v) (m : Fin k) :
    ∀ u v, 0 ≤ tropicalRelax D m u v + phi u - phi v := by
  intro u v
  unfold tropicalRelax
  rcases le_total (D u v) (D u m + D m v) with hle | hle
  · rw [min_eq_left hle]
    exact hJ u v
  · rw [min_eq_right hle]
    have h1 := hJ u m
    have h2 := hJ m v
    linarith

lemma execFloydWarshallList_preserves_johnson {k : ℕ} (pivots : List (Fin k))
    (W : Fin k → Fin k → ℝ) (phi : Fin k → ℝ)
    (hJ : ∀ u v, 0 ≤ W u v + phi u - phi v) :
    ∀ u v, 0 ≤ execFloydWarshallList W pivots u v + phi u - phi v := by
  induction pivots generalizing W with
  | nil => exact hJ
  | cons m ms ih =>
      exact ih (tropicalRelax W m) (tropicalRelax_preserves_johnson hJ m)

theorem exec_floyd_warshall_johnson_soundness {k : ℕ} (W : Fin k → Fin k → ℝ) :
    (∀ phi : Fin k → ℝ, (∀ u v, 0 ≤ W u v + phi u - phi v) →
      (∀ u v, 0 ≤ execFloydWarshall W u v + phi u - phi v) ∧
      (∀ i, 0 ≤ execFloydWarshall W i i)) ∧
    ((∃ i, execFloydWarshall W i i < 0) →
      ¬ ∃ phi : Fin k → ℝ, ∀ u v, 0 ≤ W u v + phi u - phi v) := by
  have hpres : ∀ phi : Fin k → ℝ, (∀ u v, 0 ≤ W u v + phi u - phi v) →
      ∀ u v, 0 ≤ execFloydWarshall W u v + phi u - phi v :=
    fun phi hJ => execFloydWarshallList_preserves_johnson (List.finRange k) W phi hJ
  constructor
  · intro phi hJ
    have h1 := hpres phi hJ
    refine ⟨h1, ?_⟩
    intro i
    have hi := h1 i i
    linarith
  · rintro ⟨i, hneg⟩ ⟨phi, hJ⟩
    have hi := hpres phi hJ i i
    linarith

lemma execFloydWarshallList_le_init {k : ℕ} (pivots : List (Fin k))
    (W : Fin k → Fin k → ℝ) :
    ∀ u v, execFloydWarshallList W pivots u v ≤ W u v := by
  induction pivots generalizing W with
  | nil => intro u v; exact le_refl _
  | cons m ms ih =>
      intro u v
      have h1 : execFloydWarshallList (tropicalRelax W m) ms u v ≤ tropicalRelax W m u v :=
        ih (tropicalRelax W m) u v
      have h2 : tropicalRelax W m u v ≤ W u v := min_le_left _ _
      exact le_trans h1 h2

theorem exec_floyd_warshall_monotone_and_rank1_sound
    {k : ℕ} (W D : Fin k → Fin k → ℝ) (u0 v0 : Fin k) (w' : ℝ) (phi : Fin k → ℝ)
    (hJ : ∀ u v, 0 ≤ D u v + phi u - phi v)
    (hw' : 0 ≤ w' + phi u0 - phi v0) :
    (∀ u v, execFloydWarshall W u v ≤ W u v) ∧
    (∀ u v, 0 ≤ execRank1Decrease D u0 v0 w' u v + phi u - phi v) ∧
    (∀ i, 0 ≤ execRank1Decrease D u0 v0 w' i i) := by
  have hr1 : ∀ u v, 0 ≤ execRank1Decrease D u0 v0 w' u v + phi u - phi v := by
    intro u v
    unfold execRank1Decrease
    rcases le_total (D u v) (D u u0 + w' + D v0 v) with hle | hle
    · rw [min_eq_left hle]
      exact hJ u v
    · rw [min_eq_right hle]
      have h1 := hJ u u0
      have h2 := hJ v0 v
      linarith
  refine ⟨execFloydWarshallList_le_init (List.finRange k) W, hr1, ?_⟩
  intro i
  have hi := hr1 i i
  linarith

end Route1.RecursiveFlow
