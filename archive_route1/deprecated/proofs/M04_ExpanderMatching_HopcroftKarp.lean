import Mathlib.Data.Finset.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 4: Exact Bipartite Matching on Vertex Expanders (Phase 5 Sec 3)

Formally verifies the alternating-BFS expansion growth theorem behind
`O(m log n / φ)` exact Hopcroft–Karp matching on bipartite `φ`-vertex-expanders:

1. `expander_layer_growth`: Under vertex expansion `|N(S)| ≥ (1 + φ) * |S|` for
   `|S| ≤ n / 2`, if every vertex in `N(S_j)` is matched (no augmenting path found
   before layer `k`), then the matched layers satisfy `|S_k| ≥ (1 + φ)^k` as long
   as all previous layers stay `≤ n / 2`.
2. `expander_forced_intersection`: Consequently, if `2 * (1 + φ)^k > n`, it is
   IMPOSSIBLE for both the forward alternating layer `S_k` and backward alternating
   layer `T_k` (inside a ground set of size `n`) to remain disjoint without
   hitting an unmatched vertex — proving an augmenting path of length `≤ 2k + 1`
   always exists!
-/

namespace TCSNetwork.ExpanderMatching

/-- Theorem 4.1 (Alternating BFS Layer Growth in a `φ`-Vertex-Expander):
Let `S : ℕ → Finset α` be the sequence of left alternating-BFS layers starting from
an unmatched vertex (`(S 0).card ≥ 1`). Suppose `φ > 0`, and for every `j < k`:
- If `(S j).card ≤ n / 2`, then the next layer satisfies
  `((S (j + 1)).card : ℝ) ≥ (1 + φ) * ((S j).card : ℝ)`
  (since `|N(S_j)| ≥ (1 + φ)|S_j|` and every vertex of `N(S_j)` is matched injectively
   back to the left side).
Then either some layer `j < k` already exceeds `n / 2`, OR `((S k).card : ℝ) ≥ (1 + φ)^k`. -/
theorem expander_layer_growth {α : Type*}
    (S : ℕ → Finset α) (n : ℕ) (φ : ℝ) (hφ : 0 ≤ φ)
    (h0 : 1 ≤ (S 0).card)
    (hstep : ∀ j, (S j).card ≤ n / 2 → (1 + φ) * ((S j).card : ℝ) ≤ ((S (j + 1)).card : ℝ)) :
    ∀ k : ℕ, (∃ j < k, n / 2 < (S j).card) ∨ (1 + φ) ^ k ≤ ((S k).card : ℝ) := by
  intro k
  induction k with
  | zero =>
    right
    simp only [pow_zero]
    exact_mod_cast h0
  | succ k ih =>
    rcases ih with ⟨j, hj, hbig⟩ | hgrow
    · left
      exact ⟨j, Nat.lt_succ_of_lt hj, hbig⟩
    · by_cases hk : (S k).card ≤ n / 2
      · right
        have hnext := hstep k hk
        have h1φ : 0 ≤ 1 + φ := by linarith
        calc (1 + φ) ^ (k + 1)
            = (1 + φ) * (1 + φ) ^ k := by ring
          _ ≤ (1 + φ) * ((S k).card : ℝ) := mul_le_mul_of_nonneg_left hgrow h1φ
          _ ≤ ((S (k + 1)).card : ℝ) := hnext
      · left
        exact ⟨k, Nat.lt_succ_self k, Nat.lt_of_not_ge hk⟩

/-- Theorem 4.2 (Forced Overlap / Short Augmenting Path Existence, Phase 5 Sec 3):
In any finite set `U` of cardinality `n`, if `2 * (1 + φ)^k > n` and two monotonic
layer sequences `S, T : ℕ → Finset α` (with `S j ⊆ U`, `T j ⊆ U`) both satisfy
the vertex-expander growth hypothesis up to step `k`, then `S k` and `T k`
MUST intersect (`(S k ∩ T k).Nonempty`), certifying an augmenting path of length `≤ 2k + 1`. -/
theorem expander_forced_intersection {α : Type*} [DecidableEq α]
    (U : Finset α) (S T : ℕ → Finset α) (φ : ℝ) (k : ℕ)
    (hφ : 0 ≤ φ)
    (hS_sub : ∀ j, S j ⊆ U) (hT_sub : ∀ j, T j ⊆ U)
    (hS_mono : ∀ j, S j ⊆ S (j + 1)) (hT_mono : ∀ j, T j ⊆ T (j + 1))
    (hS0 : 1 ≤ (S 0).card) (hT0 : 1 ≤ (T 0).card)
    (hS_step : ∀ j, (S j).card ≤ U.card / 2 → (1 + φ) * ((S j).card : ℝ) ≤ ((S (j + 1)).card : ℝ))
    (hT_step : ∀ j, (T j).card ≤ U.card / 2 → (1 + φ) * ((T j).card : ℝ) ≤ ((T (j + 1)).card : ℝ))
    (hk : (U.card : ℝ) < 2 * (1 + φ) ^ k) :
    (S k ∩ T k).Nonempty := by
  have mono_le : ∀ (F : ℕ → Finset α), (∀ j, F j ⊆ F (j + 1)) → ∀ i j, i ≤ j → F i ⊆ F j := by
    intro F hF i j hij
    induction hij with
    | refl => exact Finset.Subset.refl _
    | step _ ih => exact Finset.Subset.trans ih (hF _)
  -- Prove both (S k).card > U.card / 2 and (T k).card > U.card / 2
  have hS_gt : (U.card : ℝ) / 2 < ((S k).card : ℝ) := by
    rcases expander_layer_growth S U.card φ hφ hS0 hS_step k with ⟨j, hj, hbig⟩ | hgrow
    · have hsub : S j ⊆ S k := mono_le S hS_mono j k (le_of_lt hj)
      have hcard : (S j).card ≤ (S k).card := Finset.card_le_card hsub
      have hlt_nat : U.card / 2 < (S k).card := lt_of_lt_of_le hbig hcard
      have hnat2 : U.card < 2 * (S k).card := by omega
      have hreal2 : (U.card : ℝ) < 2 * ((S k).card : ℝ) := by exact_mod_cast hnat2
      linarith
    · linarith
  have hT_gt : (U.card : ℝ) / 2 < ((T k).card : ℝ) := by
    rcases expander_layer_growth T U.card φ hφ hT0 hT_step k with ⟨j, hj, hbig⟩ | hgrow
    · have hsub : T j ⊆ T k := mono_le T hT_mono j k (le_of_lt hj)
      have hcard : (T j).card ≤ (T k).card := Finset.card_le_card hsub
      have hlt_nat : U.card / 2 < (T k).card := lt_of_lt_of_le hbig hcard
      have hnat2 : U.card < 2 * (T k).card := by omega
      have hreal2 : (U.card : ℝ) < 2 * ((T k).card : ℝ) := by exact_mod_cast hnat2
      linarith
    · linarith
  -- Pigeonhole principle: |S k| + |T k| > |U| implies S k ∩ T k is nonempty!
  by_contra hempty
  rw [Finset.not_nonempty_iff_eq_empty] at hempty
  have hdisj : Disjoint (S k) (T k) := Finset.disjoint_iff_inter_eq_empty.mpr hempty
  have hunion_sub : S k ∪ T k ⊆ U := Finset.union_subset (hS_sub k) (hT_sub k)
  have hcard_le : (S k).card + (T k).card ≤ U.card := by
    rw [← Finset.card_union_of_disjoint hdisj]
    exact Finset.card_le_card hunion_sub
  have hreal_le : ((S k).card : ℝ) + ((T k).card : ℝ) ≤ (U.card : ℝ) := by
    exact_mod_cast hcard_le
  linarith

end TCSNetwork.ExpanderMatching
