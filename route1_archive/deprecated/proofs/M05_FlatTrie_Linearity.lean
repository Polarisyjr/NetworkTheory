import Mathlib.LinearAlgebra.StdBasis
import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 5: Exact Flow Conservation & LCA Cancellation of the Flat Multi-Scale Trie Routing (Phase 3 Sec 2)

Formally verifies our Phase 3 positive construction:
Given `L + 1` scales `0, 1, ..., L`, for each scale `k` an ES-tree path-to-center map
`P k : V → (Fin m → ℝ)` satisfying `Bt (P k v) = 1_{center k v} - 1_v`, and trie witnesses
`w k v : V` sharing centers at levels `k` and `k + 1`:
1. `flat_trie_flow_conservation`: `Bt (Q v) = 1_{center L v} - 1_v` (exact telescoping!).
2. `flat_trie_routes_uv`: When all vertices share a top root center `r_top`,
   `Bt (Q u - Q v) = 1_v - 1_u` (valid unit `u → v` flow in `G`!).
3. `flat_trie_lca_cancellation`: All trie-edge terms at levels `k ≥ j*` where
   `w k u = w k v` cancel identically to `0` in `Q u - Q v`, leaving only levels `< j*`.
-/

open scoped BigOperators

namespace TCSNetwork.FlatTrie

/-- Standard vertex indicator vector `1_v` in `V → ℝ`. -/
noncomputable def stdVert {V : Type*} [DecidableEq V] (v : V) : V → ℝ :=
  Pi.single v 1

/-- Flat Multi-Scale Trie routing walk `Q(v)` from `v` up through `L` levels:
`Q(v) = P 0 v + ∑ k ∈ Finset.range L, (P (k + 1) (w k v) - P k (w k v))`. -/
noncomputable def trieWalk {V : Type*} {m : ℕ}
    (L : ℕ)
    (P : ℕ → V → (Fin m → ℝ))
    (w : ℕ → V → V)
    (v : V) : Fin m → ℝ :=
  P 0 v + ∑ k ∈ Finset.range L, (P (k + 1) (w k v) - P k (w k v))

/-- Theorem 5.1 (Exact Telescoping Flow Conservation):
If `Bt (P k x) = 1_{center k x} - 1_x` for all `k, x`, and every witness `w k v`
belongs to the same level-`k` and level-`(k+1)` ES-tree clusters as `v`
(`center k (w k v) = center k v` and `center (k+1) (w k v) = center (k+1) v`),
then `Bt (trieWalk L P w v) = 1_{center L v} - 1_v`. -/
theorem flat_trie_flow_conservation {V : Type*} [DecidableEq V] {m : ℕ}
    (L : ℕ)
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (V → ℝ))
    (center : ℕ → V → V)
    (P : ℕ → V → (Fin m → ℝ))
    (w : ℕ → V → V)
    (hP : ∀ k x, Bt (P k x) = stdVert (center k x) - stdVert x)
    (hw_lo : ∀ k v, k < L → center k (w k v) = center k v)
    (hw_hi : ∀ k v, k < L → center (k + 1) (w k v) = center (k + 1) v)
    (v : V) :
    Bt (trieWalk L P w v) = stdVert (center L v) - stdVert v := by
  simp only [trieWalk, map_add, map_sum, map_sub, hP]
  have hterm :
      ∑ k ∈ Finset.range L,
        ((stdVert (center (k + 1) (w k v)) - stdVert (w k v)) -
         (stdVert (center k (w k v)) - stdVert (w k v)))
      = ∑ k ∈ Finset.range L, (stdVert (center (k + 1) v) - stdVert (center k v)) := by
    apply Finset.sum_congr rfl
    intro k hk
    have hkL : k < L := Finset.mem_range.mp hk
    rw [hw_hi k v hkL, hw_lo k v hkL]
    abel
  rw [hterm, Finset.sum_range_sub (fun k => stdVert (center k v)) L]
  abel

/-- Theorem 5.2 (Valid Unit `u → v` Flow):
If all vertices share a common top-level center (`center L u = center L v`),
then `Q u - Q v` routes 1 unit of flow from `u` to `v`:
`Bt (Q u - Q v) = 1_v - 1_u`. -/
theorem flat_trie_routes_uv {V : Type*} [DecidableEq V] {m : ℕ}
    (L : ℕ)
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (V → ℝ))
    (center : ℕ → V → V)
    (P : ℕ → V → (Fin m → ℝ))
    (w : ℕ → V → V)
    (hP : ∀ k x, Bt (P k x) = stdVert (center k x) - stdVert x)
    (hw_lo : ∀ k v, k < L → center k (w k v) = center k v)
    (hw_hi : ∀ k v, k < L → center (k + 1) (w k v) = center (k + 1) v)
    (u v : V) (htop : center L u = center L v) :
    Bt (trieWalk L P w u - trieWalk L P w v) = stdVert v - stdVert u := by
  rw [map_sub, flat_trie_flow_conservation L Bt center P w hP hw_lo hw_hi u,
      flat_trie_flow_conservation L Bt center P w hP hw_lo hw_hi v, htop]
  abel

/-- Theorem 5.3 (Exact LCA Cancellation):
If `u` and `v` share the same trie witness at all levels `k ≥ j*` (`j* ≤ L`),
then `trieWalk L P w u - trieWalk L P w v` depends ONLY on levels `< j*`:
`trieWalk L P w u - trieWalk L P w v = trieWalk j* P w u - trieWalk j* P w v`. -/
theorem flat_trie_lca_cancellation {V : Type*} {m : ℕ}
    (L jstar : ℕ) (hj : jstar ≤ L)
    (P : ℕ → V → (Fin m → ℝ))
    (w : ℕ → V → V)
    (u v : V)
    (hlca : ∀ k, jstar ≤ k → k < L → w k u = w k v) :
    trieWalk L P w u - trieWalk L P w v = trieWalk jstar P w u - trieWalk jstar P w v := by
  simp only [trieWalk]
  have hsplit : ∀ x,
      ∑ k ∈ Finset.range L, (P (k + 1) (w k x) - P k (w k x))
        = (∑ k ∈ Finset.range jstar, (P (k + 1) (w k x) - P k (w k x)))
          + ∑ k ∈ Finset.Ico jstar L, (P (k + 1) (w k x) - P k (w k x)) := by
    intro x
    have hdisj : Disjoint (Finset.range jstar) (Finset.Ico jstar L) := by
      rw [Finset.disjoint_left]
      intro k hk1 hk2
      have h1 := Finset.mem_range.mp hk1
      have h2 := (Finset.mem_Ico.mp hk2).1
      omega
    have hunion : Finset.range jstar ∪ Finset.Ico jstar L = Finset.range L := by
      ext k
      simp only [Finset.mem_union, Finset.mem_range, Finset.mem_Ico]
      omega
    rw [← Finset.sum_union hdisj, hunion]
  rw [hsplit u, hsplit v]
  have htail :
      ∑ k ∈ Finset.Ico jstar L, (P (k + 1) (w k u) - P k (w k u))
        = ∑ k ∈ Finset.Ico jstar L, (P (k + 1) (w k v) - P k (w k v)) := by
    apply Finset.sum_congr rfl
    intro k hk
    have ⟨hge, hlt⟩ := Finset.mem_Ico.mp hk
    rw [hlca k hge hlt]
  rw [htail]
  abel

end TCSNetwork.FlatTrie
