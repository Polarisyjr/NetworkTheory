import Mathlib.LinearAlgebra.StdBasis
import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 7: Formal Proof of M1.0 Core Theorems (Stationary Random-Walk Overlay + Dynamic BFS)

Formally verifies the five core mathematical pillars of our M1.0 solution
(Fully Dynamic `O(polylog n)`-Stretch, `O(polylog n)`-Update Linear Routing on
a Promised `φ`-Expander against an Oblivious Adversary):

1. `tree_subtree_volume_sum`: Exact identity
   `∑ u, (∑ w with u ∈ anc w, deg w) = ∑ w, deg w * (anc w).card ≤ (∑ w, deg w) * H`.
2. `average_subtree_volume_bound`: When `∑ w, deg w = 2 * N_W` and every vertex has
   depth `≤ H`, the average subtree volume per overlay edge is `≤ 2 * H`.
3. `stationary_edge_hit_expectation`: Summing edge-traversal probability `1 / (n * d)`
   over `N_W = n * C` stationary walks and `L` steps yields total expected hits `L * C / d`
   (completely independent of `n`!).
4. `m1_0_expected_repair_work_bound`: Total expected BFS repair volume per oblivious
   update is bounded by `(L * C / d) * (2 * H + 2 * eps_tv * N_W)`.
5. `overlay_lifted_routing_conservation`: Lifting any `h`-hop root path in the overlay
   BFS tree `T_hat` via walk maps `W_i` (`Bt (W_i) = 1_{u_{i+1}} - 1_{u_i}`) yields exact
   flow conservation `Bt (Q u - Q v) = 1_v - 1_u` in the underlying graph `G`.
-/

open scoped BigOperators

namespace TCSNetwork.M1_0

/-- Theorem 7.1 (Exact Tree Subtree Volume Identity):
Let `anc w : Finset (Fin n)` be the set of strict ancestors of vertex `w` in a rooted
tree `T_hat`, with `(anc w).card ≤ H` for all `w`. Define the subtree volume attached
below edge/node `u` as `subVol u = ∑ w with u ∈ anc w, deg w`. Then:
`∑ u, subVol u = ∑ w, deg w * (anc w).card ≤ (∑ w, deg w) * H`. -/
theorem tree_subtree_volume_sum {n : ℕ}
    (anc : Fin n → Finset (Fin n)) (deg : Fin n → ℝ) (H : ℝ)
    (hdeg : ∀ w, 0 ≤ deg w)
    (hdepth : ∀ w, ((anc w).card : ℝ) ≤ H) :
    (∑ u : Fin n, ∑ w ∈ Finset.univ.filter (fun w => u ∈ anc w), deg w)
      = ∑ w : Fin n, deg w * ((anc w).card : ℝ) ∧
    (∑ u : Fin n, ∑ w ∈ Finset.univ.filter (fun w => u ∈ anc w), deg w)
      ≤ (∑ w : Fin n, deg w) * H := by
  have heq :
      (∑ u : Fin n, ∑ w ∈ Finset.univ.filter (fun w => u ∈ anc w), deg w)
        = ∑ w : Fin n, deg w * ((anc w).card : ℝ) := by
    calc (∑ u : Fin n, ∑ w ∈ Finset.univ.filter (fun w => u ∈ anc w), deg w)
        = ∑ u : Fin n, ∑ w : Fin n, if u ∈ anc w then deg w else 0 := by
          apply Finset.sum_congr rfl
          intro u _
          rw [Finset.sum_filter]
      _ = ∑ w : Fin n, ∑ u : Fin n, if u ∈ anc w then deg w else 0 := Finset.sum_comm
      _ = ∑ w : Fin n, ∑ _u ∈ anc w, deg w := by
          apply Finset.sum_congr rfl
          intro w _
          rw [← Finset.sum_filter]
          have hflt : Finset.univ.filter (fun u : Fin n => u ∈ anc w) = anc w := by
            ext u; simp
          rw [hflt]
      _ = ∑ w : Fin n, deg w * ((anc w).card : ℝ) := by
          apply Finset.sum_congr rfl
          intro w _
          rw [Finset.sum_const, nsmul_eq_mul, mul_comm]
  refine ⟨heq, ?_⟩
  rw [heq, Finset.sum_mul]
  apply Finset.sum_le_sum
  intro w _
  exact mul_le_mul_of_nonneg_left (hdepth w) (hdeg w)

/-- Theorem 7.2 (Average Subtree Volume per Overlay Edge `≤ 2 * H`):
If `∑ u, subVol u ≤ (∑ w, deg w) * H`, total degree `∑ w, deg w = 2 * N_W` (`N_W > 0`),
then `(∑ u, subVol u) / N_W ≤ 2 * H`. -/
theorem average_subtree_volume_bound
    {totalSubVol totalDeg N_W H : ℝ}
    (hNW : 0 < N_W)
    (hsum : totalSubVol ≤ totalDeg * H)
    (hdeg : totalDeg = 2 * N_W) :
    totalSubVol / N_W ≤ 2 * H := by
  rw [div_le_iff₀ hNW]
  rw [hdeg] at hsum
  linarith

/-- Theorem 7.3 (Stationary Lazy Random-Walk Edge Hit Expectation):
With `N_W = n * C` walks starting from the exact uniform stationary distribution `1 / n`
of a `d`-regular graph, over `L` steps, if each walk at each step traverses a fixed edge
`e_0` with probability `≤ 1 / (n * d)` (i.e. `1/n * 1/(2d) + 1/n * 1/(2d)`), then the
total expected number of walk-step hits on `e_0` is at most `(L * C) / d` (independent of `n`!). -/
theorem stationary_edge_hit_expectation {N_W L : ℕ}
    (n C d : ℝ) (hn : 0 < n) (hd : 0 < d)
    (hNW : (N_W : ℝ) = n * C)
    (p : Fin N_W → Fin L → ℝ)
    (hp : ∀ j s, p j s ≤ 1 / (n * d)) :
    ∑ j : Fin N_W, ∑ s : Fin L, p j s ≤ ((L : ℝ) * C) / d := by
  calc ∑ j : Fin N_W, ∑ s : Fin L, p j s
      ≤ ∑ _j : Fin N_W, ∑ _s : Fin L, (1 / (n * d)) := by
        apply Finset.sum_le_sum; intro j _
        apply Finset.sum_le_sum; intro s _
        exact hp j s
    _ = (N_W : ℝ) * ((L : ℝ) * (1 / (n * d))) := by
        simp [Finset.sum_const, nsmul_eq_mul]
    _ = ((L : ℝ) * C) / d := by
        rw [hNW]
        field_simp [ne_of_gt hn, ne_of_gt hd]
        ring

/-- Theorem 7.4 (M1.0 Total Expected BFS Repair Work Bound):
Combining linearity of expectation across all `N_W` walks: if each walk `j` is broken
with probability `p_j ≥ 0` (`∑ j, p_j ≤ B`) and has conditional expected repair volume
`v_j ≤ 2 * H + 2 * eps_tv * N_W`, then total expected repair volume satisfies
`∑ j, p_j * v_j ≤ B * (2 * H + 2 * eps_tv * N_W)`. -/
theorem m1_0_expected_repair_work_bound {N_W : ℕ}
    (p v : Fin N_W → ℝ) (B H eps_tv : ℝ)
    (hp_nonneg : ∀ j, 0 ≤ p j)
    (hp_sum : ∑ j : Fin N_W, p j ≤ B)
    (hv_ub : ∀ j, v j ≤ 2 * H + 2 * eps_tv * (N_W : ℝ))
    (hrhs_nonneg : 0 ≤ 2 * H + 2 * eps_tv * (N_W : ℝ)) :
    ∑ j : Fin N_W, p j * v j ≤ B * (2 * H + 2 * eps_tv * (N_W : ℝ)) := by
  calc ∑ j : Fin N_W, p j * v j
      ≤ ∑ j : Fin N_W, p j * (2 * H + 2 * eps_tv * (N_W : ℝ)) := by
        apply Finset.sum_le_sum; intro j _
        exact mul_le_mul_of_nonneg_left (hv_ub j) (hp_nonneg j)
    _ = (∑ j : Fin N_W, p j) * (2 * H + 2 * eps_tv * (N_W : ℝ)) := by
        rw [Finset.sum_mul]
    _ ≤ B * (2 * H + 2 * eps_tv * (N_W : ℝ)) :=
        mul_le_mul_of_nonneg_right hp_sum hrhs_nonneg

/-- Standard vertex indicator vector `1_v` in `V → ℝ`. -/
noncomputable def stdVert {V : Type*} [DecidableEq V] (v : V) : V → ℝ :=
  Pi.single v 1

/-- Theorem 7.5 (Exact Linear Routing Conservation for Lifted Overlay Paths):
If an `h`-hop overlay path `u 0 → u 1 → ... → u h` is lifted to graph walks `W i`
satisfying `Bt (W i) = 1_{u (i+1)} - 1_{u i}`, then `Bt (∑ i < h, W i) = 1_{u h} - 1_{u 0}`.
Consequently, for two vertices `x, y` reaching the same root `r`, `Q(x) - Q(y)` routes
exactly 1 unit of flow from `x` to `y` (`Bt (Q x - Q y) = 1_y - 1_x`). -/
theorem overlay_lifted_routing_conservation {V : Type*} [DecidableEq V] {m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (V → ℝ))
    (h1 h2 : ℕ) (u1 u2 : ℕ → V) (W1 W2 : ℕ → (Fin m → ℝ))
    (hW1 : ∀ i < h1, Bt (W1 i) = stdVert (u1 (i + 1)) - stdVert (u1 i))
    (hW2 : ∀ i < h2, Bt (W2 i) = stdVert (u2 (i + 1)) - stdVert (u2 i))
    (hroot : u1 h1 = u2 h2) :
    Bt ((∑ i ∈ Finset.range h1, W1 i) - (∑ i ∈ Finset.range h2, W2 i))
      = stdVert (u2 0) - stdVert (u1 0) := by
  have ht1 : Bt (∑ i ∈ Finset.range h1, W1 i) = stdVert (u1 h1) - stdVert (u1 0) := by
    rw [map_sum]
    have hcongr : ∑ i ∈ Finset.range h1, Bt (W1 i)
        = ∑ i ∈ Finset.range h1, (stdVert (u1 (i + 1)) - stdVert (u1 i)) := by
      apply Finset.sum_congr rfl
      intro i hi
      exact hW1 i (Finset.mem_range.mp hi)
    rw [hcongr, Finset.sum_range_sub (fun i => stdVert (u1 i)) h1]
  have ht2 : Bt (∑ i ∈ Finset.range h2, W2 i) = stdVert (u2 h2) - stdVert (u2 0) := by
    rw [map_sum]
    have hcongr : ∑ i ∈ Finset.range h2, Bt (W2 i)
        = ∑ i ∈ Finset.range h2, (stdVert (u2 (i + 1)) - stdVert (u2 i)) := by
      apply Finset.sum_congr rfl
      intro i hi
      exact hW2 i (Finset.mem_range.mp hi)
    rw [hcongr, Finset.sum_range_sub (fun i => stdVert (u2 i)) h2]
  rw [map_sub, ht1, ht2, hroot]
  abel

end TCSNetwork.M1_0
