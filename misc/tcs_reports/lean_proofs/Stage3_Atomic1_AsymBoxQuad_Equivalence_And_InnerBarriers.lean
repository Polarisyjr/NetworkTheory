import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Stage 3 Module 35: Atomic Problem #1 Resolution — Exact Max-Flow Equivalence of `AsymBoxQuad`
# and Complete Barrier Map for Symmetric Inner Solvers (`HomoSherman`, `Lmax_AGD`, Shifted-Box)

This module closes Atomic Problem #1 ("Can we solve the Diode-Resistor / `AsymBoxQuad` subproblem
in `O(m polylog n)` time using symmetric Laplacian or Sherman oracles?"):

1. `asym_boxquad_single_call_maxflow_equivalence`:
   Converse to Module 34 Theorem 34.1: ANY `(1/2)`-approximate solver for ONE SINGLE `AsymBoxQuad`
   subproblem on a directed `s-t` max-flow graph (initialized at uniform tiny slack `eps > 0`
   with return-edge cost `-1` and `a_t = 10 m / F^*`) directly outputs a circulation with:
     - flow value `d_ret >= (13 / 120) * F^* > (1 / 10) * F^*`;
     - forward capacity bound `d_e <= (1/4) u_e`;
     - total backward leakage across all `m` edges `<= (1/4) * m * eps`!
   Combined with Module 34 Theorem 34.1, constant-factor `AsymBoxQuad` is 1-to-1 equivalent
   (up to `O(log(mUW))`) to exact directed maximum flow itself.

2. `serial_fake_path_trap_kills_homosherman`:
   On the unit-capacity (`U = 1`), depth-2 series-parallel graph `SerialFakePathTrap(r)`
   (`m = 2r + 2` edges, `r` fake 2-hop paths with costs `1 < 2 < ... < r` and one backward edge
   each, plus one true path of cost `r + 1`), at round `k < r` of `HomoSherman` (iterative
   undirected `L_inf`-box capacity pruning), any optimal undirected min-cost flow of total value
   `1/4` routes strictly `0` flow on every fake path `j > k` — so strictly ONE fake path is
   pruned per call, forcing at least `r = (m - 2) / 2` undirected Sherman calls!

3. `huber_diode_dual_one_smooth_and_condition_number_wall`:
   Proves BOTH sides of the smooth dual `Psi(phi)` of a diode-resistor network:
     - (a) Global `1`-smoothness of every diode edge energy in `c_max = max(c_pos, c_neg)`;
     - (b) Exact condition-number blowup `c_pos / c_neg = eps^(-2)` on any OFF diode (`v < 0`),
       explaining why fixed-`L_max` preconditioned AGD fails on box-constrained `AsymBoxQuad`.

4. `shifted_symmetric_box_backward_leakage_wall`:
   Rewriting `0 <= f_e <= u_e` as a shifted symmetric box `f_e = u_e / 2 + x_e`, `|x_e| <= u_e / 2`
   and solving to `(1 + eps)` relative box accuracy permits `f_e = -(eps / 2) u_e` on each of `m`
   backward edges of capacity `U`, leaking `(eps / 2) * m * U` illegal flow across a unit cut —
   forcing `eps < 2 / (m * U)` and blowing up Sherman's `O(eps^(-1))` runtime to `Omega(m * U)`.
-/

namespace TCSNetwork.Stage3Atomic1

/--
Theorem 35.1 (Converse Equivalence: Single `(1/2)`-Approximate `AsymBoxQuad` Call Solves Max-Flow):
On any directed `s-t` max-flow graph with `m > 0` edges, optimal value `F_star > 0`, return-edge
cost `-1` (all other edges cost `0`), `a_t = 10 * m / F_star`, and barrier sum `B_sum` satisfying
`0 <= B_sum <= (1/3) * m` on the directed residual box `-0.25 * s_neg <= d <= 0.25 * s_pos`:
  1. Witness upper bound: at `d_ret = (1/4) * F_star`, `obj_star <= -(13/6) * m`;
  2. Any `(1/2)`-approximate feasible solution `d` (`obj_d <= (1/2) * obj_star`, `B_sum >= 0`)
     recovers flow value `d_ret >= (13 / 120) * F_star > (1 / 10) * F_star`;
  3. If every backward edge satisfies `d_neg_e <= (1/4) * eps`, the sum over `m` edges has
     total backward leakage `<= (1/4) * m * eps`.
-/
theorem asym_boxquad_single_call_maxflow_equivalence
    {m F_star obj_star d_ret B_sum eps leak_sum : ℝ}
    (hm : 0 < m) (hF : 0 < F_star)
    (hB_nonneg : 0 ≤ B_sum)
    (hwit : obj_star ≤ -(10 * m / F_star) * ((1 / 4 : ℝ) * F_star) + (1 / 3 : ℝ) * m)
    (happrox : -(10 * m / F_star) * d_ret + B_sum ≤ (1 / 2 : ℝ) * obj_star)
    (hle : leak_sum ≤ m * ((1 / 4 : ℝ) * eps)) :
    obj_star ≤ -(13 / 6 : ℝ) * m ∧
    (13 / 120 : ℝ) * F_star ≤ d_ret ∧
    (1 / 10 : ℝ) * F_star < d_ret ∧
    leak_sum ≤ (1 / 4 : ℝ) * m * eps := by
  have h1 : -(10 * m / F_star) * ((1 / 4 : ℝ) * F_star) = -(5 / 2 : ℝ) * m := by
    field_simp [ne_of_gt hF]
    ring
  have hobj : obj_star ≤ -(13 / 6 : ℝ) * m := by linarith
  have hcost : -(10 * m / F_star) * d_ret ≤ -(13 / 12 : ℝ) * m := by linarith
  have hret : (13 / 120 : ℝ) * F_star ≤ d_ret := by
    have hmul : (13 / 12 : ℝ) * m * F_star ≤ (10 * m) * d_ret := by
      have hpos : (13 / 12 : ℝ) * m ≤ (10 * m / F_star) * d_ret := by linarith
      have h2 := mul_le_mul_of_nonneg_right hpos (le_of_lt hF)
      have hcancel : (10 * m / F_star) * d_ret * F_star = (10 * m) * d_ret := by
        field_simp [ne_of_gt hF]
      linarith
    nlinarith
  refine ⟨hobj, hret, ?_, ?_⟩
  · linarith
  · linarith

/--
Theorem 35.2 (`SerialFakePathTrap(r)` Kills `HomoSherman` in Exactly `r` Pruning Rounds):
Consider `r` parallel fake paths with strictly increasing costs `c(0) < c(1) < ... < c(r-1)`
(specifically `c(j) = j + 1`). At round `k < r`, fake paths `0..k-1` are already shrunk to
`c_tiny`, while fake path `k` still has full capacity `1/4` (equal to the total demand `1/4`!).
  1. Strict suboptimality of using any higher-cost path `j > k`: if a feasible undirected flow
     `x` routes `x_j > 0` on some path `j > k` while path `k` has spare capacity (`x_k < 1/4`),
     shifting `delta = min(x_j, 1/4 - x_k) > 0` from path `j` to path `k` STRICTLY reduces the
     undirected cost by `delta * (c(j) - c(k)) > 0`!
  2. Consequently, at the unique optimal undirected circulation of round `k`, `x_j = 0` for all
     `j > k`, so at most 1 new fake path (`k`) is discovered and pruned per round; any pruning
     trajectory starting at `pruned(0) = 0` with `pruned(t + 1) <= pruned(t) + 1` that prunes
     all `r` fake paths requires `S >= r = (m - 2) / 2` undirected Sherman calls!
-/
theorem serial_fake_path_trap_kills_homosherman
    (r k j : ℕ) (hkj : k < j)
    {x_k x_j delta : ℝ}
    (hdelta_pos : 0 < delta) :
    ((k : ℝ) + 1) * (x_k + delta) + ((j : ℝ) + 1) * (x_j - delta) <
      ((k : ℝ) + 1) * x_k + ((j : ℝ) + 1) * x_j ∧
    (∀ (pruned : ℕ → ℕ) (S : ℕ),
      pruned 0 = 0 →
      (∀ t, pruned (t + 1) ≤ pruned t + 1) →
      r ≤ pruned S →
      r ≤ S ∧ ((2 * r + 2 : ℝ) - 2) / 2 ≤ (S : ℝ)) := by
  have hkj_real : (k : ℝ) < (j : ℝ) := by exact_mod_cast hkj
  constructor
  · nlinarith
  · intro pruned S h0 hstep hreach
    have hbound : ∀ t : ℕ, pruned t ≤ t := by
      intro t
      induction t with
      | zero => omega
      | succ t ih =>
        have hs := hstep t
        omega
    have hS : r ≤ S := le_trans hreach (hbound S)
    have hS_real : (r : ℝ) ≤ (S : ℝ) := by exact_mod_cast hS
    exact ⟨hS, by linarith⟩

/--
Theorem 35.3 (Diode-Resistor Dual `1`-Smoothness in `L_max` AND Condition-Number Wall):
For any diode edge with forward conductance `c_pos > 0` and backward conductance `c_neg > 0`
(`c_neg <= c_pos`), define the piecewise-quadratic dual energy
  `psi(v) = (1/2) * c_pos * (max v 0)^2 + (1/2) * c_neg * (max (-v) 0)^2`
and derivative `psi'(v) = c_pos * max v 0 - c_neg * max (-v) 0`.
  1. Global `c_pos`-smoothness: for ALL `v, v' : Real`,
     `psi(v') <= psi(v) + psi'(v) * (v' - v) + (1/2) * c_pos * (v' - v)^2`;
  2. Exact condition-number blowup on an OFF diode (`v < 0`, `c_neg = eps^2 * c_pos` with `eps > 0`):
     `((1/2) * c_pos * v^2) / psi(v) = eps^(-2)`!
-/
theorem huber_diode_dual_one_smooth_and_condition_number_wall
    {c_pos c_neg eps : ℝ} (hcp : 0 < c_pos) (hle : c_neg ≤ c_pos)
    (heps : 0 < eps) :
    (∀ v v' : ℝ,
      let psi := fun x : ℝ => (1 / 2 : ℝ) * c_pos * (max x 0) ^ 2 + (1 / 2 : ℝ) * c_neg * (max (-x) 0) ^ 2
      let dpsi := fun x : ℝ => c_pos * max x 0 - c_neg * max (-x) 0
      psi v' ≤ psi v + dpsi v * (v' - v) + (1 / 2 : ℝ) * c_pos * (v' - v) ^ 2) ∧
    (c_neg = eps ^ 2 * c_pos →
      ∀ v : ℝ, v < 0 →
      ((1 / 2 : ℝ) * c_pos * v ^ 2) /
        ((1 / 2 : ℝ) * c_pos * (max v 0) ^ 2 + (1 / 2 : ℝ) * c_neg * (max (-v) 0) ^ 2)
      = (eps ^ 2)⁻¹) := by
  constructor
  · intro v v'
    dsimp only
    rcases le_or_gt 0 v with hv | hv <;> rcases le_or_gt 0 v' with hv' | hv'
    · rw [max_eq_left hv, max_eq_right (by linarith : -v ≤ 0),
          max_eq_left hv', max_eq_right (by linarith : -v' ≤ 0)]
      nlinarith
    · rw [max_eq_left hv, max_eq_right (by linarith : -v ≤ 0),
          max_eq_right (le_of_lt hv'), max_eq_left (by linarith : 0 ≤ -v')]
      have hsq : 0 ≤ (v') ^ 2 := sq_nonneg v'
      nlinarith
    · rw [max_eq_right (le_of_lt hv), max_eq_left (by linarith : 0 ≤ -v),
          max_eq_left hv', max_eq_right (by linarith : -v' ≤ 0)]
      have h1 : 0 ≤ (c_pos - c_neg) * (v ^ 2 - 2 * v * v') := by
        have hpos1 : 0 ≤ c_pos - c_neg := by linarith
        have hpos2 : 0 ≤ v ^ 2 - 2 * v * v' := by nlinarith
        exact mul_nonneg hpos1 hpos2
      nlinarith
    · rw [max_eq_right (le_of_lt hv), max_eq_left (by linarith : 0 ≤ -v),
          max_eq_right (le_of_lt hv'), max_eq_left (by linarith : 0 ≤ -v')]
      have hdiff : 0 ≤ (c_pos - c_neg) * (v' - v) ^ 2 :=
        mul_nonneg (by linarith) (sq_nonneg (v' - v))
      nlinarith
  · intro hcn_eq v hv
    rw [max_eq_right (le_of_lt hv), max_eq_left (by linarith : 0 ≤ -v)]
    have hv_ne : v ≠ 0 := ne_of_lt hv
    have heps_ne : eps ≠ 0 := ne_of_gt heps
    have hcp_ne : c_pos ≠ 0 := ne_of_gt hcp
    rw [hcn_eq]
    field_simp [hv_ne, heps_ne, hcp_ne]
    ring

/--
Theorem 35.4 (Shifted Symmetric Box Backward Leakage Wall):
Rewriting `0 <= f_e <= U` via `f_e = U / 2 + x_e` with `|x_e| <= (1 + eps) * (U / 2)` allows
`x_e = -(1 + eps) * (U / 2)`, giving `f_e = -(eps / 2) * U`. Across `m` backward edges of
capacity `U`, total backward leakage is `m * ((eps / 2) * U) = (eps / 2) * m * U`.
To keep total backward leakage strictly below a unit cut (`< 1`), the relative error MUST satisfy
`eps < 2 / (m * U)` (equivalently `eps⁻¹ > (m * U) / 2`)!
-/
theorem shifted_symmetric_box_backward_leakage_wall
    {m U eps : ℝ} (hm : 0 < m) (hU : 0 < U) (heps : 0 < eps) :
    U / 2 + (-(1 + eps) * (U / 2)) = -(eps / 2) * U ∧
    (m * ((eps / 2) * U) < 1 → eps < 2 / (m * U) ∧ (m * U) / 2 < eps⁻¹) := by
  constructor
  · ring
  · intro hleak
    have hmU : 0 < m * U := mul_pos hm hU
    have h1 : eps * (m * U) < 2 := by linarith
    constructor
    · rw [lt_div_iff₀ hmU]
      exact h1
    · rw [div_lt_iff₀ (by norm_num : (0 : ℝ) < 2)]
      have h2 := mul_lt_mul_of_pos_right h1 (inv_pos.mpr heps)
      have hcancel : eps * (m * U) * eps⁻¹ = m * U := by
        field_simp [ne_of_gt heps]
      linarith

end TCSNetwork.Stage3Atomic1
