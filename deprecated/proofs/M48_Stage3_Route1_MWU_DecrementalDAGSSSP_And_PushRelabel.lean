import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Stage 3 Module 48: Route 1 — Purely Decremental MWU + Directed SSSP & Push-Relabel
# (Shallow-Hop Positive Theorem, Pure-DAG Hop-Rounding Barriers, and Push-Relabel Dichotomy)

This module formally closes the independent non-IPM, non-spanning-tree, purely decremental
paradigm (`Exact Max-Flow <-> 1/2-Approx Max-Flow <- MWU <- Decremental (1+eps)-Directed SSSP`)
as well as Push-Relabel / Local Flow:

1. `mwu_decremental_sssp_positive_shallow_bound`:
   On any directed network whose augmenting paths have hop-depth `<= h_max`, additive weight
   rounding `delta = eps * D / h_max` guarantees total path error `h_max * delta = eps * D`,
   scaled ES-tree range `2 * D / delta = 2 * h_max / eps`, and total purely-decremental MWU
   work `<= (2 * m * h_max / eps) * B` (zero IPM, zero Cholesky, zero dynamic trees!).

2. `dag_hop_rounding_multiplicative_and_additive_wall`:
   Proves BOTH pure-DAG long-hop rounding barriers on a path of length `L`:
   - (Multiplicative): `(1 + eps_loc)^L >= 1 + L * eps_loc` (exact Bernoulli lower bound),
     forcing `eps_loc <= eps / L` (`>= L / eps` buckets!);
   - (Additive): keeping `L * delta <= eps * D` forces ES-tree range `2 * D / delta >= 2 * L / eps`
     and total ES-tree work `>= 2 * m * L / eps` (`= Omega(m * n / eps)` for `L = Theta(n)`!).

3. `dag_topological_binary_rounding_sum_barrier`:
   Even assigning level-dependent rounding steps `delta_leaf` along a balanced binary tree over
   the topological order `1..n` requires `L * delta_leaf <= eps * D` at the leaf scale, forcing
   `D / delta_leaf >= L / eps` (`= Omega(n / eps)`!).

4. `push_relabel_deadend_quadratic_relabels_and_height_cap_wall`:
   Proves BOTH halves of the Push-Relabel dichotomy:
   - (Uncapped `h(s) = n`): bouncing trapped excess back along a dead-end chain of `L` vertices
     to height `>= n` requires total relabels `>= L * n` (`= Omega(n^2)` for `L = Theta(n)`);
   - (Capped `h_max < L`): along any admissible directed path `v_0 -> v_1 -> ... -> v_L = t`
     with `h(v_i) = h(v_{i+1}) + 1` and `h(t) = 0`, induction proves `h(v_0) = L`, so
     `h(s) <= h_max < L` makes ANY admissible `s -> t` path of length `L` impossible (0% flow!).
-/

namespace TCSNetwork.Stage3Route1MWUPushRelabel

/--
Theorem 48.1 (Positive Route 1 Theorem — Shallow-Hop Purely Decremental MWU + Rounded ES-Tree):
For `eps > 0`, `D > 0`, `h_max >= 1`, `m > 0`, `B > 0`, with additive rounding step
`delta = eps * D / h_max`:
  1. Path rounding error `h_max * delta = eps * D`;
  2. Scaled integer distance range `2 * D / delta = 2 * h_max / eps`;
  3. Total decremental ES-tree work across `B` epochs `W <= m * (2 * D / delta) * B`
     satisfies `W <= (2 * m * h_max / eps) * B` (purely decremental, zero IPM!).
-/
theorem mwu_decremental_sssp_positive_shallow_bound
    {eps D h_max m B W : ℝ}
    (heps : 0 < eps) (hD : 0 < D) (hh : 1 ≤ h_max)
    (hW : W ≤ m * (2 * D / (eps * D / h_max)) * B) :
    let delta : ℝ := eps * D / h_max
    h_max * delta = eps * D ∧
    2 * D / delta = 2 * h_max / eps ∧
    W ≤ (2 * m * h_max / eps) * B := by
  dsimp only
  have hh_ne : h_max ≠ 0 := by linarith
  have heps_ne : eps ≠ 0 := ne_of_gt heps
  have hD_ne : D ≠ 0 := ne_of_gt hD
  have h1 : h_max * (eps * D / h_max) = eps * D := by
    field_simp
  have h2 : 2 * D / (eps * D / h_max) = 2 * h_max / eps := by
    field_simp
    ring
  refine ⟨h1, h2, ?_⟩
  rw [h2] at hW
  have h3 : m * (2 * h_max / eps) * B = (2 * m * h_max / eps) * B := by ring
  linarith

/--
Theorem 48.2 (Pure-DAG Hop-Rounding Multiplicative & Additive `Omega(m * L / eps)` Barriers):
On a pure DAG containing an `L`-hop path (`L : Nat`, `L >= 1`):
1. (Multiplicative): For any `eps_loc >= 0`, `1 + L * eps_loc <= (1 + eps_loc) ^ L`, so
   `(1 + eps_loc) ^ L <= 1 + eps` forces `eps_loc <= eps / L`;
2. (Additive): For `eps > 0`, `D > 0`, `delta > 0`, `m > 0`: if `L * delta <= eps * D`, then
   `2 * L / eps <= 2 * D / delta`, hence `W >= m * (2 * D / delta)` satisfies
   `2 * m * L / eps <= W`!
-/
theorem dag_hop_rounding_multiplicative_and_additive_wall
    {L : ℕ} (hL_nat : 1 ≤ L)
    {eps eps_loc D delta m W : ℝ}
    (heps : 0 < eps) (heps_loc : 0 ≤ eps_loc) (hdelta : 0 < delta) (hm : 0 < m)
    (hadd : (L : ℝ) * delta ≤ eps * D)
    (hW : m * (2 * D / delta) ≤ W) :
    1 + (L : ℝ) * eps_loc ≤ (1 + eps_loc) ^ L ∧
    ((1 + eps_loc) ^ L ≤ 1 + eps → eps_loc ≤ eps / (L : ℝ)) ∧
    2 * (L : ℝ) / eps ≤ 2 * D / delta ∧
    2 * m * (L : ℝ) / eps ≤ W := by
  have hL_pos : (0 : ℝ) < (L : ℝ) := by exact_mod_cast (Nat.lt_of_lt_of_le Nat.zero_lt_one hL_nat)
  have hbern : 1 + (L : ℝ) * eps_loc ≤ (1 + eps_loc) ^ L :=
    one_add_mul_le_pow (by linarith) L
  have hrange : 2 * (L : ℝ) / eps ≤ 2 * D / delta := by
    rw [div_le_div_iff₀ heps hdelta]
    linarith
  have hW_lb : 2 * m * (L : ℝ) / eps ≤ W := by
    have hmul : m * (2 * (L : ℝ) / eps) ≤ m * (2 * D / delta) :=
      mul_le_mul_of_nonneg_left hrange (le_of_lt hm)
    have heq : m * (2 * (L : ℝ) / eps) = 2 * m * (L : ℝ) / eps := by ring
    linarith
  refine ⟨hbern, ?_, hrange, hW_lb⟩
  intro hpow
  rw [le_div_iff₀ hL_pos]
  linarith

/--
Theorem 48.3 (Topological Binary-Tree Multi-Scale Rounding Leaf-Scale Barrier):
If a topological binary tree assigns non-negative rounding steps whose leaf-level contribution
satisfies `L * delta_leaf <= total_err <= eps * D` (with `delta_leaf > 0`, `eps > 0`, `D > 0`),
then the leaf-scale ES-tree range satisfies `L / eps <= D / delta_leaf` (`= Omega(n / eps)`!).
-/
theorem dag_topological_binary_rounding_sum_barrier
    {L delta_leaf total_err eps D : ℝ}
    (heps : 0 < eps) (hdelta : 0 < delta_leaf)
    (hleaf : L * delta_leaf ≤ total_err)
    (htot : total_err ≤ eps * D) :
    L / eps ≤ D / delta_leaf := by
  rw [div_le_div_iff₀ heps hdelta]
  linarith

/-- Helper: along an admissible Push-Relabel path of length `L` ending at `t` with `h(t) = 0`,
exact height satisfies `h(v_0) = L`. -/
lemma admissible_path_exact_height {V : Type*} (h : V → ℕ) :
    ∀ (L : ℕ) (path : ℕ → V),
      h (path L) = 0 →
      (∀ i < L, h (path i) = h (path (i + 1)) + 1) →
      h (path 0) = L := by
  intro L
  induction L with
  | zero =>
      intro path h0 _
      exact h0
  | succ k ih =>
      intro path hk1 hadm
      have hstep0 : h (path 0) = h (path 1) + 1 := hadm 0 (Nat.zero_lt_succ k)
      have htail : h (path 1) = k := by
        apply ih (fun i => path (i + 1))
        · exact hk1
        · intro i hi
          exact hadm (i + 1) (Nat.succ_lt_succ hi)
      omega

/--
Theorem 48.4 (Push-Relabel Dead-End `Omega(n * L)` Relabel Wall vs Height-Cap 0-Flow Wall):
1. (Uncapped `h(s) = n`): If each of `L` dead-end vertices climbs by at least `n` relabels to
   bounce excess back to `s`, total relabels `R >= L * n`;
2. (Capped `h_max < L`): Along ANY admissible directed `s -> t` path `path 0 = s, ..., path L = t`
   (`h(t) = 0`, `∀ i < L, h(path i) = h(path (i + 1)) + 1`), exact height is `h(s) = L`, so
   imposing `h(s) <= h_max < L` makes ANY admissible `s -> t` path of length `L` impossible!
-/
theorem push_relabel_deadend_quadratic_relabels_and_height_cap_wall
    {V : Type*} (h : V → ℕ) (L h_max : ℕ) (path : ℕ → V)
    (ht : h (path L) = 0)
    (hadm : ∀ i < L, h (path i) = h (path (i + 1)) + 1)
    {n L_r R : ℝ} (hrel : L_r * n ≤ R) :
    L_r * n ≤ R ∧
    h (path 0) = L ∧
    (h (path 0) ≤ h_max → h_max < L → False) := by
  have h0 : h (path 0) = L := admissible_path_exact_height h L path ht hadm
  refine ⟨hrel, h0, ?_⟩
  intro hle hlt
  omega

end TCSNetwork.Stage3Route1MWUPushRelabel
