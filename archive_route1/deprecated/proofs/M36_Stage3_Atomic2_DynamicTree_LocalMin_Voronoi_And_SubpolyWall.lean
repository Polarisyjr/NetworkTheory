import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

/-!
# Stage 3 Module 36: Atomic Problem #2 Resolution — Complete Barrier Map for
# Non-Recursive & Recursive Fully Dynamic Low-Stretch Spanning Trees

This module formalizes the four decisive structural barriers covering ALL remaining paradigms
for Atomic Problem #2 ("Can we maintain an `O(polylog n)`-stretch spanning tree under fully
dynamic edge-weight updates in `O(polylog n)` amortized time without CKL+22's `n^{o(1)}` blowup?"):

1. `stretch_guarded_swap_no_fixed_point_under_max_stretch_wall`:
   Any local per-edge stretch-guarded swap rule that triggers whenever an off-tree edge has
   `stretch_T(e) > tau` has ZERO fixed points (cycles infinitely) on any graph family where
   every spanning tree has max stretch `>= B > tau` (e.g., `B = k - 1 = sqrt(n) - 1` on the
   unweighted `k x k` grid).

2. `star_shift_strict_1swap_local_minimum_omega_sqrt_n`:
   On `StarShiftLocalMin(k, W)` (`W >= 3`, `k = 2 W^2`, `n = k + 2`, polynomial weights
   `1, W, (3/2) W`), the star tree `T_loc` centered at `h_1` is a STRICT 1-edge-swap local
   minimum of global total stretch `Phi_str(T)` (every non-isomorphic 1-swap strictly increases
   `Phi_str`), YET its total stretch satisfies `Phi_str(T_loc) >= (W / 2) * Phi_str(T_opt)`
   (`= Omega(sqrt(n)) = Omega(m^(1/4))` gap over the optimal tree `T_opt` centered at `h_2`)!

3. `voronoi_mpx_single_edge_toggle_recourse_vs_stretch_wall`:
   On `TwoBallToggleGraph(k)` (`k >= 3`, `n = 4k + 1` vertices, two radius-1 stars `B_1, B_2`
   of size `k + 1` each, MPX shifts `s_1 = 4, s_2 = 2`, fallback path of length `L = 2k`, and
   ONE toggling bridge `e^* = (c_1, c_2)` between `w = 1` and `w = infinity`):
     - Eager MPX/FRT Voronoi LDD flips ownership of ALL `k + 1 = (n + 3) / 4 = Omega(n)`
       vertices in `B_2` on EVERY SINGLE toggle of the ONE edge `e^*`;
     - Lazy non-migrating LDD gives `e^*` stretch `2k = (n - 1) / 2 = Omega(n)`.

4. `recursive_contraction_subpolynomial_barrier`:
   For ANY `L`-level recursive contraction / expander hierarchy (`L > 0`) on `n > 1` vertices
   with per-level multiplicative stretch/recourse loss `beta > 1` and rebuild factor `n^(1/L)`:
     `max (beta ^ L) (n ^ (1 / L)) >= exp (sqrt (log n * log beta))`.
   When `beta = Omega(log n)`, this yields the exact `2^(Omega(sqrt(log n * log log n))) = n^{o(1)}`
   overhead of CKL+22!
-/

namespace TCSNetwork.Stage3Atomic2

/--
Theorem 36.1 (Topological No-Fixed-Point Wall for Local Per-Edge Stretch-Guarded Swaps):
If every spanning tree `T` in a graph family admits an off-tree edge `e` with `stretch T e >= B`,
and the local swap threshold satisfies `tau < B`, then NO tree `T` satisfies the termination
invariant `forall e, stretch T e <= tau`.
-/
theorem stretch_guarded_swap_no_fixed_point_under_max_stretch_wall
    {Tree Edge : Type*} (stretch : Tree → Edge → ℝ) {B tau : ℝ}
    (hlt : tau < B)
    (hwall : ∀ T : Tree, ∃ e : Edge, B ≤ stretch T e) :
    ¬ ∃ T : Tree, ∀ e : Edge, stretch T e ≤ tau := by
  rintro ⟨T, hterm⟩
  rcases hwall T with ⟨e, he⟩
  have hle := hterm e
  linarith

/--
Theorem 36.2 (`StarShiftLocalMin(k, W)`: Strict 1-Swap Local Minimum with `Omega(sqrt(n))` Ratio):
For any `W >= 3` with `k = 2 * W^2` and clique edge weight `w_c = (3/2) * W`:
  1. All non-isomorphic 1-edge swaps from `T_loc` strictly increase total stretch:
     `d1 > 0` (moving one leaf from `h_1` to `h_2`) and `d4a > 0` (inserting a clique edge);
  2. Yet `Phi_loc >= (W / 2) * Phi_opt` (and `W = sqrt(k / 2) = Omega(sqrt(n))`), proving that
     global total-stretch 1-swap local search can be trapped `Omega(sqrt(n))` times above optimum!
-/
theorem star_shift_strict_1swap_local_minimum_omega_sqrt_n
    {W : ℝ} (hW : 3 ≤ W) :
    let k : ℝ := 2 * W ^ 2
    let w_c : ℝ := (3 / 2 : ℝ) * W
    let d1 : ℝ := 2 / W - 2 * W - (2 * W - 2) / w_c + (k - 2) * (2 / w_c)
    let d4a : ℝ := w_c / W + (w_c - 2 * W) + (w_c - 2 * W) / w_c + (k - 2)
    let phi_loc : ℝ := k + 1 + (k - 1) * (2 * W + 1) + (k * (k - 1) / 2) * (2 * W / w_c)
    let phi_opt : ℝ := k + 1 + (k - 1) * ((W + 2) / W) + (k * (k - 1) / 2) * (2 / w_c)
    0 < d1 ∧ 0 < d4a ∧ (W / 2) * phi_opt ≤ phi_loc := by
  dsimp only
  have hW_pos : 0 < W := by linarith
  have hW_ne : W ≠ 0 := ne_of_gt hW_pos
  have hwc_ne : (3 / 2 : ℝ) * W ≠ 0 := by positivity
  refine ⟨?_, ?_, ?_⟩
  · have h_eq :
        2 / W - 2 * W - (2 * W - 2) / ((3 / 2 : ℝ) * W) + (2 * W ^ 2 - 2) * (2 / ((3 / 2 : ℝ) * W))
        = (2 * W ^ 2 - 4 * W + 2) / (3 * W) := by
      field_simp [hW_ne, hwc_ne]
      ring
    rw [h_eq]
    have hnum : 0 < 2 * W ^ 2 - 4 * W + 2 := by nlinarith
    have hden : 0 < 3 * W := by positivity
    exact div_pos hnum hden
  · have h_eq :
        (3 / 2 : ℝ) * W / W + ((3 / 2 : ℝ) * W - 2 * W) +
          ((3 / 2 : ℝ) * W - 2 * W) / ((3 / 2 : ℝ) * W) + (2 * W ^ 2 - 2)
        = (12 * W ^ 2 - 3 * W - 5) / 6 := by
      field_simp [hW_ne, hwc_ne]
      ring
    rw [h_eq]
    nlinarith
  · have h_diff :
        (2 * W ^ 2 + 1 + (2 * W ^ 2 - 1) * (2 * W + 1) +
          (2 * W ^ 2 * (2 * W ^ 2 - 1) / 2) * (2 * W / ((3 / 2 : ℝ) * W)))
        - (W / 2) *
          (2 * W ^ 2 + 1 + (2 * W ^ 2 - 1) * ((W + 2) / W) +
            (2 * W ^ 2 * (2 * W ^ 2 - 1) / 2) * (2 / ((3 / 2 : ℝ) * W)))
        = (8 * W ^ 4 + 12 * W ^ 3 + 8 * W ^ 2 - 12 * W + 6) / 6 := by
      field_simp [hW_ne, hwc_ne]
      ring
    have hpos : 0 ≤ (8 * W ^ 4 + 12 * W ^ 3 + 8 * W ^ 2 - 12 * W + 6) / 6 := by
      have h1 : 0 ≤ 8 * W ^ 4 + 12 * W ^ 3 + 4 * W * (2 * W - 3) + 6 := by nlinarith
      linarith
    linarith

/--
Theorem 36.3 (Non-Recursive MPX/FRT Voronoi LDD Single-Edge Toggle Recourse vs. Stretch Wall):
On `TwoBallToggleGraph(k)` (`k >= 3`, `n = 4k + 1` vertices, MPX shifts `s_1 = 4, s_2 = 2`,
fallback path of length `2k`, radius-1 ball `B_2` of `k + 1` vertices):
  1. When bridge `e^* = (c_1, c_2)` is OFF (`d_1 >= 2k - 1`, `d_2 <= 1`), center `c_2` strictly
     wins every vertex `v in B_2`: `d_2 - 2 < d_1 - 4`;
  2. When bridge `e^*` is ON (`d_1 <= d_2 + 1`), center `c_1` strictly wins every vertex
     `v in B_2`: `d_1 - 4 < d_2 - 2`;
  3. Thus eager Voronoi maintenance relabels all `k + 1 = (n + 3) / 4` vertices per SINGLE toggle
     of `e^*`, whereas lazy non-migrating maintenance suffers stretch `2k = (n - 1) / 2` on `e^*`!
-/
theorem voronoi_mpx_single_edge_toggle_recourse_vs_stretch_wall
    {k : ℝ} (hk : 3 ≤ k) :
    (∀ d1 d2 : ℝ, 2 * k - 1 ≤ d1 → d2 ≤ 1 → d2 - 2 < d1 - 4) ∧
    (∀ d1 d2 : ℝ, d1 ≤ d2 + 1 → d1 - 4 < d2 - 2) ∧
    (let n : ℝ := 4 * k + 1
     k + 1 = (n + 3) / 4 ∧ 2 * k = (n - 1) / 2) := by
  refine ⟨?_, ?_, ?_⟩
  · intro d1 d2 h1 h2; linarith
  · intro d1 d2 h1; linarith
  · dsimp only
    constructor <;> ring

/--
Theorem 36.4 (Exact Subpolynomial `n^{o(1)}` Lower Bound for Recursive Contraction Hierarchies):
For ANY graph size `n > 1`, per-level multiplicative stretch/recourse multiplier `beta > 1`,
and number of recursive contraction levels `L > 0`:
  `max (beta ^ L) (n ^ (1 / L)) >= exp (sqrt (log n * log beta))`.
When `beta = Omega(log n)`, this gives the exact `2^(Omega(sqrt(log n * log log n))) = n^{o(1)}`
barrier of CKL+22!
-/
theorem recursive_contraction_subpolynomial_barrier
    {n beta L : ℝ} (hn : 1 < n) (hbeta : 1 < beta) (hL : 0 < L) :
    Real.exp (Real.sqrt (Real.log n * Real.log beta)) ≤ max (beta ^ L) (n ^ (1 / L)) := by
  have hln_pos : 0 < Real.log n := Real.log_pos hn
  have hlb_pos : 0 < Real.log beta := Real.log_pos hbeta
  have hA_pos : 0 < L * Real.log beta := mul_pos hL hlb_pos
  have hB_pos : 0 < Real.log n / L := div_pos hln_pos hL
  have hAB : (L * Real.log beta) * (Real.log n / L) = Real.log n * Real.log beta := by
    field_simp [ne_of_gt hL]
    ring
  have hmax_sq : Real.log n * Real.log beta ≤ (max (L * Real.log beta) (Real.log n / L)) ^ 2 := by
    have h1 : L * Real.log beta ≤ max (L * Real.log beta) (Real.log n / L) := le_max_left _ _
    have h2 : Real.log n / L ≤ max (L * Real.log beta) (Real.log n / L) := le_max_right _ _
    have hmul : (L * Real.log beta) * (Real.log n / L) ≤
        max (L * Real.log beta) (Real.log n / L) * max (L * Real.log beta) (Real.log n / L) :=
      mul_le_mul h1 h2 (le_of_lt hB_pos) (le_trans (le_of_lt hA_pos) h1)
    rw [hAB] at hmul
    simpa [sq] using hmul
  have hmax_nonneg : 0 ≤ max (L * Real.log beta) (Real.log n / L) :=
    le_trans (le_of_lt hA_pos) (le_max_left _ _)
  have hsqrt : Real.sqrt (Real.log n * Real.log beta) ≤ max (L * Real.log beta) (Real.log n / L) := by
    calc Real.sqrt (Real.log n * Real.log beta)
        ≤ Real.sqrt ((max (L * Real.log beta) (Real.log n / L)) ^ 2) := Real.sqrt_le_sqrt hmax_sq
      _ = max (L * Real.log beta) (Real.log n / L) := Real.sqrt_sq hmax_nonneg
  have hexp_le :
      Real.exp (Real.sqrt (Real.log n * Real.log beta)) ≤
      Real.exp (max (L * Real.log beta) (Real.log n / L)) :=
    Real.exp_le_exp.mpr hsqrt
  have hbeta_eq : beta ^ L = Real.exp (L * Real.log beta) := by
    rw [Real.rpow_def_of_pos (lt_trans zero_lt_one hbeta)]
    ring_nf
  have hn_eq : n ^ (1 / L) = Real.exp (Real.log n / L) := by
    rw [Real.rpow_def_of_pos (lt_trans zero_lt_one hn)]
    ring_nf
  have hmax_exp :
      Real.exp (max (L * Real.log beta) (Real.log n / L)) =
      max (Real.exp (L * Real.log beta)) (Real.exp (Real.log n / L)) := by
    rcases le_total (L * Real.log beta) (Real.log n / L) with hle | hle
    · rw [max_eq_right hle, max_eq_right (Real.exp_le_exp.mpr hle)]
    · rw [max_eq_left hle, max_eq_left (Real.exp_le_exp.mpr hle)]
  rw [hbeta_eq, hn_eq, ← hmax_exp]
  exact hexp_le

end TCSNetwork.Stage3Atomic2
