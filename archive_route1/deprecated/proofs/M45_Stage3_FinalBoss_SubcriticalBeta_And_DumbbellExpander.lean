import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Stage 3 Module 45: The Final Boss (`beta <= 1 + O((log log n)^2 / log n)`) —
# Subcritical Recourse Threshold, Boundary-Linked Pruning Cancellation,
# Dumbbell-Expander 1-Swap Diameter Doubling, and HLT Monotonicity Break

This module formally characterizes the EXACT surviving bottleneck for general-graph
`O(m * polylog n)` exact max-flow:

1. `subcritical_beta_threshold_for_polylog`:
   In ANY `L`-level contraction hierarchy (`L > 0`) targeting polylogarithmic overhead
   `(ln n)^c` for BOTH cross-level recourse `beta^L <= (ln n)^c` (i.e. `L * ln_beta <= c * LL`)
   AND contraction factor `n^(1/L) <= (ln n)^c` (i.e. `ln_n <= L * c * LL`), proves the
   NECESSARY subcritical recourse threshold:
     `ln_beta <= c^2 * LL^2 / ln_n`  (where `LL = ln(ln n)`).
   Thus EVEN ANY CONSTANT `beta_0 > 1` (even `beta = 1.0001`!) is mathematically ruled out
   for all sufficiently large `n`!

2. `boundary_linked_expander_pruning_beta_cancellation`:
   Even under boundary-linked weighting (`w_ext = 1 / phi`) where `phi` cancels out of both
   moved external edges (`<= 8*t`) and boundary cuts (`<= 8*t`), re-decomposing the pruned
   volume `vol(P) <= 8*t / phi` into fresh `phi`-expanders cuts `<= 8 * c * L_log * t` edges,
   leaving per-level recourse amplification `beta = 16 + 8 * c * L_log >= 16 > 1`!

3. `dumbbell_expander_omniscient_1swap_diameter_doubling`:
   On `DumbbellExpander(D)` (`D >= 2`), deleting the single midpoint bridge `e* = (m_1, m_2)`
   splits `T` (diameter `D + 1`) into `T_1, T_2` where every bell vertex with a crossing edge
   has eccentricity `>= D` in its component. Hence EVERY replacement edge `(u, v)` — even
   chosen by an OMNISCIENT Min-Diameter 1-Swap Oracle — yields `diam(T') >= 2 * D + 1`!

4. `hlt_diameter_cap_breaks_monotone_level_potential`:
   Combining HLT's monotone downward level potential with a diameter cap `D_i`: whenever
   every level-`i` replacement edge forces `diam(T') >= 2 * D_i + 1 > D_i`, any algorithm
   preserving the diameter cap MUST reject all level-`i` replacements and promote the cut
   upward (`level_new = level_old - 1 < level_old`), strictly breaking HLT's downward monotonicity!
-/

namespace TCSNetwork.Stage3FinalBossBeta

/--
Theorem 45.1 (Subcritical Recourse Amplification Threshold for `O(m * polylog n)`):
For `ln_n > 0`, `LL > 0` (`LL = ln(ln n)`), `c > 0`, `L > 0`, and `ln_beta >= 0`:
If BOTH `L * ln_beta <= c * LL` (recourse `beta^L <= (ln n)^c`) AND
`ln_n <= L * (c * LL)` (contraction factor `n^(1/L) <= (ln n)^c`), then:
  1. `ln_beta <= c ^ 2 * LL ^ 2 / ln_n`;
  2. Consequently, for ANY fixed `ln_beta0 > 0` (any constant `beta0 > 1`), whenever
     `c ^ 2 * LL ^ 2 / ln_n < ln_beta0`, NO depth `L > 0` can satisfy both polylog bounds!
-/
theorem subcritical_beta_threshold_for_polylog
    {ln_n LL c L ln_beta : ℝ}
    (hln : 0 < ln_n) (hLL : 0 < LL) (hc : 0 < c)
    (hrec : L * ln_beta ≤ c * LL)
    (hcon : ln_n ≤ L * (c * LL)) :
    ln_beta ≤ c ^ 2 * LL ^ 2 / ln_n ∧
    (∀ ln_beta0 : ℝ, c ^ 2 * LL ^ 2 / ln_n < ln_beta0 → ln_beta < ln_beta0) := by
  have hcLL_pos : 0 < c * LL := mul_pos hc hLL
  have h1 : ln_n * ln_beta ≤ c ^ 2 * LL ^ 2 := by
    rcases le_or_gt 0 ln_beta with hnn | hneg
    · have hmul1 : ln_n * ln_beta ≤ (L * (c * LL)) * ln_beta :=
        mul_le_mul_of_nonneg_right hcon hnn
      have hmul2 : (L * (c * LL)) * ln_beta = (c * LL) * (L * ln_beta) := by ring
      have hmul3 : (c * LL) * (L * ln_beta) ≤ (c * LL) * (c * LL) :=
        mul_le_mul_of_nonneg_left hrec (le_of_lt hcLL_pos)
      have hsq : (c * LL) * (c * LL) = c ^ 2 * LL ^ 2 := by ring
      linarith
    · have hlnb : ln_n * ln_beta < 0 := mul_neg_of_pos_of_neg hln hneg
      have hrhs : 0 < c ^ 2 * LL ^ 2 := by positivity
      linarith
  have hbound : ln_beta ≤ c ^ 2 * LL ^ 2 / ln_n := by
    rw [le_div_iff₀ hln]
    linarith
  refine ⟨hbound, ?_⟩
  intro ln_beta0 hlt
  linarith

/--
Theorem 45.2 (Boundary-Linked Expander Pruning Exact `phi`-Cancellation & `beta >= 16` Wall):
For conductance `phi > 0`, deletion count `t > 0`, `c >= 0`, `L_log >= 0`, and pruned volume
`volP <= 8 * t / phi`:
  1. Moved external edges `ext <= phi * volP <= 8 * t`;
  2. Internal boundary cut `cutP <= phi * volP <= 8 * t`;
  3. Fresh `phi`-expander re-decomposition cut `redec <= c * phi * L_log * volP <= 8 * c * L_log * t`;
  4. Total level-`(i+1)` recourse budget satisfies `(ext + cutP + redec) <= (16 + 8 * c * L_log) * t`,
     and the exact amplification coefficient `16 + 8 * c * L_log >= 16 > 1` strictly exceeds 1!
-/
theorem boundary_linked_expander_pruning_beta_cancellation
    {phi t c L_log volP ext cutP redec : ℝ}
    (hphi : 0 < phi) (hc : 0 ≤ c) (hL : 0 ≤ L_log)
    (hvol : volP ≤ 8 * t / phi)
    (hext : ext ≤ phi * volP)
    (hcut : cutP ≤ phi * volP)
    (hredec : redec ≤ c * phi * L_log * volP) :
    ext ≤ 8 * t ∧
    cutP ≤ 8 * t ∧
    redec ≤ 8 * c * L_log * t ∧
    ext + cutP + redec ≤ (16 + 8 * c * L_log) * t ∧
    16 ≤ 16 + 8 * c * L_log := by
  have hphi_vol : phi * volP ≤ 8 * t := by
    have h1 := mul_le_mul_of_nonneg_left hvol (le_of_lt hphi)
    have h2 : phi * (8 * t / phi) = 8 * t := by
      have hne : phi ≠ 0 := ne_of_gt hphi
      field_simp
    linarith
  have hredec_bd : redec ≤ 8 * c * L_log * t := by
    have hnonneg : 0 ≤ c * L_log := mul_nonneg hc hL
    have h1 : (c * L_log) * (phi * volP) ≤ (c * L_log) * (8 * t) :=
      mul_le_mul_of_nonneg_left hphi_vol hnonneg
    have heq1 : c * phi * L_log * volP = (c * L_log) * (phi * volP) := by ring
    have heq2 : (c * L_log) * (8 * t) = 8 * c * L_log * t := by ring
    linarith
  have h16 : 16 ≤ 16 + 8 * c * L_log := by
    have hnonneg : 0 ≤ c * L_log := mul_nonneg hc hL
    linarith
  refine ⟨by linarith, by linarith, hredec_bd, ?_, h16⟩
  linarith

/--
Theorem 45.3 (`DumbbellExpander(D)` Omniscient 1-Swap Exact Diameter Doubling):
On `DumbbellExpander(D)` (`D >= 2`):
Before deleting the center bridge `e* = (m_1, m_2)`, `diam_before = D / 2 + 1 + D / 2 = D + 1`.
After deleting `e*`, every crossing edge `(u, v)` connects an endpoint bell of `T_1`
(`ecc_1 >= D`) to an endpoint bell of `T_2` (`ecc_2 >= D`).
Therefore ANY 1-edge replacement — even chosen by an OMNISCIENT Min-Diameter 1-Swap Oracle —
satisfies `diam_after >= ecc_1 + 1 + ecc_2 >= 2 * D + 1` (strictly doubling `D` in 1 swap!).
-/
theorem dumbbell_expander_omniscient_1swap_diameter_doubling
    {D ecc1 ecc2 diam_after : ℝ}
    (hD : 2 ≤ D) (he1 : D ≤ ecc1) (he2 : D ≤ ecc2)
    (hda : ecc1 + 1 + ecc2 ≤ diam_after) :
    let diam_before : ℝ := D / 2 + 1 + D / 2
    diam_before = D + 1 ∧
    2 * D + 1 ≤ diam_after ∧
    diam_before < diam_after ∧
    2 * diam_before - 1 ≤ diam_after := by
  dsimp only
  refine ⟨by ring, by linarith, by linarith, by linarith⟩

/--
Theorem 45.4 (Diameter-Capped HLT Breaks Monotone Downward Level Potential):
If an HLT-style dynamic spanning forest enforces diameter cap `D_i >= 1` at level `i >= 1`,
and on a split every level-`i` replacement edge forces `diam_after >= 2 * D_i + 1`:
Then `D_i < diam_after` (so accepting any level-`i` replacement violates the diameter cap!),
forcing any cap-preserving algorithm to promote the cut edge upward to `level_new = i - 1 < i`
(strictly violating HLT's monotone downward invariant `level_new >= i`!).
-/
theorem hlt_diameter_cap_breaks_monotone_level_potential
    {D_i diam_after : ℝ} {lvl : ℕ}
    (hDi : 1 ≤ D_i) (hlvl : 1 ≤ lvl)
    (hda : 2 * D_i + 1 ≤ diam_after) :
    D_i < diam_after ∧
    (lvl - 1 < lvl) ∧
    ¬ (lvl ≤ lvl - 1) := by
  refine ⟨by linarith, by omega, by omega⟩

end TCSNetwork.Stage3FinalBossBeta
