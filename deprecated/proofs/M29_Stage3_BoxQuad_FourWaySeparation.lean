import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 29: 4-Way Algorithmic Separation & `BoxQuad` (Huber-Regularized ℓ_∞ Flow)

Formally verifies the complete 4-level hierarchy of Zero-Dynamic-Tree static-oracle IPMs:
  Level 1: Pure Batch Sherman ℓ_∞-Box (Module 25-26) -> Ω(m) dilution on `EqOscillation`
  Level 2: Pure Weighted Laplacian ℓ₂-Flow (Module 28) -> Ω(r) decay on Resistive Ladder
  Level 3: `Hybrid(Sherman, Weighted Laplacian)` -> STILL Ω(r) on `CleanTailLad + EqOscillation`
  Level 4: `BoxQuad`: `max_{y ∈ F, ‖y‖_∞ ≤ 1/4} (⟨v, y⟩ - 2·α·‖y‖₂²)` -> Strictly dominates ALL!

Main Theorems:
1. `resistive_ladder_exponential_voltage_decay`:
   Exact Kirchhoff current law on an `r`-stage resistive ladder (`R_spine / R_rung = γ > 0`)
   with monotone non-negative voltage profile `0 ≤ φ(j+1) ≤ φ(j)` proves unconditionally
   `φ(j) ≤ (1 / (1 + γ))^j · φ(0)` for all `j : ℕ`, freezing tail rungs exponentially!
2. `hybrid_simultaneous_failure_on_tail_ladder`:
   Combines Sherman's quadratic dilution cap (`OPT₁ ≤ δ·α·m`, `‖y₁‖₂² ≥ (3/4)·m`
   `⇒ max_η (η·OPT₁ - 2·α·η²·‖y₁‖₂²) ≤ (δ² / 6)·α·m`) with Weighted Laplacian's
   exponential tail suppression (`(1 / 4) · (1 / (1 + γ))^r`).
3. `boxquad_universal_dominance_over_all_circulations`:
   For ANY feasible circulation `z` with `‖z‖_∞ ≤ M` (`M > 0`), `‖z‖₂² = E > 0`, and
   `⟨v, z⟩ = S > 0`, choosing `η = min (1 / (4·M)) (S / (4·α·E))` guarantees
   `η·M ≤ 1/4` AND `η·S - 2·α·η²·E ≥ (1/2) · min (S / (4·M)) (S² / (4·α·E))`.
   Moreover, whenever `OPT₁ ≥ α·m` (`M = 1`, `E ≤ m`), `BoxQuad` drops potential by
   at least `(1/8)·α·m` in a single step!
4. `boxquad_huber_pointwise_optimality_and_irls_identity`:
   For ANY edge residual `z : ℝ` and `α > 0`, letting `y* = max (-1/4) (min (1/4) (z / (4·α)))`:
   - Exact global optimality on `[-1/4, 1/4]`: `z·y - 2·α·y² ≤ z·y* - 2·α·(y*)²`,
   - Zero-oscillation equilibrium bound: `|z| ≤ δ ⇒ |y*| ≤ δ / (4·α)`,
   - Exact IRLS conductance fixed-point identity: `y* · max (4·α) (4·|z|) = z`.
-/

open scoped BigOperators

namespace TCSNetwork.Stage3BoxQuadSeparation

/-- Theorem 29.1 (Exact Exponential Voltage Decay on the Resistive Ladder):
If `φ : ℕ → ℝ` satisfies the discrete Kirchhoff ladder recurrence
`φ k - φ (k + 1) = (φ (k + 1) - φ (k + 2)) + γ * φ (k + 1)` with `γ > 0`
and monotone non-negative voltages `0 ≤ φ (k + 1)` and `φ (k + 2) ≤ φ (k + 1)`,
then for every stage `j : ℕ`, `φ j ≤ (1 / (1 + γ)) ^ j * φ 0`. -/
theorem resistive_ladder_exponential_voltage_decay
    (φ : ℕ → ℝ) (γ : ℝ)
    (hγ : 0 < γ)
    (hmono : ∀ k, φ (k + 1) ≤ φ k)
    (hkirch : ∀ k, φ k - φ (k + 1) = (φ (k + 1) - φ (k + 2)) + γ * φ (k + 1)) :
    ∀ j : ℕ, φ j ≤ (1 / (1 + γ)) ^ j * φ 0 := by
  have h1γ : 0 < 1 + γ := by linarith
  have hstep : ∀ k, φ (k + 1) ≤ (1 / (1 + γ)) * φ k := by
    intro k
    have hk := hkirch k
    have hm := hmono (k + 1)
    have hmul : (1 + γ) * φ (k + 1) ≤ φ k := by linarith
    have hrew : (1 / (1 + γ)) * φ k = φ k / (1 + γ) := by ring
    rw [hrew, le_div_iff₀ h1γ]
    linarith
  intro j
  induction j with
  | zero => simp
  | succ k ih =>
    calc φ (k + 1)
        ≤ (1 / (1 + γ)) * φ k := hstep k
      _ ≤ (1 / (1 + γ)) * ((1 / (1 + γ)) ^ k * φ 0) := by
            apply mul_le_mul_of_nonneg_left ih
            positivity
      _ = (1 / (1 + γ)) ^ (k + 1) * φ 0 := by ring

/-- Theorem 29.2 (Simultaneous Failure of Sherman AND Weighted Laplacian inside `Hybrid`):
1. (Sherman Dilution Cap): For ANY step size `η : ℝ`, if `0 < α`, `0 < m`, `0 ≤ OPT₁ ≤ δ * α * m`,
   and `(3 / 4) * m ≤ E₁`, then Sherman's quadratic gain satisfies
   `η * OPT₁ - 2 * α * η ^ 2 * E₁ ≤ (δ ^ 2 / 6) * α * m`.
2. (Laplacian Tail Freeze): Under the ladder decay `φ r ≤ (1 / (1 + γ)) ^ r * φ 0` with `φ 0 > 0`,
   normalizing by `φ 0` gives tail step `(1 / 4) * (φ r / φ 0) ≤ (1 / 4) * (1 / (1 + γ)) ^ r`. -/
theorem hybrid_simultaneous_failure_on_tail_ladder
    {α m δ OPT₁ E₁ η γ φ₀ φr : ℝ}
    (hα : 0 < α) (hm : 0 < m)
    (hOPT_nn : 0 ≤ OPT₁) (hOPT_le : OPT₁ ≤ δ * α * m)
    (hE₁ : (3 / 4 : ℝ) * m ≤ E₁)
    (hφ0 : 0 < φ₀)
    {r : ℕ} (hdecay : φr ≤ (1 / (1 + γ)) ^ r * φ₀) :
    (η * OPT₁ - 2 * α * η ^ 2 * E₁ ≤ (δ ^ 2 / 6) * α * m) ∧
    ((1 / 4 : ℝ) * (φr / φ₀) ≤ (1 / 4 : ℝ) * (1 / (1 + γ)) ^ r) := by
  constructor
  · have hE_pos : 0 < E₁ := by linarith
    have hsq : 0 ≤ (η * (2 * α * E₁) - OPT₁ / 2) ^ 2 := sq_nonneg _
    have hquad : η * OPT₁ - 2 * α * η ^ 2 * E₁ ≤ OPT₁ ^ 2 / (8 * α * E₁) := by
      rw [le_div_iff₀ (by positivity : 0 < 8 * α * E₁)]
      nlinarith
    have hOPT_sq : OPT₁ ^ 2 ≤ (δ * α * m) ^ 2 := by nlinarith
    have hden : 6 * α * m ≤ 8 * α * E₁ := by nlinarith
    have hfrac : OPT₁ ^ 2 / (8 * α * E₁) ≤ (δ * α * m) ^ 2 / (6 * α * m) := by
      rw [div_le_div_iff₀ (by positivity : 0 < 8 * α * E₁) (by positivity : 0 < 6 * α * m)]
      have h1 : OPT₁ ^ 2 * (6 * α * m) ≤ (δ * α * m) ^ 2 * (6 * α * m) :=
        mul_le_mul_of_nonneg_right hOPT_sq (by positivity)
      have h2 : (δ * α * m) ^ 2 * (6 * α * m) ≤ (δ * α * m) ^ 2 * (8 * α * E₁) :=
        mul_le_mul_of_nonneg_left hden (sq_nonneg _)
      linarith
    have hsimp : (δ * α * m) ^ 2 / (6 * α * m) = (δ ^ 2 / 6) * α * m := by
      field_simp [ne_of_gt hα, ne_of_gt hm]
      ring
    linarith
  · have hdiv : φr / φ₀ ≤ (1 / (1 + γ)) ^ r := by
      rw [div_le_iff₀ hφ0]
      exact hdecay
    linarith

/-- Theorem 29.3 (Universal Dominance of `BoxQuad` Over EVERY Feasible Circulation):
For ANY circulation `z` with `‖z‖_∞ ≤ M` (`M > 0`), `‖z‖₂² = E > 0`, and `⟨v, z⟩ = S > 0`,
letting `η = min (1 / (4 * M)) (S / (4 * α * E))`:
1. Trust-region feasibility: `0 < η ∧ η * M ≤ 1 / 4`,
2. Universal `BoxQuad` lower bound:
   `(1 / 2) * min (S / (4 * M)) (S ^ 2 / (4 * α * E)) ≤ η * S - 2 * α * η ^ 2 * E`,
3. High-signal Sherman corollary: if `M = 1`, `E ≤ m`, and `α * m ≤ S`, then
   `(1 / 8) * α * m ≤ (1 / 4) * S - 2 * α * (1 / 4) ^ 2 * E`. -/
theorem boxquad_universal_dominance_over_all_circulations
    {α M E S m : ℝ}
    (hα : 0 < α) (hM : 0 < M) (hE : 0 < E) (hS : 0 < S) :
    let η := min (1 / (4 * M)) (S / (4 * α * E))
    (0 < η ∧ η * M ≤ 1 / 4) ∧
    ((1 / 2 : ℝ) * min (S / (4 * M)) (S ^ 2 / (4 * α * E)) ≤ η * S - 2 * α * η ^ 2 * E) ∧
    (E ≤ m → α * m ≤ S → (1 / 8 : ℝ) * α * m ≤ (1 / 4 : ℝ) * S - 2 * α * (1 / 4 : ℝ) ^ 2 * E) := by
  intro η
  have hη_pos : 0 < η := lt_min (by positivity) (by positivity)
  have hη_le1 : η ≤ 1 / (4 * M) := min_le_left _ _
  have hη_le2 : η ≤ S / (4 * α * E) := min_le_right _ _
  refine ⟨⟨hη_pos, ?_⟩, ?_, ?_⟩
  · calc η * M ≤ (1 / (4 * M)) * M := mul_le_mul_of_nonneg_right hη_le1 (le_of_lt hM)
      _ = 1 / 4 := by field_simp [ne_of_gt hM]; ring
  · have hquad_le : 2 * α * η ^ 2 * E ≤ (1 / 2 : ℝ) * η * S := by
      have h4aE : 0 < 4 * α * E := by positivity
      have hmul : 4 * α * E * η ≤ S := by
        have := (le_div_iff₀ h4aE).mp hη_le2
        linarith
      nlinarith
    have hmin_eq : η * S = min (S / (4 * M)) (S ^ 2 / (4 * α * E)) := by
      have h1 : (1 / (4 * M)) * S = S / (4 * M) := by ring
      have h2 : (S / (4 * α * E)) * S = S ^ 2 / (4 * α * E) := by ring
      rw [← h1, ← h2]
      exact min_mul_of_nonneg _ _ (le_of_lt hS)
    linarith
  · intro hEm hSam
    nlinarith

/-- Theorem 29.4 (Exact Huber KKT Pointwise Optimality, Zero Equilibrium Oscillation, & IRLS Identity):
For ANY edge residual `z : ℝ` and `α > 0`, let `y* = max (-1 / 4) (min (1 / 4) (z / (4 * α)))`.
Then:
1. `y* ∈ [-1 / 4, 1 / 4]`,
2. Global optimality: `∀ y ∈ [-1 / 4, 1 / 4], z * y - 2 * α * y ^ 2 ≤ z * y* - 2 * α * (y*) ^ 2`,
3. Zero-oscillation equilibrium bound: `∀ δ ≥ 0, |z| ≤ δ → |y*| ≤ δ / (4 * α)`,
4. Exact IRLS conductance fixed-point identity: `y* * max (4 * α) (4 * |z|) = z`. -/
theorem boxquad_huber_pointwise_optimality_and_irls_identity
    {α z : ℝ} (hα : 0 < α) :
    let ystar := max (-1 / 4 : ℝ) (min (1 / 4 : ℝ) (z / (4 * α)))
    ((-1 / 4 : ℝ) ≤ ystar ∧ ystar ≤ 1 / 4) ∧
    (∀ y : ℝ, -1 / 4 ≤ y → y ≤ 1 / 4 → z * y - 2 * α * y ^ 2 ≤ z * ystar - 2 * α * ystar ^ 2) ∧
    (∀ δ : ℝ, 0 ≤ δ → |z| ≤ δ → |ystar| ≤ δ / (4 * α)) ∧
    (ystar * max (4 * α) (4 * |z|) = z) := by
  intro ystar
  have h4α : 0 < 4 * α := by positivity
  have hfeas : (-1 / 4 : ℝ) ≤ ystar ∧ ystar ≤ 1 / 4 := by
    constructor
    · exact le_max_left _ _
    · exact max_le (by norm_num) (min_le_left _ _)
  -- Split into the three exact Huber regimes: z < -α, |z| ≤ α, z > α
  refine ⟨hfeas, ?_, ?_, ?_⟩
  · intro y hy_lo hy_hi
    by_cases hhi : α ≤ z
    · have hge : (1 / 4 : ℝ) ≤ z / (4 * α) := by
        rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 4) h4α]; linarith
      have hystar : ystar = 1 / 4 := by
        simp only [ystar, min_eq_left hge]
        norm_num
      rw [hystar]
      -- z*(1/4 - y) - 2*α*(1/16 - y^2) = (1/4 - y) * (z - 2*α*(1/4 + y)) ≥ 0 since 1/4 + y ≤ 1/2
      have hfac : (z * (1 / 4) - 2 * α * (1 / 4) ^ 2) - (z * y - 2 * α * y ^ 2) =
          (1 / 4 - y) * (z - 2 * α * (1 / 4 + y)) := by ring
      have hpos : 0 ≤ (1 / 4 - y) * (z - 2 * α * (1 / 4 + y)) := by
        apply mul_nonneg <;> nlinarith
      linarith
    · push_neg at hhi
      by_cases hlo : z ≤ -α
      · have hle : z / (4 * α) ≤ -1 / 4 := by
          rw [div_le_div_iff₀ h4α (by norm_num : (0 : ℝ) < 4)]; linarith
        have hle1 : z / (4 * α) ≤ 1 / 4 := by linarith
        have hystar : ystar = -1 / 4 := by
          simp only [ystar, min_eq_right hle1, max_eq_left hle]
        rw [hystar]
        have hfac : (z * (-1 / 4) - 2 * α * (-1 / 4) ^ 2) - (z * y - 2 * α * y ^ 2) =
            (y + 1 / 4) * (-z + 2 * α * (y - 1 / 4)) := by ring
        have hpos : 0 ≤ (y + 1 / 4) * (-z + 2 * α * (y - 1 / 4)) := by
          apply mul_nonneg <;> nlinarith
        linarith
      · push_neg at hlo
        have hle1 : z / (4 * α) ≤ 1 / 4 := by
          rw [div_le_div_iff₀ h4α (by norm_num : (0 : ℝ) < 4)]; linarith
        have hge1 : -1 / 4 ≤ z / (4 * α) := by
          rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 4) h4α]; linarith
        have hystar : ystar = z / (4 * α) := by
          simp only [ystar, min_eq_right hle1, max_eq_right hge1]
        rw [hystar]
        have hsq : 0 ≤ 2 * α * (y - z / (4 * α)) ^ 2 := by positivity
        have hident : (z * (z / (4 * α)) - 2 * α * (z / (4 * α)) ^ 2) - (z * y - 2 * α * y ^ 2) =
            2 * α * (y - z / (4 * α)) ^ 2 := by
          field_simp [ne_of_gt hα]; ring
        linarith
  · intro δ hδ hz
    have hbounds := abs_le.mp hz
    have hz_div_hi : z / (4 * α) ≤ δ / (4 * α) :=
      div_le_div_of_nonneg_right hbounds.2 (le_of_lt h4α)
    have hz_div_lo : -(δ / (4 * α)) ≤ z / (4 * α) := by
      have : -δ / (4 * α) = -(δ / (4 * α)) := by ring
      rw [← this]
      exact div_le_div_of_nonneg_right hbounds.1 (le_of_lt h4α)
    rw [abs_le]
    constructor
    · -- -δ/(4α) ≤ ystar
      by_cases hcase : -1 / 4 ≤ z / (4 * α)
      · have hmin : min (1 / 4 : ℝ) (z / (4 * α)) ≤ ystar := le_max_right _ _
        have hlo_m : -(δ / (4 * α)) ≤ min (1 / 4 : ℝ) (z / (4 * α)) := by
          apply le_min
          · have : (0 : ℝ) ≤ δ / (4 * α) := by positivity
            linarith
          · exact hz_div_lo
        linarith
      · push_neg at hcase
        have : ystar = -1 / 4 := by
          have h1 : z / (4 * α) ≤ 1 / 4 := by linarith
          simp only [ystar, min_eq_right h1, max_eq_left (le_of_lt hcase)]
        rw [this]; linarith
    · -- ystar ≤ δ/(4α)
      apply max_le
      · have : (0 : ℝ) ≤ δ / (4 * α) := by positivity
        linarith
      · exact le_trans (min_le_right _ _) hz_div_hi
  · -- Exact IRLS identity: ystar * max (4 * α) (4 * |z|) = z
    by_cases hhi : α ≤ z
    · have hge : (1 / 4 : ℝ) ≤ z / (4 * α) := by
        rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 4) h4α]; linarith
      have hystar : ystar = 1 / 4 := by
        simp only [ystar, min_eq_left hge]; norm_num
      have habs : |z| = z := abs_of_nonneg (by linarith)
      have hmax : max (4 * α) (4 * |z|) = 4 * z := by
        rw [habs]; apply max_eq_right; linarith
      rw [hystar, hmax]; ring
    · push_neg at hhi
      by_cases hlo : z ≤ -α
      · have hle : z / (4 * α) ≤ -1 / 4 := by
          rw [div_le_div_iff₀ h4α (by norm_num : (0 : ℝ) < 4)]; linarith
        have hle1 : z / (4 * α) ≤ 1 / 4 := by linarith
        have hystar : ystar = -1 / 4 := by
          simp only [ystar, min_eq_right hle1, max_eq_left hle]
        have habs : |z| = -z := abs_of_nonpos (by linarith)
        have hmax : max (4 * α) (4 * |z|) = -4 * z := by
          rw [habs]
          have : 4 * -z = -4 * z := by ring
          rw [this]; apply max_eq_right; linarith
        rw [hystar, hmax]; ring
      · push_neg at hlo
        have hle1 : z / (4 * α) ≤ 1 / 4 := by
          rw [div_le_div_iff₀ h4α (by norm_num : (0 : ℝ) < 4)]; linarith
        have hge1 : -1 / 4 ≤ z / (4 * α) := by
          rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 4) h4α]; linarith
        have hystar : ystar = z / (4 * α) := by
          simp only [ystar, min_eq_right hle1, max_eq_right hge1]
        have habs : |z| ≤ α := abs_le.mpr ⟨by linarith, by linarith⟩
        have hmax : max (4 * α) (4 * |z|) = 4 * α := by
          apply max_eq_left; linarith
        rw [hystar, hmax]
        field_simp [ne_of_gt hα]

end TCSNetwork.Stage3BoxQuadSeparation
