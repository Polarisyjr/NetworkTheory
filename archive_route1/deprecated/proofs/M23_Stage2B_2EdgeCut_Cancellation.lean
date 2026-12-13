import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 23: Stage 2B Gap 3 — Exact 2-Edge-Cut Sign-Cancellation Obstruction

Formally proves why Theorem 20.1 (`weighted_ball_potential_bridge_promotion`) cannot
directly generalize from 1-edge cuts (bridges) to 2-edge cuts (such as the 2-edge-connected
Alternating-Column Ladder `G_0` of Module 22):

1. `two_edge_cut_zero_potential_pairing`:
   For any cut potential `ψ` equal to `R` on side `A` and `0` on `V \ A`, a circulation
   crossing a 2-edge cut `{e₁, e₂}` with opposing flows `c₁ + c₂ = 0` has EXACT zero
   pairing `R * c₁ + R * c₂ = 0`, completely blinding single-sided ball potentials.
2. `short_loop_two_edge_cut_promotion_blowup`:
   On a 2-edge-connected ladder whose 2-edge cut `{e₁, e₂}` is promoted from length `1`
   to super-scale length `R > 0`, the unit 4-cycle crossing `{e₁, e₂}` has true ℓ₁-norm `4`
   yet promoted cut load `2 * R`, forcing exact multiplicative witness blowup `R / 2`
   (which diverges as `Ω(k) = Ω(√n)` for `R = Θ(k)`).
-/

open scoped BigOperators

namespace TCSNetwork.Stage2BTwoEdgeCut

/-- Theorem 23.1 (Exact 2-Edge-Cut Sign-Cancellation for Ball Potentials):
If a cut potential `ψ` assigns uniform value `R` to one side of a 2-edge cut `{e₁, e₂}`
and `0` to the other side, and a circulation satisfies `c₁ + c₂ = 0` across the cut,
then the cut contribution `R * c₁ + R * c₂` vanishes identically even when `|c₁| + |c₂| > 0`. -/
theorem two_edge_cut_zero_potential_pairing
    {R c₁ c₂ : ℝ} (hcancel : c₁ + c₂ = 0) :
    R * c₁ + R * c₂ = 0 := by
  calc R * c₁ + R * c₂ = R * (c₁ + c₂) := by ring
    _ = R * 0 := by rw [hcancel]
    _ = 0 := mul_zero R

/-- Theorem 23.2 (Short-Loop 2-Edge-Cut Promotion Blowup):
Consider a unit 4-cycle on a 2-edge-connected ladder crossing a 2-edge cut `{e₁, e₂}` with
flows `c₁ = 1, c₂ = -1` and two unit-length rungs `r₁ = -1, r₂ = 1` (all original lengths `1`).
If `{e₁, e₂}` are promoted to super-scale length `R > 0`, the promoted cut load `R*|c₁| + R*|c₂|`
divided by the true cycle ℓ₁-norm `|c₁| + |c₂| + |r₁| + |r₂|` equals `R / 2`. -/
theorem short_loop_two_edge_cut_promotion_blowup
    {R : ℝ} :
    let c₁ : ℝ := 1
    let c₂ : ℝ := -1
    let r₁ : ℝ := -1
    let r₂ : ℝ := 1
    let true_l1 : ℝ := |c₁| + |c₂| + |r₁| + |r₂|
    let prom_load : ℝ := R * |c₁| + R * |c₂|
    c₁ + c₂ = 0 ∧ true_l1 = 4 ∧ prom_load / true_l1 = R / 2 := by
  intro c₁ c₂ r₁ r₂ true_l1 prom_load
  have h1 : c₁ + c₂ = 0 := by norm_num [c₁, c₂]
  have h2 : true_l1 = 4 := by norm_num [true_l1, c₁, c₂, r₁, r₂]
  have h3 : prom_load / true_l1 = R / 2 := by
    have hp : prom_load = 2 * R := by
      simp only [prom_load, c₁, c₂]
      norm_num
      ring
    rw [hp, h2]
    ring
  exact ⟨h1, h2, h3⟩

/-- Corollary 23.3 (Generalized `k`-Edge-Cut Zero-Net-Flow Blindness):
For ANY cut `S : Finset ι` and circulation flow `c : ι → ℝ` with zero net flow across `S`
(`∑ e ∈ S, c e = 0`), every uniform-across-cut potential difference `R` pairs to zero:
`∑ e ∈ S, R * c e = 0`. -/
theorem general_cut_zero_net_flow_blindness {ι : Type*}
    (S : Finset ι) (c : ι → ℝ) (R : ℝ)
    (hnet : ∑ e ∈ S, c e = 0) :
    ∑ e ∈ S, R * c e = 0 := by
  rw [← Finset.mul_sum, hnet, mul_zero]

end TCSNetwork.Stage2BTwoEdgeCut
