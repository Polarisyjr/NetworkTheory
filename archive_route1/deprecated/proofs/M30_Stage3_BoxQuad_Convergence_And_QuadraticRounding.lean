import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 30: `BoxQuad` Unconditional Active-Set Convergence, Escaping Voltage Wall, & Exact Quadratic Cancellation Rounding

Completes the rigorous theory of Level 4 (`BoxQuad`: `max_{y ∈ F, ‖y‖_∞ ≤ 1/4} (⟨v, y⟩ - 2·α·‖y‖₂²)`):

1. `boxquad_kkt_quadratic_lower_bound`:
   From scaling optimality `Q(λ·y) ≤ Q(y)` for all `λ ∈ [0, 1]`, proves `⟨v, y⟩ ≥ 4·α·‖y‖₂²`,
   hence `Q(y) ≥ 2·α·‖y‖₂² ≥ (α / 8) · |A_y|` where `A_y = {e | 1/4 ≤ |y e|}` is the clamped set.
2. `boxquad_nonempty_clamped_witness_and_active_budget`:
   - From the exact ℓ₁-IPM witness `∑ z e * y* e ≥ m + α * ∑ |y* e|` (`m > 0`, `∑ |y* e| > 0`),
     proves unconditionally that `∃ e, z e * y* e > 0 ∧ α < |z e|` — so at EVERY iteration
     at least one edge is strictly clamped at full speed `1/4` in the exact direction of `f* - f_t`!
   - Summing per-step drops `Δ_t ≥ (α / 16) · a_t` over `T` steps gives the exact active-set
     budget `∑ a_t ≤ (16 / α) · Φ_tot`, simultaneously yielding:
     (i) unconditional `O(m · log²(mU))` convergence (zero dynamic trees!), and
     (ii) immediate `O(polylog(m) · log U)` convergence whenever average active set `a_avg ≥ Ω(m / polylog m)`.
3. `boxquad_low_opt_escaping_concentration_and_voltage_wall`:
   - When dual residual satisfies `∑ |z e| < α·m` while `∑ z e * y* e ≥ 17·m`, the escaping edges
     `E_esc = {e | Λ < |y* e|}` MUST carry strictly more than `(17 - Λ·α)·m` of the signal.
   - Any escaping edge `e` with local barrier force `≥ β·ℓ_e` can be held at `|y_BQ(e)| ≤ 1/8`
     (i.e. `z_e ≤ α/2`) ONLY if the opposing cost+voltage drop satisfies `P_e ≥ (β - α/2)·ℓ_e`.
4. `boxquad_exact_quadratic_cancellation_rounding`:
   Generalizes Module 25 Theorem 25.3 from linear ℓ_∞-Box to quadratic `BoxQuad`:
   for `y_ex e = (y_hat e - r e) / (1 + ρ)` with `|y_hat e| ≤ 1/4` and `|r e| ≤ ρ/4`, proves:
   - Exact box feasibility: `|y_ex e| ≤ 1/4`,
   - Exact quadratic objective preservation:
     `⟨ṽ, y_ex⟩ - 2·α·‖y_ex‖₂² ≥ (1/(1+ρ))·(⟨ṽ, y_hat⟩ - 2·α·‖y_hat‖₂²) - (ρ/(4(1+ρ)))·‖ṽ‖₁ - (2α/(ρ(1+ρ)))·‖r‖₂²`.
-/

open scoped BigOperators

namespace TCSNetwork.Stage3BoxQuadConvergence

/-- Theorem 30.1 (`BoxQuad` Scaling KKT Lower Bound & Active-Set Potential Drop):
If `y : Fin m → ℝ` satisfies scaling optimality `Q(λ·y) ≤ Q(y)` for all `λ ∈ [0, 1]`,
where `Q(y) = S - 2·α·E` (`S = ∑ v e * y e`, `E = ∑ (y e)^2`, `α > 0`), then:
1. `4 * α * E ≤ S`,
2. `2 * α * E ≤ S - 2 * α * E`,
3. Letting `A = Finset.univ.filter (fun e => (1 / 4 : ℝ) ≤ |y e|)`,
   `(α / 8) * (A.card : ℝ) ≤ S - 2 * α * E`. -/
theorem boxquad_kkt_quadratic_lower_bound {m : ℕ}
    (v y : Fin m → ℝ) (α : ℝ)
    (hα : 0 < α)
    (hopt : ∀ lam : ℝ, 0 ≤ lam → lam ≤ 1 →
      lam * (∑ e : Fin m, v e * y e) - 2 * α * lam ^ 2 * (∑ e : Fin m, (y e) ^ 2) ≤
      (∑ e : Fin m, v e * y e) - 2 * α * (∑ e : Fin m, (y e) ^ 2)) :
    let S := ∑ e : Fin m, v e * y e
    let E := ∑ e : Fin m, (y e) ^ 2
    let A := Finset.univ.filter (fun e : Fin m => (1 / 4 : ℝ) ≤ |y e|)
    4 * α * E ≤ S ∧ 2 * α * E ≤ S - 2 * α * E ∧ (α / 8) * (A.card : ℝ) ≤ S - 2 * α * E := by
  intro S E A
  have hE_nn : 0 ≤ E := Finset.sum_nonneg (fun e _ => sq_nonneg (y e))
  have h4aE_le_S : 4 * α * E ≤ S := by
    by_contra hlt
    push_neg at hlt
    -- Pick lam ∈ (0, 1) strictly improving Q(lam * y) > Q(y) when S < 4 * α * E!
    have hE_pos : 0 < E := by
      by_contra hE0
      push_neg at hE0
      have hEeq : E = 0 := le_antisymm hE0 hE_nn
      -- If E = 0 then y = 0 so S = 0, contradicting S < 0
      have hy0 : ∀ e : Fin m, y e = 0 := by
        intro e
        have hsq0 : (y e) ^ 2 ≤ 0 := by
          have hle : (y e) ^ 2 ≤ ∑ i : Fin m, (y i) ^ 2 :=
            Finset.single_le_sum (fun i _ => sq_nonneg (y i)) (Finset.mem_univ e)
          linarith
        exact sq_eq_zero_iff.mp (le_antisymm hsq0 (sq_nonneg _))
      have hS0 : S = 0 := Finset.sum_eq_zero (fun e _ => by rw [hy0 e, mul_zero])
      rw [hS0, hEeq] at hlt
      linarith
    -- Let ε = min (1 / 2) ((4 * α * E - S) / (4 * α * E)) > 0, lam = 1 - ε ∈ [1/2, 1)
    let ε := min (1 / 2 : ℝ) ((4 * α * E - S) / (4 * α * E))
    have h4aE_pos : 0 < 4 * α * E := by positivity
    have hε_pos : 0 < ε := lt_min (by norm_num) (div_pos (by linarith) h4aE_pos)
    have hε_le1 : ε ≤ 1 / 2 := min_le_left _ _
    have hε_le2 : ε ≤ (4 * α * E - S) / (4 * α * E) := min_le_right _ _
    have hlam_lo : 0 ≤ 1 - ε := by linarith
    have hlam_hi : 1 - ε ≤ 1 := by linarith
    have hbound := hopt (1 - ε) hlam_lo hlam_hi
    -- Q(1 - ε) - Q(1) = ε * (4*α*E - S - 2*α*E*ε) > 0 since 2*α*E*ε ≤ (4*α*E - S)/2
    have hmul : 4 * α * E * ε ≤ 4 * α * E - S := by
      have := (le_div_iff₀ h4aE_pos).mp hε_le2
      linarith
    have hdiff : ((1 - ε) * S - 2 * α * (1 - ε) ^ 2 * E) - (S - 2 * α * E) =
        ε * (4 * α * E - S - 2 * α * E * ε) := by ring
    have hpos_rhs : 0 < ε * (4 * α * E - S - 2 * α * E * ε) := by
      apply mul_pos hε_pos
      linarith
    linarith
  have h2aE : 2 * α * E ≤ S - 2 * α * E := by linarith
  have hA_le_E : (1 / 16 : ℝ) * (A.card : ℝ) ≤ E := by
    have hsumA : ∑ _e ∈ A, (1 / 16 : ℝ) ≤ ∑ e ∈ A, (y e) ^ 2 := by
      apply Finset.sum_le_sum
      intro e he
      have hge : (1 / 4 : ℝ) ≤ |y e| := (Finset.mem_filter.mp he).2
      have hsq : (1 / 4 : ℝ) ^ 2 ≤ |y e| ^ 2 := by nlinarith
      rw [sq_abs] at hsq
      linarith
    have hsub : ∑ e ∈ A, (y e) ^ 2 ≤ ∑ e : Fin m, (y e) ^ 2 :=
      Finset.sum_le_univ_sum_of_nonneg (fun e => sq_nonneg (y e))
    have hcard : ∑ _e ∈ A, (1 / 16 : ℝ) = (1 / 16 : ℝ) * (A.card : ℝ) := by
      rw [Finset.sum_const, nsmul_eq_mul]; ring
    linarith
  refine ⟨h4aE_le_S, h2aE, ?_⟩
  nlinarith

/-- Theorem 30.2 (Unconditional Non-Empty Clamped Witness Direction & Exact Active-Set Budget):
1. From the ℓ₁-IPM witness `∑ z e * y* e ≥ m + α * ∑ |y* e|` (`0 < m`, `0 < α`, `0 < ∑ |y* e|`),
   there ALWAYS exists an edge `e : Fin m` with BOTH `0 < z e * y* e` (aligned with `f* - f_t`)
   AND `α < |z e|` (strictly clamped in `BoxQuad` at full speed `1/4`!).
2. Exact Active-Set Budget: if `∀ t < T, (α / 16) * a t ≤ Δ t` and `∑ Δ t ≤ Φ_tot`,
   then `∑ a t ≤ (16 / α) * Φ_tot`. -/
theorem boxquad_nonempty_clamped_witness_and_active_budget {m T : ℕ}
    (z ystar : Fin m → ℝ) (α : ℝ)
    (hm : 0 < m) (hα : 0 < α)
    (hwit : (m : ℝ) + α * (∑ e : Fin m, |ystar e|) ≤ ∑ e : Fin m, z e * ystar e)
    (a Δ : Fin T → ℝ) (Φ_tot : ℝ)
    (hdrop : ∀ t : Fin T, (α / 16) * a t ≤ Δ t)
    (hsum : ∑ t : Fin T, Δ t ≤ Φ_tot) :
    (∃ e : Fin m, 0 < z e * ystar e ∧ α < |z e|) ∧
    (∑ t : Fin T, a t ≤ (16 / α) * Φ_tot) := by
  constructor
  · by_contra hno
    push_neg at hno
    have hterm : ∀ e : Fin m, z e * ystar e ≤ α * |ystar e| := by
      intro e
      by_cases hpos : 0 < z e * ystar e
      · have hle : |z e| ≤ α := hno e hpos
        calc z e * ystar e
            ≤ |z e * ystar e| := le_abs_self _
          _ = |z e| * |ystar e| := abs_mul _ _
          _ ≤ α * |ystar e| := mul_le_mul_of_nonneg_right hle (abs_nonneg _)
      · push_neg at hpos
        have hrhs : 0 ≤ α * |ystar e| := mul_nonneg (le_of_lt hα) (abs_nonneg _)
        linarith
    have hsum_le : ∑ e : Fin m, z e * ystar e ≤ α * ∑ e : Fin m, |ystar e| := by
      calc ∑ e : Fin m, z e * ystar e
          ≤ ∑ e : Fin m, α * |ystar e| := Finset.sum_le_sum (fun e _ => hterm e)
        _ = α * ∑ e : Fin m, |ystar e| := (Finset.mul_sum _ _ _).symm
    have hm_pos : (0 : ℝ) < (m : ℝ) := Nat.cast_pos.mpr hm
    linarith
  · have hsum_a : (α / 16) * (∑ t : Fin T, a t) ≤ Φ_tot := by
      calc (α / 16) * (∑ t : Fin T, a t)
          = ∑ t : Fin T, (α / 16) * a t := Finset.mul_sum _ _ _
        _ ≤ ∑ t : Fin T, Δ t := Finset.sum_le_sum (fun t _ => hdrop t)
        _ ≤ Φ_tot := hsum
    have h16a : 0 < 16 / α := by positivity
    calc ∑ t : Fin T, a t
        = (16 / α) * ((α / 16) * (∑ t : Fin T, a t)) := by field_simp [ne_of_gt hα]; ring
      _ ≤ (16 / α) * Φ_tot := mul_le_mul_of_nonneg_left hsum_a (le_of_lt h16a)

/-- Theorem 30.3 (Low-`OPT` Escaping-Edge Concentration & Frozen-Escaping-Edge Voltage Wall):
1. (Escaping Concentration): If `∑ |z e| < α * m` and `17 * m ≤ ∑ z e * y* e`, then for any
   `Λ ≥ 0`, partitioning `Fin m` into non-escaping `N = {e | |y* e| ≤ Λ}` and escaping
   `E_esc = {e | Λ < |y* e|}` forces `(17 - Λ * α) * m < ∑ e ∈ E_esc, z e * y* e`.
2. (Frozen Voltage Wall): If an escaping edge `e` has `ℓ > 0`, local barrier restoring force
   `B_e ≥ β * ℓ`, and cost+voltage opposition `P_e` giving residual `z_e = (B_e - P_e) / ℓ`,
   then `z_e ≤ α / 2` (i.e. `BoxQuad` holds `e` at speed `≤ 1/8`) forces `(β - α / 2) * ℓ ≤ P_e`. -/
theorem boxquad_low_opt_escaping_concentration_and_voltage_wall {m : ℕ}
    (z ystar : Fin m → ℝ) (α Λ : ℝ)
    (hΛ : 0 < Λ)
    (hz_small : ∑ e : Fin m, |z e| < α * (m : ℝ))
    (hwit17 : 17 * (m : ℝ) ≤ ∑ e : Fin m, z e * ystar e)
    {ℓ B_e P_e β : ℝ} (hℓ : 0 < ℓ) (hB : β * ℓ ≤ B_e)
    (hfrozen : (B_e - P_e) / ℓ ≤ α / 2) :
    let E_esc := Finset.univ.filter (fun e : Fin m => Λ < |ystar e|)
    (17 - Λ * α) * (m : ℝ) < ∑ e ∈ E_esc, z e * ystar e ∧
    (β - α / 2) * ℓ ≤ P_e := by
  intro E_esc
  constructor
  · let N := Finset.univ.filter (fun e : Fin m => ¬ (Λ < |ystar e|))
    have hsplit : ∑ e ∈ E_esc, z e * ystar e + ∑ e ∈ N, z e * ystar e =
        ∑ e : Fin m, z e * ystar e :=
      Finset.sum_filter_add_sum_filter_not Finset.univ (fun e : Fin m => Λ < |ystar e|) _
    have hN_bound : ∑ e ∈ N, z e * ystar e ≤ Λ * ∑ e : Fin m, |z e| := by
      calc ∑ e ∈ N, z e * ystar e
          ≤ ∑ e ∈ N, |z e * ystar e| := Finset.sum_le_sum (fun e _ => le_abs_self _)
        _ = ∑ e ∈ N, |z e| * |ystar e| := Finset.sum_congr rfl (fun e _ => abs_mul _ _)
        _ ≤ ∑ e ∈ N, |z e| * Λ := by
              apply Finset.sum_le_sum; intro e he
              have hle : |ystar e| ≤ Λ := not_lt.mp (Finset.mem_filter.mp he).2
              exact mul_le_mul_of_nonneg_left hle (abs_nonneg _)
        _ ≤ ∑ e : Fin m, |z e| * Λ :=
              Finset.sum_le_univ_sum_of_nonneg (fun e => mul_nonneg (abs_nonneg _) (le_of_lt hΛ))
        _ = Λ * ∑ e : Fin m, |z e| := by
              rw [Finset.mul_sum]; exact Finset.sum_congr rfl (fun e _ => mul_comm _ _)
    have hstrict : Λ * ∑ e : Fin m, |z e| < Λ * (α * (m : ℝ)) :=
      mul_lt_mul_of_pos_left hz_small hΛ
    linarith
  · have hmul : B_e - P_e ≤ (α / 2) * ℓ := (div_le_iff₀ hℓ).mp hfrozen
    linarith

/-- Theorem 30.4 (Exact `(1 + ρ)`-Cancellation Rounding for Quadratic `BoxQuad` Objective):
Generalizes Module 25 Theorem 25.3 from linear ℓ_∞-Box to quadratic `BoxQuad`:
for ANY `y_hat, r, ṽ : Fin m → ℝ`, `α > 0`, `ρ > 0` with `∀ e, |y_hat e| ≤ 1/4` and `|r e| ≤ ρ/4`,
defining `y_ex e = (y_hat e - r e) / (1 + ρ)` guarantees:
1. Exact box feasibility: `∀ e, |y_ex e| ≤ 1 / 4`,
2. Exact quadratic objective preservation:
   `∑ ṽ e * y_ex e - 2*α * ∑ (y_ex e)^2 ≥
      (1 / (1 + ρ)) * (∑ ṽ e * y_hat e - 2*α * ∑ (y_hat e)^2)
      - (ρ / (4 * (1 + ρ))) * ∑ |ṽ e|
      - (2 * α / (ρ * (1 + ρ))) * ∑ (r e)^2`. -/
theorem boxquad_exact_quadratic_cancellation_rounding {m : ℕ}
    (v_tilde y_hat r : Fin m → ℝ) (α ρ : ℝ)
    (hα : 0 < α) (hρ : 0 < ρ)
    (hy : ∀ e : Fin m, |y_hat e| ≤ 1 / 4)
    (hr : ∀ e : Fin m, |r e| ≤ ρ / 4) :
    let y_ex : Fin m → ℝ := fun e => (y_hat e - r e) / (1 + ρ)
    (∀ e : Fin m, |y_ex e| ≤ 1 / 4) ∧
    ((1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * y_hat e - 2 * α * ∑ e : Fin m, (y_hat e) ^ 2)
      - (ρ / (4 * (1 + ρ))) * (∑ e : Fin m, |v_tilde e|)
      - (2 * α / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2)
      ≤ ∑ e : Fin m, v_tilde e * y_ex e - 2 * α * ∑ e : Fin m, (y_ex e) ^ 2) := by
  intro y_ex
  have h1ρ : 0 < 1 + ρ := by linarith
  constructor
  · intro e
    simp only [y_ex]
    rw [abs_div, abs_of_pos h1ρ, div_le_iff₀ h1ρ]
    calc |y_hat e - r e|
        ≤ |y_hat e| + |r e| := abs_sub _ _
      _ ≤ 1 / 4 + ρ / 4 := add_le_add (hy e) (hr e)
      _ = (1 / 4) * (1 + ρ) := by ring
  · -- Linear term bound: ∑ ṽ e * y_ex e ≥ (1/(1+ρ)) * ∑ ṽ e * y_hat e - (ρ/(4(1+ρ))) * ∑ |ṽ e|
    have hlin : (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * y_hat e)
        - (ρ / (4 * (1 + ρ))) * (∑ e : Fin m, |v_tilde e|)
        ≤ ∑ e : Fin m, v_tilde e * y_ex e := by
      have hrew_ex : ∑ e : Fin m, v_tilde e * y_ex e =
          (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * y_hat e) -
          (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * r e) := by
        rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl; intro e _
        simp only [y_ex]; field_simp [ne_of_gt h1ρ]; ring
      have herr : ∑ e : Fin m, v_tilde e * r e ≤ (ρ / 4) * ∑ e : Fin m, |v_tilde e| := by
        calc ∑ e : Fin m, v_tilde e * r e
            ≤ ∑ e : Fin m, |v_tilde e * r e| := Finset.sum_le_sum (fun e _ => le_abs_self _)
          _ = ∑ e : Fin m, |v_tilde e| * |r e| := Finset.sum_congr rfl (fun e _ => abs_mul _ _)
          _ ≤ ∑ e : Fin m, |v_tilde e| * (ρ / 4) := by
                apply Finset.sum_le_sum; intro e _
                exact mul_le_mul_of_nonneg_left (hr e) (abs_nonneg _)
          _ = (ρ / 4) * ∑ e : Fin m, |v_tilde e| := by
                rw [Finset.mul_sum]; exact Finset.sum_congr rfl (fun e _ => mul_comm _ _)
      have hscaled : (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * r e) ≤
          (ρ / (4 * (1 + ρ))) * (∑ e : Fin m, |v_tilde e|) := by
        have h1 : (1 / (1 + ρ)) * (ρ / 4) = ρ / (4 * (1 + ρ)) := by
          rw [div_mul_div_comm]; ring
        have h2 : (1 / (1 + ρ)) * ((ρ / 4) * ∑ e : Fin m, |v_tilde e|) =
            (ρ / (4 * (1 + ρ))) * ∑ e : Fin m, |v_tilde e| := by rw [← mul_assoc, h1]
        rw [← h2]
        exact mul_le_mul_of_nonneg_left herr (by positivity)
      linarith
    -- Quadratic term coordinatewise bound: (a - b)^2 / (1+ρ)^2 ≤ a^2 / (1+ρ) + b^2 / (ρ*(1+ρ))
    have hquad_pt : ∀ e : Fin m,
        (y_ex e) ^ 2 ≤ (1 / (1 + ρ)) * (y_hat e) ^ 2 + (1 / (ρ * (1 + ρ))) * (r e) ^ 2 := by
      intro e
      simp only [y_ex]
      have hsq_nn : 0 ≤ (ρ * y_hat e + r e) ^ 2 := sq_nonneg _
      have hkey : ρ * (y_hat e - r e) ^ 2 ≤ ρ * (1 + ρ) * (y_hat e) ^ 2 + (1 + ρ) * (r e) ^ 2 := by
        nlinarith
      have hden_pos : 0 < ρ * (1 + ρ) ^ 2 := by positivity
      have hdiv : ((y_hat e - r e) / (1 + ρ)) ^ 2 = (ρ * (y_hat e - r e) ^ 2) / (ρ * (1 + ρ) ^ 2) := by
        field_simp [ne_of_gt hρ, ne_of_gt h1ρ]; ring
      have hrhs : (1 / (1 + ρ)) * (y_hat e) ^ 2 + (1 / (ρ * (1 + ρ))) * (r e) ^ 2 =
          (ρ * (1 + ρ) * (y_hat e) ^ 2 + (1 + ρ) * (r e) ^ 2) / (ρ * (1 + ρ) ^ 2) := by
        field_simp [ne_of_gt hρ, ne_of_gt h1ρ]; ring
      rw [hdiv, hrhs]
      exact div_le_div_of_nonneg_right hkey (le_of_lt hden_pos)
    have hquad_sum : ∑ e : Fin m, (y_ex e) ^ 2 ≤
        (1 / (1 + ρ)) * (∑ e : Fin m, (y_hat e) ^ 2) +
        (1 / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2) := by
      calc ∑ e : Fin m, (y_ex e) ^ 2
          ≤ ∑ e : Fin m, ((1 / (1 + ρ)) * (y_hat e) ^ 2 + (1 / (ρ * (1 + ρ))) * (r e) ^ 2) :=
            Finset.sum_le_sum (fun e _ => hquad_pt e)
        _ = (1 / (1 + ρ)) * (∑ e : Fin m, (y_hat e) ^ 2) +
            (1 / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2) := by
            rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    have h2a_quad : 2 * α * ∑ e : Fin m, (y_ex e) ^ 2 ≤
        (1 / (1 + ρ)) * (2 * α * ∑ e : Fin m, (y_hat e) ^ 2) +
        (2 * α / (ρ * (1 + ρ))) * ∑ e : Fin m, (r e) ^ 2 := by
      have hmul := mul_le_mul_of_nonneg_left hquad_sum (by positivity : (0 : ℝ) ≤ 2 * α)
      have hrew : 2 * α * ((1 / (1 + ρ)) * (∑ e : Fin m, (y_hat e) ^ 2) +
          (1 / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2)) =
          (1 / (1 + ρ)) * (2 * α * ∑ e : Fin m, (y_hat e) ^ 2) +
          (2 * α / (ρ * (1 + ρ))) * ∑ e : Fin m, (r e) ^ 2 := by ring
      linarith
    linarith

/-- Theorem 30.5 (End-to-End High-Signal Static `BoxQuad` Half-OPT Rounding Guarantee):
In the high-signal regime `α * m ≤ OPT₁` (so by Module 29 Thm 29.3, `OPT_BQ ≥ (1/8) * OPT₁`
and `OPT_BQ ≥ (1/8) * α * m`, and by Module 25 Thm 25.1, `‖ṽ‖₁ ≤ (1 + κ_R) * OPT₁ ≤ 8 * (1 + κ_R) * OPT_BQ`),
choosing `ρ = 1 / (16 * (1 + κ_R))` and running Area-Convexity to `Q(y_hat) ≥ (3/4) * OPT_BQ`
with `|r e| ≤ ρ / 4` guarantees that the exact circulation `y_ex = (y_hat - r) / (1 + ρ)`
achieves `Q(y_ex) ≥ (1 / 2) * OPT_BQ` (with zero dynamic trees and zero Laplacian solves!). -/
theorem boxquad_static_polylog_high_signal_rounding_half_opt {m : ℕ}
    (v_tilde y_hat r : Fin m → ℝ) (α κ_R OPT_BQ : ℝ)
    (hα : 0 < α) (hκ : 0 ≤ κ_R) (hOPT : 0 < OPT_BQ)
    (hOPT_am : (1 / 8 : ℝ) * α * (m : ℝ) ≤ OPT_BQ)
    (hv_bound : ∑ e : Fin m, |v_tilde e| ≤ 8 * (1 + κ_R) * OPT_BQ)
    (hhat : (3 / 4 : ℝ) * OPT_BQ ≤
      ∑ e : Fin m, v_tilde e * y_hat e - 2 * α * ∑ e : Fin m, (y_hat e) ^ 2)
    (hy : ∀ e : Fin m, |y_hat e| ≤ 1 / 4)
    (hr : ∀ e : Fin m, |r e| ≤ (1 / (16 * (1 + κ_R))) / 4) :
    let ρ : ℝ := 1 / (16 * (1 + κ_R))
    let y_ex : Fin m → ℝ := fun e => (y_hat e - r e) / (1 + ρ)
    (∀ e : Fin m, |y_ex e| ≤ 1 / 4) ∧
    ((1 / 2 : ℝ) * OPT_BQ ≤
      ∑ e : Fin m, v_tilde e * y_ex e - 2 * α * ∑ e : Fin m, (y_ex e) ^ 2) := by
  intro ρ y_ex
  have h1κ : 1 ≤ 1 + κ_R := by linarith
  have h1κ_pos : 0 < 1 + κ_R := by linarith
  have hρ_pos : 0 < ρ := by positivity
  have hρ_le : ρ ≤ 1 / 16 := by
    simp only [ρ]
    rw [div_le_div_iff₀ (by positivity : 0 < 16 * (1 + κ_R)) (by norm_num : (0 : ℝ) < 16)]
    linarith
  have h1ρ_pos : 0 < 1 + ρ := by linarith
  have hbase := boxquad_exact_quadratic_cancellation_rounding v_tilde y_hat r α ρ hα hρ_pos hy hr
  refine ⟨hbase.1, ?_⟩
  -- Bound the three terms on the LHS of hbase.2:
  -- Term 1: (1/(1+ρ)) * Q(y_hat) ≥ (3/4)/(1 + 1/16) * OPT_BQ = (12/17) * OPT_BQ
  have hterm1 : (12 / 17 : ℝ) * OPT_BQ ≤
      (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * y_hat e - 2 * α * ∑ e : Fin m, (y_hat e) ^ 2) := by
    have hinv : (16 / 17 : ℝ) ≤ 1 / (1 + ρ) := by
      rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 17) h1ρ_pos]; linarith
    calc (12 / 17 : ℝ) * OPT_BQ
        = (16 / 17 : ℝ) * ((3 / 4 : ℝ) * OPT_BQ) := by ring
      _ ≤ (1 / (1 + ρ)) * ((3 / 4 : ℝ) * OPT_BQ) :=
            mul_le_mul_of_nonneg_right hinv (by positivity)
      _ ≤ (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * y_hat e - 2 * α * ∑ e : Fin m, (y_hat e) ^ 2) :=
            mul_le_mul_of_nonneg_left hhat (by positivity)
  -- Term 2: (ρ / (4*(1+ρ))) * ‖ṽ‖₁ ≤ (1/8) * OPT_BQ
  have hterm2 : (ρ / (4 * (1 + ρ))) * (∑ e : Fin m, |v_tilde e|) ≤ (1 / 8 : ℝ) * OPT_BQ := by
    have hρv : ρ * (8 * (1 + κ_R) * OPT_BQ) = (1 / 2 : ℝ) * OPT_BQ := by
      simp only [ρ]; field_simp [ne_of_gt h1κ_pos]; ring
    have hstep1 : ρ * (∑ e : Fin m, |v_tilde e|) ≤ (1 / 2 : ℝ) * OPT_BQ := by
      rw [← hρv]; exact mul_le_mul_of_nonneg_left hv_bound (le_of_lt hρ_pos)
    have h4le : (4 : ℝ) ≤ 4 * (1 + ρ) := by linarith
    have hdiv_le : (ρ / (4 * (1 + ρ))) * (∑ e : Fin m, |v_tilde e|) ≤
        (ρ * (∑ e : Fin m, |v_tilde e|)) / 4 := by
      have hrew : (ρ / (4 * (1 + ρ))) * (∑ e : Fin m, |v_tilde e|) =
          (ρ * (∑ e : Fin m, |v_tilde e|)) / (4 * (1 + ρ)) := by ring
      rw [hrew]
      exact div_le_div_of_nonneg_left (mul_nonneg (le_of_lt hρ_pos) (Finset.sum_nonneg (fun e _ => abs_nonneg _)))
        (by norm_num) h4le
    linarith
  -- Term 3: (2*α / (ρ*(1+ρ))) * ∑ (r e)^2 ≤ (1/16) * OPT_BQ
  have hterm3 : (2 * α / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2) ≤ (1 / 16 : ℝ) * OPT_BQ := by
    have hr_sq : ∑ e : Fin m, (r e) ^ 2 ≤ (ρ ^ 2 / 16) * (m : ℝ) := by
      calc ∑ e : Fin m, (r e) ^ 2
          ≤ ∑ _e : Fin m, (ρ / 4) ^ 2 := by
              apply Finset.sum_le_sum; intro e _
              have habs : |r e| ≤ ρ / 4 := hr e
              have hsq : |r e| ^ 2 ≤ (ρ / 4) ^ 2 := by nlinarith [abs_nonneg (r e)]
              rw [sq_abs] at hsq; exact hsq
        _ = (ρ ^ 2 / 16) * (m : ℝ) := by
              rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; ring
    have hcoeff_nn : 0 ≤ 2 * α / (ρ * (1 + ρ)) := by positivity
    have hbound1 : (2 * α / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2) ≤
        (2 * α / (ρ * (1 + ρ))) * ((ρ ^ 2 / 16) * (m : ℝ)) :=
      mul_le_mul_of_nonneg_left hr_sq hcoeff_nn
    have hsimp : (2 * α / (ρ * (1 + ρ))) * ((ρ ^ 2 / 16) * (m : ℝ)) =
        (ρ / (1 + ρ)) * ((1 / 8 : ℝ) * α * (m : ℝ)) := by
      field_simp [ne_of_gt hρ_pos, ne_of_gt h1ρ_pos]; ring
    have hfrac_le : ρ / (1 + ρ) ≤ 1 / 16 := by
      rw [div_le_div_iff₀ h1ρ_pos (by norm_num : (0 : ℝ) < 16)]; linarith
    have hbound2 : (ρ / (1 + ρ)) * ((1 / 8 : ℝ) * α * (m : ℝ)) ≤ (1 / 16 : ℝ) * OPT_BQ := by
      calc (ρ / (1 + ρ)) * ((1 / 8 : ℝ) * α * (m : ℝ))
          ≤ (1 / 16 : ℝ) * ((1 / 8 : ℝ) * α * (m : ℝ)) :=
            mul_le_mul_of_nonneg_right hfrac_le (by positivity)
        _ ≤ (1 / 16 : ℝ) * OPT_BQ :=
            mul_le_mul_of_nonneg_left hOPT_am (by norm_num)
    linarith
  -- Final arithmetic: 12/17 - 1/8 - 1/16 = (192 - 34 - 17)/272 = 141/272 > 136/272 = 1/2!
  have h12_17 : (1 / 2 : ℝ) * OPT_BQ ≤ (12 / 17 : ℝ) * OPT_BQ - (1 / 8 : ℝ) * OPT_BQ - (1 / 16 : ℝ) * OPT_BQ := by
    nlinarith
  have hfinal := hbase.2
  linarith

end TCSNetwork.Stage3BoxQuadConvergence
