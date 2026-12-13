import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

/-!
# Module 11: Stage 2A.1 Lazy Subtree Offset Threshold Linearization & Stage 2A.2 Hodge Anti-Cancellation

Formally verifies:
1. `threshold_linearization_iff` (Stage 2A.1, exact proof of `ref/15.png`):
   For `denom = d_e + z_ij > 0` and `λ > 0`:
   `|a_e + (s_j - s_i)| / (d_e + z_ij) ≥ λ ↔
    (a_e - λ * d_e ≥ λ * z_ij - (s_j - s_i)) ∨ (-a_e - λ * d_e ≥ λ * z_ij + (s_j - s_i))`.
   Crucially, the LHS `± a_e - λ * d_e` is 100% independent of root-edge offsets `(s_i, s_j, z_ij)`.
2. `one_level_heavy_light_sqrt_tradeoff` (Stage 2A.2):
   For any `n > 0` and heavy-subtree size threshold `B > 0`, `√n ≤ max B (n / B)`.
3. `hodge_pythagorean_anti_cancellation` (Stage 2A.2):
   If `a_tilde : Fin m → ℝ` lies in `ker(B^T)` (orthogonal to `Im(B)` via static Hodge/Laplacian
   projection at `t = 0`), then for EVERY potential vector `s : Fin n → ℝ`:
   `∑ e, (a_tilde e + (B s) e)^2 = (∑ e, (a_tilde e)^2) + (∑ e, ((B s) e)^2)`,
   proving exact L2 anti-cancellation under arbitrary tree-edge potential updates!
-/

open scoped BigOperators
open Real

namespace TCSNetwork.Stage2A

/-- Theorem 11.1 (Stage 2A.1: Exact Threshold Linearization Identity, `ref/15.png`):
For any `a_e, d_e, s_i, s_j, z_ij, λ : ℝ` with `0 < d_e + z_ij`:
`|a_e + (s_j - s_i)| / (d_e + z_ij) ≥ λ` holds if and only if
`(a_e - λ * d_e ≥ λ * z_ij - (s_j - s_i)) ∨ (-a_e - λ * d_e ≥ λ * z_ij + (s_j - s_i))`. -/
theorem threshold_linearization_iff
    {a_e d_e s_i s_j z_ij lam : ℝ} (hden : 0 < d_e + z_ij) :
    lam ≤ |a_e + (s_j - s_i)| / (d_e + z_ij) ↔
      (lam * z_ij - (s_j - s_i) ≤ a_e - lam * d_e) ∨
      (lam * z_ij + (s_j - s_i) ≤ -a_e - lam * d_e) := by
  rw [le_div_iff₀ hden, le_abs]
  constructor
  · intro h
    rcases h with hpos | hneg
    · left; linarith
    · right; linarith
  · intro h
    rcases h with h1 | h2
    · left; linarith
    · right; linarith

/-- Corollary 11.1b (Heap-Top Sufficiency for Group `E_ij`):
If `max_pos = max_{e ∈ E_ij} (a_e - λ * d_e)` and `max_neg = max_{e ∈ E_ij} (-a_e - λ * d_e)`,
then an edge `e ∈ E_ij` achieves proxy ratio `≥ λ` if and only if EITHER
`max_pos ≥ λ * z_ij - (s_j - s_i)` OR `max_neg ≥ λ * z_ij + (s_j - s_i)`. -/
theorem group_heap_top_equiv {k : ℕ}
    (a d : Fin k → ℝ) (s_i s_j z_ij lam : ℝ)
    (hden : ∀ e : Fin k, 0 < d e + z_ij) :
    (∃ e : Fin k, lam ≤ |a e + (s_j - s_i)| / (d e + z_ij)) ↔
      (∃ e : Fin k, lam * z_ij - (s_j - s_i) ≤ a e - lam * d e) ∨
      (∃ e : Fin k, lam * z_ij + (s_j - s_i) ≤ -a e - lam * d e) := by
  constructor
  · rintro ⟨e, he⟩
    rw [threshold_linearization_iff (hden e)] at he
    rcases he with h1 | h2
    · left; exact ⟨e, h1⟩
    · right; exact ⟨e, h2⟩
  · rintro (⟨e, h1⟩ | ⟨e, h2⟩)
    · exact ⟨e, (threshold_linearization_iff (hden e)).mpr (Or.inl h1)⟩
    · exact ⟨e, (threshold_linearization_iff (hden e)).mpr (Or.inr h2)⟩

/-- Theorem 11.2 (Stage 2A.2: Exact `√n` Trade-Off of 1-Level Heavy-Light Subtree Grouping):
For any `n > 0` and heavy-subtree size threshold `B > 0`, `√n ≤ max B (n / B)`. -/
theorem one_level_heavy_light_sqrt_tradeoff {n B : ℝ} (hn : 0 < n) (hB : 0 < B) :
    √n ≤ max B (n / B) := by
  have hprod : B * (n / B) = n := by field_simp [ne_of_gt hB]
  have hle : n ≤ (max B (n / B)) ^ 2 := by
    have h1 : B ≤ max B (n / B) := le_max_left _ _
    have h2 : n / B ≤ max B (n / B) := le_max_right _ _
    have hmax_pos : 0 ≤ max B (n / B) := le_trans (le_of_lt hB) h1
    calc n = B * (n / B) := hprod.symm
      _ ≤ max B (n / B) * max B (n / B) := mul_le_mul h1 h2 (le_of_lt (div_pos hn hB)) hmax_pos
      _ = (max B (n / B)) ^ 2 := (sq _).symm
  calc √n ≤ √((max B (n / B)) ^ 2) := sqrt_le_sqrt hle
    _ = max B (n / B) := sqrt_sq (le_trans (le_of_lt hB) (le_max_left _ _))

/-- Theorem 11.3 (Stage 2A.2: Hodge Pythagorean Anti-Cancellation):
Let `a_tilde : Fin m → ℝ` satisfy orthogonality to a gradient `grad_s : Fin m → ℝ`,
i.e., `∑ e, a_tilde e * grad_s e = 0` (which holds for every `grad_s = B s` whenever
`B^T a_tilde = 0`, obtained by a single static Laplacian projection at `t = 0`).
Then:
1. Exact Pythagorean identity:
   `∑ e, (a_tilde e + grad_s e)^2 = (∑ e, (a_tilde e)^2) + (∑ e, (grad_s e)^2)`.
2. Max-entry anti-cancellation lower bound: if `|a_tilde e + grad_s e| ≤ M` for all `e`,
   then `max (∑ e, (a_tilde e)^2) (∑ e, (grad_s e)^2) ≤ (m : ℝ) * M^2`. -/
theorem hodge_pythagorean_anti_cancellation {m : ℕ}
    (a_tilde grad_s : Fin m → ℝ)
    (horth : ∑ e : Fin m, a_tilde e * grad_s e = 0) :
    (∑ e : Fin m, (a_tilde e + grad_s e) ^ 2
      = (∑ e : Fin m, (a_tilde e) ^ 2) + (∑ e : Fin m, (grad_s e) ^ 2)) ∧
    (∀ M : ℝ, (∀ e : Fin m, |a_tilde e + grad_s e| ≤ M) →
      max (∑ e : Fin m, (a_tilde e) ^ 2) (∑ e : Fin m, (grad_s e) ^ 2) ≤ (m : ℝ) * M ^ 2) := by
  have hpyth :
      ∑ e : Fin m, (a_tilde e + grad_s e) ^ 2
        = (∑ e : Fin m, (a_tilde e) ^ 2) + (∑ e : Fin m, (grad_s e) ^ 2) := by
    have hexp :
        ∑ e : Fin m, (a_tilde e + grad_s e) ^ 2
          = (∑ e : Fin m, (a_tilde e) ^ 2)
            + 2 * (∑ e : Fin m, a_tilde e * grad_s e)
            + (∑ e : Fin m, (grad_s e) ^ 2) := by
      simp only [add_sq, Finset.sum_add_distrib, Finset.mul_sum]
      congr 1; congr 1
      apply Finset.sum_congr rfl
      intro e _; ring
    rw [hexp, horth]
    ring
  refine ⟨hpyth, ?_⟩
  intro M hM
  have hsum_le : ∑ e : Fin m, (a_tilde e + grad_s e) ^ 2 ≤ (m : ℝ) * M ^ 2 := by
    calc ∑ e : Fin m, (a_tilde e + grad_s e) ^ 2
        ≤ ∑ _e : Fin m, M ^ 2 := by
          apply Finset.sum_le_sum
          intro e _
          have habs := hM e
          have hM_nonneg : 0 ≤ M := le_trans (abs_nonneg _) habs
          have hsq : |a_tilde e + grad_s e| ^ 2 ≤ M ^ 2 := by
            nlinarith [abs_nonneg (a_tilde e + grad_s e)]
          rwa [sq_abs] at hsq
      _ = (m : ℝ) * M ^ 2 := by simp [Finset.sum_const, nsmul_eq_mul]
  have ha_nonneg : 0 ≤ ∑ e : Fin m, (a_tilde e) ^ 2 :=
    Finset.sum_nonneg (fun e _ => sq_nonneg _)
  have hg_nonneg : 0 ≤ ∑ e : Fin m, (grad_s e) ^ 2 :=
    Finset.sum_nonneg (fun e _ => sq_nonneg _)
  rw [max_le_iff]
  constructor <;> linarith

end TCSNetwork.Stage2A
