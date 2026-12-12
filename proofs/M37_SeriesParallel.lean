import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

namespace Route1.SeriesParallel

theorem fixed_length_escape_time
    (x : ℕ → ℝ) {ell_tilde s_0 : ℝ}
    (hs0 : 0 < s_0)
    (hell : s_0⁻¹ ≤ ell_tilde)
    (hstep : ∀ t, |ell_tilde * (x (t + 1) - x t)| ≤ 1 / 4) :
    (∀ t, x (t + 1) ≤ x t + (1 / 4 : ℝ) * s_0) ∧
    (∀ t0 k : ℕ, x (t0 + k) ≤ x t0 + ((k : ℝ) / 4) * s_0) ∧
    (∀ t0 t1 : ℕ, t0 ≤ t1 → x t0 ≤ s_0 → 1 ≤ x t1 →
      4 * (1 / s_0 - 1) ≤ ((t1 - t0 : ℕ) : ℝ)) := by
  have hell_pos : 0 < ell_tilde := lt_of_lt_of_le (inv_pos.mpr hs0) hell
  have h_one : ∀ t, x (t + 1) ≤ x t + (1 / 4 : ℝ) * s_0 := by
    intro t
    have h1 : ell_tilde * |x (t + 1) - x t| ≤ 1 / 4 := by
      simpa [abs_mul, abs_of_pos hell_pos] using hstep t
    have h2 : s_0⁻¹ * |x (t + 1) - x t| ≤ 1 / 4 := by
      calc s_0⁻¹ * |x (t + 1) - x t|
          ≤ ell_tilde * |x (t + 1) - x t| :=
            mul_le_mul_of_nonneg_right hell (abs_nonneg _)
        _ ≤ 1 / 4 := h1
    have h3 := mul_le_mul_of_nonneg_left h2 (le_of_lt hs0)
    have hcancel : s_0 * (s_0⁻¹ * |x (t + 1) - x t|) = |x (t + 1) - x t| := by
      field_simp [ne_of_gt hs0]
    have habs : |x (t + 1) - x t| ≤ (1 / 4 : ℝ) * s_0 := by linarith
    have hlr := (abs_le.mp habs).2
    linarith
  have h_ind : ∀ t0 k : ℕ, x (t0 + k) ≤ x t0 + ((k : ℝ) / 4) * s_0 := by
    intro t0 k
    induction k with
    | zero => simp
    | succ k ih =>
      have hn := h_one (t0 + k)
      push_cast
      calc x (t0 + (k + 1))
          = x ((t0 + k) + 1) := by rw [Nat.add_assoc]
        _ ≤ x (t0 + k) + (1 / 4 : ℝ) * s_0 := hn
        _ ≤ (x t0 + ((k : ℝ) / 4) * s_0) + (1 / 4 : ℝ) * s_0 := by linarith
        _ = x t0 + (((k : ℝ) + 1) / 4) * s_0 := by ring
  refine ⟨h_one, h_ind, ?_⟩
  intro t0 t1 hle hstart hend
  have ht1 : t0 + (t1 - t0) = t1 := Nat.add_sub_of_le hle
  have hgrow := h_ind t0 (t1 - t0)
  rw [ht1] at hgrow
  have hkey : 1 - s_0 ≤ (((t1 - t0 : ℕ) : ℝ) / 4) * s_0 := by linarith
  have hmul : 4 * (1 - s_0) ≤ ((t1 - t0 : ℕ) : ℝ) * s_0 := by linarith
  have hdiv := div_le_div_of_nonneg_right hmul (le_of_lt hs0)
  have hleft : 4 * (1 - s_0) / s_0 = 4 * (1 / s_0 - 1) := by
    field_simp [ne_of_gt hs0]
  have hright : ((t1 - t0 : ℕ) : ℝ) * s_0 / s_0 = ((t1 - t0 : ℕ) : ℝ) := by
    field_simp [ne_of_gt hs0]
  linarith

theorem supporting_lines_for_series_and_parallel
    (E_A E_B : ℝ → ℝ) {F F_A F_B lam_A lam_B lam : ℝ} :
    ((∀ x, E_A x ≥ E_A F + lam_A * (x - F)) →
     (∀ x, E_B x ≥ E_B F + lam_B * (x - F)) →
     ∀ x, E_A x + E_B x ≥ (E_A F + E_B F) + (lam_A + lam_B) * (x - F)) ∧
    ((∀ x, E_A x ≥ E_A F_A + lam * (x - F_A)) →
     (∀ y, E_B y ≥ E_B F_B + lam * (y - F_B)) →
     (∀ x y, E_A x + E_B y ≥ (E_A F_A + E_B F_B) + lam * ((x + y) - (F_A + F_B))) ∧
     (∀ x y, x + y = F_A + F_B → E_A x + E_B y ≥ E_A F_A + E_B F_B)) ∧
    ((∀ x, E_A x ≥ E_A F + 0 * (x - F)) → ∀ x, E_A x ≥ E_A F) := by
  refine ⟨?_, ?_, ?_⟩
  · intro hA hB x
    have ha := hA x
    have hb := hB x
    linarith
  · intro hA hB
    have hmain : ∀ x y, E_A x + E_B y ≥ (E_A F_A + E_B F_B) + lam * ((x + y) - (F_A + F_B)) := by
      intro x y
      have ha := hA x
      have hb := hB y
      linarith
    refine ⟨hmain, ?_⟩
    intro x y hsum
    have h := hmain x y
    rw [hsum] at h
    linarith
  · intro h0 x
    have h := h0 x
    linarith

inductive SPTree : Type
  | leaf (b : ℕ) (hb : 1 ≤ b) : SPTree
  | node (l r : SPTree) : SPTree

def SPTree.size : SPTree → ℕ
  | .leaf b _ => b
  | .node l r => l.size + r.size

def SPTree.mergeCost : SPTree → ℕ
  | .leaf _ _ => 0
  | .node l r => l.mergeCost + r.mergeCost + min l.size r.size

lemma SPTree.one_le_size (t : SPTree) : 1 ≤ t.size := by
  induction t with
  | leaf b hb => exact hb
  | node l r ihl ihr =>
    simp only [SPTree.size]
    omega

theorem sp_small_to_large_merge_work_n_log_n (T : SPTree) :
    (T.mergeCost : ℝ) * Real.log 2 ≤ (T.size : ℝ) * Real.log (T.size : ℝ) := by
  induction T with
  | leaf b hb =>
    simp only [SPTree.mergeCost, SPTree.size, Nat.cast_zero, zero_mul]
    have hb1 : (1 : ℝ) ≤ (b : ℝ) := by exact_mod_cast hb
    exact mul_nonneg (by linarith) (Real.log_nonneg hb1)
  | node l r ihl ihr =>
    simp only [SPTree.mergeCost, SPTree.size]
    have hl1 : (1 : ℝ) ≤ (l.size : ℝ) := by exact_mod_cast l.one_le_size
    have hr1 : (1 : ℝ) ≤ (r.size : ℝ) := by exact_mod_cast r.one_le_size
    have hl_pos : (0 : ℝ) < (l.size : ℝ) := by linarith
    have hr_pos : (0 : ℝ) < (r.size : ℝ) := by linarith
    push_cast
    rcases le_total l.size r.size with hlr | hrl
    · have hlr_r : (l.size : ℝ) ≤ (r.size : ℝ) := by exact_mod_cast hlr
      have h2l : 2 * (l.size : ℝ) ≤ (l.size : ℝ) + (r.size : ℝ) := by linarith
      have hlog_l : Real.log (l.size : ℝ) + Real.log 2 ≤ Real.log ((l.size : ℝ) + (r.size : ℝ)) := by
        rw [← Real.log_mul (ne_of_gt hl_pos) (by norm_num : (2 : ℝ) ≠ 0)]
        have hmul_eq : (l.size : ℝ) * 2 = 2 * (l.size : ℝ) := by ring
        rw [hmul_eq]
        exact Real.log_le_log (by positivity) h2l
      have hlog_r : Real.log (r.size : ℝ) ≤ Real.log ((l.size : ℝ) + (r.size : ℝ)) :=
        Real.log_le_log hr_pos (by linarith)
      have h1 : (l.size : ℝ) * (Real.log (l.size : ℝ) + Real.log 2) ≤
          (l.size : ℝ) * Real.log ((l.size : ℝ) + (r.size : ℝ)) :=
        mul_le_mul_of_nonneg_left hlog_l (le_of_lt hl_pos)
      have h2 : (r.size : ℝ) * Real.log (r.size : ℝ) ≤
          (r.size : ℝ) * Real.log ((l.size : ℝ) + (r.size : ℝ)) :=
        mul_le_mul_of_nonneg_left hlog_r (le_of_lt hr_pos)
      rw [min_eq_left hlr_r]
      linarith
    · have hrl_r : (r.size : ℝ) ≤ (l.size : ℝ) := by exact_mod_cast hrl
      have h2r : 2 * (r.size : ℝ) ≤ (l.size : ℝ) + (r.size : ℝ) := by linarith
      have hlog_r : Real.log (r.size : ℝ) + Real.log 2 ≤ Real.log ((l.size : ℝ) + (r.size : ℝ)) := by
        rw [← Real.log_mul (ne_of_gt hr_pos) (by norm_num : (2 : ℝ) ≠ 0)]
        have hmul_eq : (r.size : ℝ) * 2 = 2 * (r.size : ℝ) := by ring
        rw [hmul_eq]
        exact Real.log_le_log (by positivity) h2r
      have hlog_l : Real.log (l.size : ℝ) ≤ Real.log ((l.size : ℝ) + (r.size : ℝ)) :=
        Real.log_le_log hl_pos (by linarith)
      have h1 : (r.size : ℝ) * (Real.log (r.size : ℝ) + Real.log 2) ≤
          (r.size : ℝ) * Real.log ((l.size : ℝ) + (r.size : ℝ)) :=
        mul_le_mul_of_nonneg_left hlog_r (le_of_lt hr_pos)
      have h2 : (l.size : ℝ) * Real.log (l.size : ℝ) ≤
          (l.size : ℝ) * Real.log ((l.size : ℝ) + (r.size : ℝ)) :=
        mul_le_mul_of_nonneg_left hlog_l (le_of_lt hl_pos)
      rw [min_eq_right hrl_r]
      linarith

end Route1.SeriesParallel
