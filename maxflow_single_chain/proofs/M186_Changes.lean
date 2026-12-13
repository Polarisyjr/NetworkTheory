import M158_Cache

namespace Route1.Changes
open Finset

-- A stores the true response at the last cache installation. Merely
-- inspecting an arc does not move A. All charges use response units.
structure State (α : ℝ) where
  A : ℝ
  H : ℝ
  x : ℝ
  pos : 0 < H
  lo : H ≤ A
  hi : A ≤ H + H*α

variable {α : ℝ}

noncomputable def debt (s : State α) := s.H*|s.A⁻¹-s.x⁻¹|

theorem nonneg (s : State α) : 0 ≤ debt s := mul_nonneg s.pos.le (abs_nonneg _)

-- jump is a weighted absolute change of potential difference in the
-- pre-edit metric. An epoch boundary can discard any unused credit.
inductive Step (α : ℝ) : State α → State α → ℕ → ℝ → Prop
  | keep (s t : State α) (jump : ℝ) (anchor : t.A = s.A) (same : t.H = s.H)
      (motion : s.H*|s.x⁻¹-t.x⁻¹| ≤ jump) : Step α s t 0 jump
  | replace (s t : State α) (jump : ℝ) (fresh : t.A = t.x)
      (motion : s.H*|s.x⁻¹-t.x⁻¹| ≤ jump)
      (grid : t.x ≤ t.H + s.H*α) (trigger : 4*(s.H*α) < |t.H-s.H|) :
      Step α s t 1 jump
  | reset (s t : State α) (jump : ℝ) (fresh : t.A = t.x) (cost : 0 ≤ jump) :
      Step α s t 0 jump

theorem pay (lo : 0 ≤ α) (hi : α ≤ 1/256) {s t : State α} {d : ℕ} {z : ℝ}
    (h : Step α s t d z) :
    d*α + debt t ≤ debt s + z := by
  have triangle (u : State α) (x j : ℝ) (m : u.H*|u.x⁻¹-x⁻¹| ≤ j) :
      u.H*|u.A⁻¹-x⁻¹| ≤ debt u + j := by
    unfold debt
    linarith [mul_le_mul_of_nonneg_left (abs_sub_le u.A⁻¹ u.x⁻¹ x⁻¹) u.pos.le]
  cases h with
  | keep j a b m =>
    simpa [debt,a,b] using triangle s t.x _ m
  | replace j a m grid trigger =>
    have r := Cache.install (s.pos.trans_le s.lo) (t.pos.trans_le (t.lo.trans_eq a))
      s.pos lo hi s.lo s.hi (t.lo.trans_eq a) grid trigger
    have q : debt t = 0 := by simp [debt,a]
    simpa [q] using (r.le.trans (triangle s t.x _ m))
  | reset j a cost =>
    have q : debt t = 0 := by simp [debt,a]
    simpa [q] using add_nonneg (nonneg s) cost

variable {E : Type} [Fintype E]

-- A masked partial batch can keep unread entries, and can discard
-- credit for any entries that have not yet been initialized.
theorem batch (lo : 0 ≤ α) (hi : α ≤ 1/256)
    (s t : E → State α) (d : E → ℕ) (z : E → ℝ)
    (moves : ∀ e, Step α (s e) (t e) (d e) (z e))
    (cap : (∑ e, z e) ≤ 32*α) :
    ((∑ e, d e : ℕ):ℝ)*α + ∑ e, debt (t e) ≤ (∑ e, debt (s e)) + 32*α := by
  have h := sum_le_sum (s := univ) (fun e _ => pay lo hi (moves e))
  rw [sum_add_distrib,sum_add_distrib,← sum_mul,← Nat.cast_sum] at h
  exact h.trans (add_le_add le_rfl cap)

theorem changes (pos : 0 < α) (hi : α ≤ 1/256) (n : ℕ)
    (s : ℕ → E → State α) (d : ℕ → E → ℕ) (z : ℕ → E → ℝ)
    (start : ∀ e, (s 0 e).A = (s 0 e).x)
    (moves : ∀ i < n, ∀ e, Step α (s i e) (s (i+1) e) (d i e) (z i e))
    (cap : ∀ i < n, (∑ e, z i e) ≤ 32*α) :
    (∑ i ∈ range n, ∑ e, d i e) ≤ 32*n := by
  have telescope : ∀ u ≤ n, ((∑ i ∈ range u, ∑ e, d i e : ℕ):ℝ)*α +
      ∑ e, debt (s u e) ≤ (32:ℝ)*u*α := by
    intro u
    induction u with
    | zero => intro; simp [debt,start]
    | succ u ih =>
      intro hu
      have k := batch pos.le hi (s u) (s (u+1)) (d u) (z u) (moves u hu) (cap u hu)
      rw [sum_range_succ,Nat.cast_add,Nat.cast_succ]
      linarith [ih (by omega)]
  have r := telescope n le_rfl
  have ub : ((∑ i ∈ range n, ∑ e, d i e : ℕ):ℝ) ≤ 32*n := by
    apply le_of_mul_le_mul_right _ pos
    exact (le_add_of_nonneg_right (sum_nonneg fun e _ => nonneg (s n e))).trans r
  exact_mod_cast ub

end Route1.Changes
