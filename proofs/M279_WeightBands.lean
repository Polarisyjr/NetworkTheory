import Mathlib.Tactic

namespace Route1.WeightBands
open Classical Finset
noncomputable section
variable {E V : Type} [Fintype E] {b : ℕ}

-- A stored edge can cross the singleton of its left endpoint even if
-- its source has been deleted. Only the current cut upper bound matters.
def width (a c : E → V) (w : E → ℝ) (v : V) :=
  ∑ i, if (a i = v) ≠ (c i = v) then w i else 0

theorem one {a c : E → V} {w : E → ℝ} {scale S : ℝ}
    (pos : ∀ i, 0 ≤ w i) (mul : 1 ≤ scale)
    (upper : ∀ v, width a c (fun i => scale*w i) v ≤ 4*S^33)
    (e : E) (different : a e ≠ c e) : w e ≤ 4*S^33 := by
  have z := single_le_sum (s := univ)
    (f := fun i => if (a i = a e) ≠ (c i = a e) then scale*w i else 0)
    (by intro i _; dsimp only; split; exact mul_nonneg (by linarith) (pos i); exact le_rfl) (mem_univ e)
  have h := z.trans (upper (a e))
  simp [different.symm] at h
  exact le_trans (le_mul_of_one_le_left (pos e) mul) h

theorem index {i : ℕ} {w : ℝ}
    (eq : 8*(2:ℝ)^b*w = 2^i) (bound : w ≤ 4*((2:ℝ)^b)^33) :
    i ≤ 34*b+5 := by
  have h : (2:ℝ)^i ≤ 2^(34*b+5) := by
    rw [← eq]
    refine (mul_le_mul_of_nonneg_left bound (by positivity : 0 ≤ 8*(2:ℝ)^b)).trans_eq ?_
    rw [pow_add,mul_comm 34 b,pow_mul]
    ring
  by_contra! bad
  exact (not_lt_of_ge h) (pow_lt_pow_right₀ (by norm_num) bad)

theorem count {a c : E → V} {w : E → ℝ} {scale : ℝ} (idx : E → ℕ)
    (pos : ∀ i, 0 ≤ w i) (mul : 1 ≤ scale)
    (upper : ∀ v, width a c (fun i => scale*w i) v ≤ 4*((2:ℝ)^b)^33)
    (eq : ∀ i, 8*(2:ℝ)^b*w i = 2^(idx i)) (act : Finset E)
    (visible : ∀ i ∈ act, a i ≠ c i) : (act.image idx).card ≤ 34*b+6 := by
  have sub : act.image idx ⊆ range (34*b+6) := by
    intro j hj
    obtain ⟨e,h,rfl⟩ := mem_image.mp hj
    exact mem_range.mpr (Nat.lt_succ_of_le (index (eq e) (one pos mul upper e (visible _ h))))
  simpa only [card_range] using card_le_card sub

theorem top {w : ℝ} {z : ℤ} (dyadic : w = (2:ℝ)^z)
    (low : 1/(5*(2:ℝ)^b) ≤ w) : ∃ i : ℕ, 8*(2:ℝ)^b*w = 2^i := by
  let q := (b:ℤ)+3+z
  have h : 8*(2:ℝ)^b*w = 2^q := by
    unfold q
    rw [zpow_add₀ (by norm_num : (2:ℝ) ≠ 0),zpow_add₀ (by norm_num : (2:ℝ) ≠ 0),
      zpow_natCast,dyadic]
    rw [show (2:ℝ)^(3:ℤ) = 8 by norm_num]
    ring
  have pos : 0 ≤ q := by
    by_contra! bad
    have k := zpow_lt_zpow_right₀ (by norm_num : (1:ℝ)<2) bad
    rw [zpow_zero,← h] at k
    have g := (div_le_iff₀ (by positivity : 0 < 5*(2:ℝ)^b)).mp low
    linarith
  exact ⟨q.toNat,by rw [h,← zpow_natCast,Int.toNat_of_nonneg pos]⟩

theorem promote {w : ℝ} (e : ℕ) (h : ∃ i : ℕ, 8*(2:ℝ)^b*w = 2^i) :
    ∃ j : ℕ, 8*(2:ℝ)^b*(w*2^e) = 2^j := by
  obtain ⟨i,eq⟩ := h
  exact ⟨i+e,by rw [pow_add,← eq,← mul_assoc]⟩

end
end Route1.WeightBands
