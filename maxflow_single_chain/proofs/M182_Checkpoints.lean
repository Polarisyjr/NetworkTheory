import M181_Probe

namespace Route1.Checkpoints
open Finset Classical Probe
noncomputable section

variable {V I : Type} [Fintype V] [Fintype I]

def accept (a : I → V → ℝ) (n : ℕ) :=
  ∑ g : Fin n → (V → Bool), ∏ j, p V * quiet a (g j)

theorem repeated (a : I → V → ℝ) (n : ℕ) :
    accept a n = (∑ g, p V * quiet a g)^n := by
  unfold accept
  rw [← Fintype.prod_sum (κ := fun _ : Fin n => V → Bool)
    (fun _ g => p V*quiet a g)]
  simp

theorem dyadic (a : I → V → ℝ) (large : 1/16 < ∑ i, norm a i) (n : ℕ) :
    accept a (12*n) ≤ (1/2:ℝ)^n := by
  have pos : 0 ≤ ∑ g, p V * quiet a g := by
    apply sum_nonneg
    intro g _
    apply mul_nonneg (Probe.unit V)
    unfold quiet
    split <;> norm_num
  rw [repeated,pow_mul]
  exact pow_le_pow_left₀ (by positivity)
    ((pow_le_pow_left₀ pos (detects a large) 12).trans (by norm_num)) n

-- h covers the ambient size. j numbers the reached powers of two.
theorem scale (N h c j : ℕ) (room : N ≤ 2^h) (two : 2 ≤ N) :
    (N:ℝ)^c*(1/2:ℝ)^((c+2)*h+j+1) ≤ (1/2)^j/8 := by
  have hn : (N:ℝ) ≤ 2^h := by exact_mod_cast room
  have h2 : (2:ℝ) ≤ 2^h := (show (2:ℝ) ≤ N by exact_mod_cast two).trans hn
  have hh := pow_le_pow_left₀ (by norm_num) h2 2
  apply (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by positivity) hn c)
    (by positivity)).trans
  rw [pow_succ,pow_add, Nat.mul_comm (c+2) h, pow_mul,pow_add,one_div,inv_pow,
    inv_pow,inv_pow]
  field_simp
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [mul_le_mul_of_nonneg_left hh (show 0 ≤ ((2:ℝ)^h)^c*2^j by positivity)]

theorem geometric (n : ℕ) :
    ∑ i ∈ Finset.range n, (1/2:ℝ)^i/8 = (1-(1/2:ℝ)^n)/4 := by
  induction n with
  | zero => simp
  | succ i ih =>
    rw [sum_range_succ,ih,pow_succ]
    ring

-- bad j is the unconditional mass of a false acceptance at checkpoint
-- j. The preceding conditional estimates are uniform in the history.
theorem combined (N h c n : ℕ) (room : N ≤ 2^h) (two : 2 ≤ N)
    (bad : ℕ → ℝ) (terminal : ℝ)
    (tests : ∀ j < n, bad j ≤ (1/2:ℝ)^((c+2)*h+j+1))
    (last : (N:ℝ)^(c+1)*terminal ≤ 1) :
    (N:ℝ)^c*((∑ j ∈ Finset.range n, bad j)+terminal) ≤ 1 := by
  have e (j) (hj : j ∈ Finset.range n) : (N:ℝ)^c*bad j ≤ (1/2)^j/8 :=
    (mul_le_mul_of_nonneg_left (tests j (mem_range.mp hj)) (by positivity)).trans
      (scale N h c j room two)
  have a := sum_le_sum e
  rw [← mul_sum,geometric] at a
  have t : (N:ℝ)^c*terminal ≤ 1/2 := by
    have z : (2:ℝ) ≤ N := by exact_mod_cast two
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < N by linarith)
    rw [pow_succ] at last
    linarith
  linarith [show 0 ≤ (1/2:ℝ)^n by positivity]

end
end Route1.Checkpoints
