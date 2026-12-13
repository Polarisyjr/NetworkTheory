import Mathlib.Tactic

namespace Route1.Windows

def work (n c : ℕ → ℕ) (d : ℕ) := ∑ i ∈ Finset.range d, n i*c i

-- A child overflows only on batches charged to one of its parent's lives.
theorem overflow (n m j w scale Q B C : ℕ) (room : n ≤ 2*scale*j)
    (budget : scale*w ≤ m) (charged : j*B ≤ Q*w*C) :
    n*B ≤ 2*Q*(m*C) := by
  calc
    _ ≤ (2*scale*j)*B := Nat.mul_le_mul_right B room
    _ = 2*scale*(j*B) := by ring
    _ ≤ 2*scale*(Q*w*C) := Nat.mul_le_mul_left _ charged
    _ = 2*Q*((scale*w)*C) := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ (Nat.mul_le_mul_right _ budget)

-- b counts normal installs initiated at i. All ancestor installs may reset i.
theorem step (n c b : ℕ → ℕ) (i K Q : ℕ)
    (size : ∀ j < i, n i ≤ n j)
    (resets : c i ≤ (K+1)*(b i + ∑ j ∈ Finset.range i, c j))
    (base : n i*b i ≤ 2*Q*work n c i) :
    work n c (i+1) ≤ (1+(K+1)*(2*Q+1))*work n c i := by
  have prev : n i * ∑ j ∈ Finset.range i, c j ≤ work n c i := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun j hj =>
      Nat.mul_le_mul_right (c j) (size j (Finset.mem_range.mp hj))
  have inc : n i*c i ≤ (K+1)*((2*Q+1)*work n c i) := by
    apply le_trans (Nat.mul_le_mul_left _ resets)
    rw [mul_left_comm, mul_add (n i), add_mul (2*Q) 1, one_mul]
    exact Nat.mul_le_mul_left _ (Nat.add_le_add base prev)
  rw [show work n c (i+1) = work n c i+n i*c i from Finset.sum_range_succ _ _]
  linarith

theorem all_windows (n c b j : ℕ → ℕ) (d K Q scale T : ℕ)
    (mono : Antitone n)
    (size : ∀ i ≤ d, n i ≤ 2*scale*j i)
    (space : ∀ i ≤ d, scale*j i ≤ n i)
    (top : j 0*b 0 ≤ T)
    (charged : ∀ i < d, j (i+1)*b (i+1) ≤ Q*j i*c i)
    (resets : ∀ i ≤ d, c i ≤ (K+1)*(b i + ∑ u ∈ Finset.range i, c u)) :
    work n c (d+1) ≤ (1+(K+1)*(2*Q+1))^d*((K+1)*(2*scale*T)) := by
  induction d with
  | zero =>
    have hc := resets 0 le_rfl
    simp only [Finset.range_zero, Finset.sum_empty, add_zero] at hc
    simp only [work, Finset.range_one, Finset.sum_singleton, pow_zero, one_mul]
    calc
      _ ≤ n 0*((K+1)*b 0) := Nat.mul_le_mul_left _ hc
      _ = (K+1)*(n 0*b 0) := by ring
      _ ≤ _ := by
        apply Nat.mul_le_mul_left
        apply le_trans (Nat.mul_le_mul_right _ (size 0 le_rfl))
        rw [mul_assoc]
        exact Nat.mul_le_mul_left _ top
  | succ d ih =>
    specialize ih (fun i h => size i (by omega)) (fun i h => space i (by omega))
      (fun i h => charged i (by omega)) (fun i h => resets i (by omega))
    have base : n (d+1)*b (d+1) ≤ 2*Q*work n c (d+1) := by
      apply le_trans (overflow _ _ _ _ _ _ _ _ (size _ le_rfl)
        (space d (by omega)) (charged d (by omega)))
      apply Nat.mul_le_mul_left
      unfold work
      rw [Finset.sum_range_succ]
      omega
    apply le_trans (step n c b (d+1) K Q (fun i h => mono h.le) (resets _ le_rfl) base)
    rw [pow_succ', mul_assoc]
    exact Nat.mul_le_mul_left _ ih

end Route1.Windows
