import Mathlib.Tactic

namespace Route1.Pending

-- In the virtual graph (including pending edges), deleting a tape cell
-- always changes an endpoint's public refresh counter.
theorem latest {i j t : ℕ} (removed : t ≤ i ∨ t ≤ j)
    (later : max i j < t) : False := by omega

-- Two successive degree witnesses using the same edge must read different
-- draws, even if the edge has been logically deleted in the meantime.
theorem separated {i j t i' j' : ℕ} (before : max i j < t)
    (refresh : t ≤ i' ∨ t ≤ j') : max i j < max i' j' := by omega

-- For a fixed script the signed sum of the witnesses beats the joint test.
theorem joint {b : ℕ} (err s : Fin b → ℝ) (D : ℝ)
    (row : ∀ i, D ≤ s i * err i) :
    b*D ≤ ∑ i, s i * err i := by
  simpa using Finset.sum_le_sum (s := Finset.univ) (fun i _ => row i)

-- Finite adaptive draws. Conditional charge is at most one; each branch can
-- run its own continuation. Holding the score at one pads a stopped path.
inductive Capital : ℝ → Prop
  | stop : Capital 1
  | mix (n : ℕ) (w a v : Fin n → ℝ)
      (pos : ∀ i, 0 ≤ w i * a i) (avg : ∑ i, w i * a i ≤ 1)
      (next : ∀ i, Capital (v i)) :
      Capital (∑ i, w i * a i * v i)

theorem capital {v : ℝ} (game : Capital v) : v ≤ 1 := by
  induction game with
  | stop => exact le_rfl
  | mix n w a v pos avg next ih =>
    exact le_trans (Finset.sum_le_sum fun i _ => mul_le_of_le_one_right (pos i) (ih i)) avg

theorem tail {v p t : ℝ} (game : Capital v)
    (lower : p*t ≤ v) (ht : 0 < t) : p ≤ 1/t := by
  exact (le_div_iff₀ ht).mpr (le_trans lower (capital game))

theorem cut {k D δ ε φ c v a : ℝ}
    (scale : 4*δ ≤ ε*φ) (ep : 0 ≤ ε) (mass : 0 ≤ k*D)
    (expansion : φ*(k*D) ≤ c)
    (pending : 0 ≤ v-c ∧ v-c ≤ δ*(k*D))
    (sample : |a-v| ≤ 3*δ*(k*D)) :
    (1-ε)*c ≤ a ∧ a ≤ (1+ε)*c := by
  have h := mul_le_mul_of_nonneg_right scale mass
  have g := mul_le_mul_of_nonneg_left expansion ep
  obtain ⟨l,r⟩ := abs_le.mp sample
  constructor <;> linarith

-- r counts retirements, f threshold flushes, b auxiliary degree repairs.
theorem charged {D q f r b t scans : ℕ}
    (flush : q*f ≤ t) (repair : b ≤ f+r) (cost : scans ≤ D*(f+r+b)) :
    q*scans ≤ 2*D*(t+q*r) := by
  have h : q*(f+r+b) ≤ 2*(t+q*r) := by
    have := Nat.mul_le_mul_left q repair
    rw [mul_add] at this
    simp only [mul_add]
    omega
  calc
    _ ≤ q*(D*(f+r+b)) := Nat.mul_le_mul_left _ cost
    _ = D*(q*(f+r+b)) := by ring
    _ ≤ D*(2*(t+q*r)) := Nat.mul_le_mul_left _ h
    _ = _ := by ring

end Route1.Pending
