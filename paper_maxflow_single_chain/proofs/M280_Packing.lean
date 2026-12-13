import M279_WeightBands
import M278_TableCap

namespace Route1.Packing
open Classical Finset WeightBands TableCap SampleCap
noncomputable section
variable {E V : Type} [Fintype E] {b : ℕ}

def slots (b : ℕ) := (34*b+6)*(b+1)
def divisor (T b : ℕ) := 546*T*slots b

-- r is the number of nonempty rounds. Each round leaves at most half
-- of its inputs for the next; a final sparse round can consume them all.
theorem rounds (r : ℕ) (size : ℕ → ℕ) (start : size 0 ≤ 2^b)
    (live : ∀ i < r, 0 < size i)
    (half : ∀ i, i+1 < r → 2*size (i+1) ≤ size i) : r ≤ b+1 := by
  have bound (i : ℕ) (hi : i < r) : 2^i*size i ≤ 2^b := by
    induction i with
    | zero => simpa using start
    | succ i ih =>
      rw [pow_succ,mul_assoc]
      exact (Nat.mul_le_mul_left _ (half i hi)).trans (ih (by omega))
  by_contra! h
  have a := (Nat.le_mul_of_pos_right (2^(b+1)) (live _ h)).trans (bound _ h)
  exact (not_lt_of_ge a) (Nat.pow_lt_pow_right (by decide) (Nat.lt_succ_self b))

variable {a c : E → V} {w : E → ℝ} {scale : ℝ}

theorem total (idx : E → ℕ) (act : Finset E) (r : ℕ → ℕ) (size : ℕ → ℕ → ℕ)
    (pos : ∀ i, 0 ≤ w i) (mul : 1 ≤ scale)
    (upper : ∀ v, width a c (fun i => scale*w i) v ≤ 4*((2:ℝ)^b)^33)
    (eq : ∀ i, 8*(2:ℝ)^b*w i = 2^(idx i))
    (visible : ∀ i ∈ act, a i ≠ c i)
    (start : ∀ j ∈ act.image idx, size j 0 ≤ 2^b)
    (live : ∀ j ∈ act.image idx, ∀ i < r j, 0 < size j i)
    (half : ∀ j ∈ act.image idx, ∀ i, i+1 < r j → 2*size j (i+1) ≤ size j i) :
    ∑ j ∈ act.image idx, r j ≤ slots b := by
  have h := sum_le_sum (s := act.image idx) fun j hj =>
    rounds (r j) (size j) (start j hj) (live j hj) (half j hj)
  rw [sum_const,smul_eq_mul] at h
  exact h.trans (Nat.mul_le_mul_right _ (WeightBands.count idx pos mul upper eq act visible))

theorem fit {T W roots P j next m single : ℕ} (r : Fin m → Draw T)
    (copies : ∑ i, (r i).n ≤ 5*roots*W)
    (direct : single ≤ 4*roots*W) (one : 1 ≤ T) (active : roots ≤ 13*j)
    (room : P*j ≤ next) (large : divisor T b ≤ P) (count : W ≤ slots b) :
    single + ∑ i, (selected (r i).x).card ≤ next/3 ∧ roots ≤ next/3 := by
  refine ⟨buffer r copies direct one active room ((Nat.mul_le_mul_left _ count).trans large),?_⟩
  have low : 546 ≤ P := by
    refine le_trans ?_ large
    have g : 1 ≤ slots b := by unfold slots; exact Nat.mul_pos (by omega) (by omega)
    exact (Nat.le_mul_of_pos_right _ one).trans (Nat.le_mul_of_pos_right _ g)
  have z := (Nat.mul_le_mul_right j low).trans room
  omega

end
end Route1.Packing
