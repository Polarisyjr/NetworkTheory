import M277_SampleCap

namespace Route1.TableCap
open Classical Finset Departures Orders SampleCap
noncomputable section

structure Draw (T : ℕ) where
  n : ℕ
  m : ℕ
  D : ℝ
  G : Graph (Fin n) (Fin m) D
  x : Fin m → Bool
  N : ℕ
  δ : ℝ
  p : ℝ
  b : ℝ
  hp : 0 < p
  small : δ ≤ 1
  pos : 0 ≤ D
  hb : 1 ≤ b
  ne : 0 < N
  budget : p*D ≤ T
  good : Good (scheme G) N p δ b x ∨ (p = 1 ∧ ∀ e, x e = true)

variable {T W roots P j next m single : ℕ}

theorem caps (r : Fin m → Draw T)
    (copies : ∑ i, (r i).n ≤ 5*roots*W)
    (direct : single ≤ 4*roots*W) (one : 1 ≤ T) :
    single + ∑ i, (selected (r i).x).card ≤ 14*T*W*roots := by
  have per (q : Draw T) : (selected q.x).card ≤ 2*T*q.n := by
    simpa using block q.G q.x q.hp q.small q.pos q.hb q.ne q.budget q.good
  have h := sum_le_sum (s := univ) fun i _ => per (r i)
  rw [← mul_sum] at h
  have z := h.trans (Nat.mul_le_mul_left _ copies)
  linarith only [z,direct,Nat.mul_le_mul_right (4*roots*W) one]

theorem buffer (r : Fin m → Draw T) (copies : ∑ i, (r i).n ≤ 5*roots*W)
    (direct : single ≤ 4*roots*W) (one : 1 ≤ T) (active : roots ≤ 13*j)
    (room : P*j ≤ next) (large : 546*T*W ≤ P) :
    single + ∑ i, (selected (r i).x).card ≤ next/3 := by
  apply (Nat.le_div_iff_mul_le (by decide : 0 < 3)).mpr
  have a := (caps r copies direct one).trans (Nat.mul_le_mul_left _ active)
  linarith only [a,(Nat.mul_le_mul_right j large).trans room]

theorem raw {n D copies : ℕ} (degree : 0 < D)
    (round : n < 2*D*roots) (packed : copies*D ≤ 2*n+roots*D) :
    copies ≤ 5*roots := by
  apply Nat.le_of_mul_le_mul_right _ degree
  linarith

theorem fit {live old exact : ℕ} (start : old ≤ next/3)
    (onlyDrops : live ≤ old) (limit : exact ≤ next/3) (points : roots ≤ next/3) :
    roots+live+exact ≤ next := by omega

end
end Route1.TableCap
