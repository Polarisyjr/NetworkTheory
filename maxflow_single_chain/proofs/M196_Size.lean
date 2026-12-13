import M188_PrefixWork
import M184_Layers

namespace Route1.Size

-- k*P₀ is the window denominator. r is the child size ceil(n/k).
theorem room {n k P r K : ℕ} (low : 2*(k*P) < n) (p : 3 ≤ P)
    (large : 4*(K+2) ≤ k) (ceil : n ≤ k*r) (close : k*r < n+k) :
    let j := n/(k*P)
    let B := r/3
    2 ≤ j ∧ k*P ≤ n ∧ n ≤ 2*(k*P)*j ∧
    2*(K+2)*r ≤ n ∧ 6 ≤ r ∧ 3*B ≤ r ∧ B ≤ n ∧ n ≤ 4*k*B ∧ P*j ≤ r := by
  have kp : 0 < k := by omega
  have sp : 0 < k*P := by positivity
  have j2 : 2 ≤ n/(k*P) := (Nat.le_div_iff_mul_le sp).mpr low.le
  have j1 := Nat.mul_div_le n (k*P)
  have j3 : n < (n/(k*P)+1)*(k*P) := (Nat.div_lt_iff_lt_mul sp).mp (by omega)
  have j4 : k*P ≤ k*P*(n/(k*P)) := Nat.le_mul_of_pos_right _ (by omega)
  have fit : P*(n/(k*P)) ≤ r := by
    apply Nat.le_of_mul_le_mul_left _ kp
    rw [← mul_assoc]
    exact j1.trans ceil
  have r6 := (Nat.mul_le_mul p j2)
  have z : k ≤ k*P := Nat.le_mul_of_pos_right _ (by omega)
  have x := Nat.mul_le_mul_right r large
  have z1 : r ≤ k*r := Nat.le_mul_of_pos_left _ kp
  have y : r ≤ 4*(r/3) := by omega
  have y1 := Nat.mul_le_mul_left k y
  dsimp
  constructor
  · exact j2
  constructor
  · omega
  constructor
  · linarith
  refine ⟨?_,by omega,by omega,by omega,?_,fit⟩
  · linarith
  · linarith

-- The final graph has v vertices and e edges, v+e ≤ z.
theorem terminal (v e z : ℕ) (bound : v+e ≤ z) :
    (1+v*(1+2*e))*(v+e) ≤ 3*(z+1)^3 := by
  have h : v ≤ z := by omega
  have h' : 1+2*e ≤ 1+2*z := by omega
  apply (Nat.mul_le_mul (Nat.add_le_add_left (Nat.mul_le_mul h h') 1) bound).trans
  nlinarith [Nat.zero_le (z^3)]

-- Balance the leading powers for the stated single-buffer accounting.
-- x = log_C S, y = log_C k. This only optimizes this cost estimate.
theorem balance (x y t : ℝ) (pos : 0 < y) (alt : 0 < t) (eq : 4*y^2 = 23*x) :
    3*y+4*x/y ≤ 4*y ∧ 2*y+(23/2)*x/y = 4*y ∧
    4*y ≤ 2*t+(23/2)*x/t := by
  constructor
  · rw [← le_sub_iff_add_le',div_le_iff₀ pos]
    linarith [sq_nonneg y]
  constructor
  · field_simp
    linarith
  rw [← sub_le_iff_le_add',le_div_iff₀ alt]
  linarith [sq_nonneg (t-y)]

end Route1.Size
