import Mathlib.Tactic

namespace Route1.Tight

theorem restore (N z e : ℤ) (hp : 0 < N) (he : e < N)
    (hf : 0 ≤ N*z+e) : 0 ≤ z := by
  by_contra! h
  have hw : z ≤ -1 := by omega
  nlinarith [mul_le_mul_of_nonneg_left hw hp.le]

theorem balance (N z e : ℤ) (hp : 0 < N) (h : 0 < e) (he : e < N) :
    N*z+e ≠ 0 := by
  intro hf
  have hz := restore N z e hp he hf.ge
  nlinarith

theorem isolate (cost flow V p q : ℝ) (he : 0 < flow) (hp : p < q)
    (h : cost+q*flow = V) : cost+p*flow < V := by nlinarith

theorem lex (x y A i j : ℤ) (ha : 0 < A) (hi : i ≥ 0) (hj : j < A)
    (h : A*x+i ≤ A*y+j) : x ≤ y := by
  by_contra! hb
  have he : 1+y ≤ x := by omega
  nlinarith [mul_le_mul_of_nonneg_left he ha.le]

theorem round (x y t : ℝ) (c : ℤ) (h : x-y ≤ c) :
    ⌊x+t⌋-⌊y+t⌋ ≤ c := by
  have a := Int.floor_le (x+t)
  have b := Int.lt_floor_add_one (y+t)
  have z : (↑⌊x+t⌋ : ℝ) < ↑⌊y+t⌋+(c : ℝ)+1 := by linarith
  have z' : ⌊x+t⌋ < ⌊y+t⌋+c+1 := by exact_mod_cast z
  omega

end Route1.Tight
