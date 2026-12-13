import Mathlib.Tactic

namespace Route1.Fan

-- After normalizing by (p*T + W)/q.
theorem center {R a : ℝ} (lo : 3/2 ≤ R) (hi : R ≤ 25/16)
    (ra : R/3 ≤ a) (ar : a ≤ R/2) : 1/2 ≤ a ∧ a < 1 := by
  constructor <;> linarith

theorem singleton {x y l R D : ℝ} (lx : 1 ≤ x) (hy : y ≤ 25/16)
    (hl : 1 ≤ l) (hr : R ≤ 25/16) (hd : 1 ≤ D) :
    R < 4*D*(l+x-y) := by
  have a : 0 ≤ l+x-y := by linarith
  nlinarith

theorem bridge {T p W w : ℝ} (t : 0 < T) (hp : 0 < p)
    (hw : 0 ≤ W) (lo : T ≤ w) (hi : 16*w ≤ 17*T) :
    1 ≤ (p*w+W)/(p*T+W) ∧ (p*w+W)/(p*T+W) ≤ 17/16 := by
  have h : 0 < p*T+W := by positivity
  rw [le_div_iff₀ h, div_le_iff₀ h]
  constructor <;> nlinarith

theorem growth {T k B h P : ℕ} (pos : 0 < P) (a : k*P ≤ 2*T*h)
    (b : 64*h*(B+1) ≤ P) : 16*(k*(2*B+2)) ≤ T := by
  apply Nat.le_of_mul_le_mul_right _ pos
  nlinarith [Nat.mul_le_mul_left T b, Nat.mul_le_mul_right (B+1) a]

theorem window {rest F L j : ℕ}
    (budget : F ≤ L) (old : rest ≤ L)
    (extra : 8*L+8 ≤ j) :
    rest+F+j/8 ≤ j ∧ L < F+j/8 := by omega

theorem obstruct {r N q J w touched g : ℝ}
    (rpos : 1 ≤ r) (qp : 0 < q) (jp : 0 ≤ J)
    (separate : (N-touched)*q ≤ w) (few : 2*touched ≤ N)
    (source : g ≤ (2*r+2)*q) (growth : 8*J*r ≤ N) :
    J*g ≤ w := by
  have h : g ≤ 4*r*q := by nlinarith
  have z : J*(4*r*q) ≤ (N-touched)*q := by
    rw [← mul_assoc]
    apply mul_le_mul_of_nonneg_right _ qp.le
    linarith
  exact (mul_le_mul_of_nonneg_left h jp).trans (z.trans separate)

end Route1.Fan
