import M168_Departures
import M177_HeightTrace

namespace Route1.BlockBill

open HeightTrace Departures Orders
noncomputable section

variable {b c H m w e z : ℤ} {D k a j r : ℕ}

-- The initial padded degree is 2D. There are k departing vertices.
-- Internal row drains contribute at most D actual erasures each.
theorem mass (t : Trace b c H (2*(j:ℤ)) m (2*(D:ℤ)*k) w e z)
    (pos : 0 ≤ b) (wide : b ≤ c) (hm : 0 ≤ m) (hw : 0 ≤ w)
    (bound : j ≤ r+D*a) :
    6*((D:ℝ)*k) ≤ 8*(b:ℝ)*r + 8*(b:ℝ)*(D*a) := by
  have bill := (bills t).1
  have actual : (j:ℤ) ≤ r+(D:ℤ)*a := by exact_mod_cast bound
  have result : 6*((D:ℤ)*k) ≤ 8*b*r+8*b*(D*a) := by
    linarith [mul_nonneg (sub_nonneg.mpr wide) hw,
      mul_le_mul_of_nonneg_left actual pos,show 0 ≤ (D:ℤ)*k by positivity]
  exact_mod_cast result

-- Consume the same Good event as M168. The order must put each error
-- target first in its full drain, regardless of its actual trim time.
def block {V E : Type} [Fintype E] {N n : ℕ} {p δ : ℝ}
    {A : Scheme V E (D:ℝ)} {x : E → Bool}
    (good : Good A N p δ b x) (room : n < N) (hb : 1 ≤ b) (hd : 0 < δ)
    (small : δ ≤ 1) (dpos : 0 < D)
    (order : Fin (n+1) → V) (S : Finset (Fin (n+1)))
    (trigger : ∀ i ∈ S, δ*D < |Targets.discrepancy p (A.first (n+1) order) x i|)
    (t : Trace b c H (2*(j:ℤ)) m (2*(D:ℤ)*(↑(n+1:ℕ):ℤ)) w e z)
    (wide : b ≤ c) (hm : 0 ≤ m) (hw : 0 ≤ w)
    (forced removed moved L : ℕ) (bound : j ≤ removed+D*(forced+S.card))
    (budget : δ*(D*forced) ≤ 2*removed)
    (out : (moved:ℝ) ≤ D*(↑(n+1:ℕ):ℝ)) (scale : 8*(b:ℝ) ≤ δ*L) :
    Flat.Life L :=
  lifetime good room hd small (by exact_mod_cast hb) (by exact_mod_cast dpos)
    order S trigger L removed moved (D*forced) budget (by
      have u := mass t (by omega) wide hm hw bound
      push_cast at u
      push_cast
      linarith) out scale

-- Changes of threshold do not create new mass. This applies to the
-- outside-port call of M106 with no external erasures.
theorem outside (t : Trace b c H (r:ℤ) (16*b*j) (k:ℤ) w e z)
    (pos : 0 < b) (wide : b ≤ c) (hw : 0 ≤ w) :
    j ≤ r ∧ 3*(k:ℤ) ≤ 4*b*r := by
  have a := (bills t).1
  have f := mul_nonneg (sub_nonneg.mpr wide) hw
  constructor
  · have u : (j:ℤ) ≤ r := by
      apply le_of_mul_le_mul_left _ pos
      linarith [Nat.cast_nonneg (α := ℤ) k]
    exact_mod_cast u
  linarith [mul_nonneg pos.le (Nat.cast_nonneg (α := ℤ) j), Nat.cast_nonneg (α := ℤ) k]

end
end Route1.BlockBill
