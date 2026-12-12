import M260_Decode

namespace Route1.Endpoint
open Classical Finset Isolation Fibers Coarea Terminal SpanCut CutBasis Scan
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}
variable {a b : E → V} {S : ℝ} {x : Seed E r} {c f : E → ℝ} {d y : V → ℝ}

structure Stage (S : ℝ) (a b : E → V) (d : V → ℝ) (c : E → ℝ) (x : Seed E r)
    (f : E → ℝ) (y : V → ℝ) where
  bscale : ℝ
  logs : ℝ
  pos : 0 < bscale
  size : bscale ≤ S^2
  large : 16 ≤ S
  arcs : (Fintype.card E:ℝ) ≤ S
  mass : ∀ U, dot d (ind U) ≤ S
  logBound : logs ≤ 2*bscale
  target : S^8*(cost c x f-dot d y)-logs ≤ 48*bscale
  floor : ∀ j, -(1/S^16) ≤ slack a b c x y j

theorem total (L : Stage S a b d c x f y)
    (opt : optimal (TransportTie.feasible a b d) c x f)
    (no : tie (TransportTie.feasible a b d) c x ≠ 1) (sep : separate d) :
    ∑ j ∈ CutBasis.support f, f j ≤ S^2 := by
  let B := derive opt no sep
  have each (j) (hj : j ∈ CutBasis.support f) : f j ≤ S := by
    have eq := congrFun (recover B opt.1.1 opt.1.2) j
    rw [← eq,coord,if_pos hj]
    exact L.mass _
  refine (sum_le_sum each).trans ?_
  rw [sum_const,nsmul_eq_mul,sq]
  have s := L.large
  exact mul_le_mul_of_nonneg_right
    (le_trans (Nat.cast_le.mpr (card_le_univ _)) L.arcs) (by linarith)

def last (L : Stage S a b d c x f y)
    (opt : optimal (TransportTie.feasible a b d) c x f)
    (no : tie (TransportTie.feasible a b d) c x ≠ 1) (sep : separate d) :
    Last a b d c x f y where
  l := S^8
  scale := L.bscale
  neg := 1/S^16
  pos := L.pos
  late := by
    have h := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 16) L.large 6
    have k : (512:ℝ) ≤ S^6 := by linarith
    rw [show (8:ℕ) = 6+2 from rfl,pow_add]
    exact mul_le_mul k L.size L.pos.le (by positivity)
  loss := by linarith only [L.target,L.logBound]
  good := by positivity
  low := L.floor
  size := by
    have pos : 0 < S := lt_of_lt_of_le (by norm_num) L.large
    have h := total L opt no sep
    have k : (128:ℝ) ≤ S^14 := by
      linarith only [pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 16) L.large 14]
    have t := mul_le_mul_of_nonneg_right k (sq_nonneg S)
    field_simp
    rw [div_le_iff₀ (by positivity)]
    linarith only [h,t]

theorem steps {J b m n start stop : ℝ}
    (hj : 1 ≤ J) (hb : 1 ≤ b*m)
    (init : start ≤ 100*b*m) (low : -(2*b*m+1) ≤ stop)
    (gain : n ≤ 32*J^2*(start-stop)) : n < 16384*J^2*b*m := by
  have t : 32*(start-stop) < 16384*(b*m) := by linarith
  have h : 0 < J := by linarith
  linarith only [gain,mul_lt_mul_of_pos_left t (pow_pos h 2)]

end
end Route1.Endpoint
