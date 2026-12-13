import M256_Exchange
import M143_Slack

namespace Route1.Scan
open Classical Finset Isolation Fibers Coarea Terminal SpanCut CutBasis Exchange
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}
variable {a b : E → V} {f : E → ℝ} {d : V → ℝ} {c : E → ℝ} {x : Seed E r}

def slack (a b : E → V) (c : E → ℝ) (x : Seed E r) (y : V → ℝ) (j) :=
  pay c x j - diff a b y j

def readSet (a b : E → V) (c : E → ℝ) (x : Seed E r) (y : V → ℝ) :=
  univ.filter fun j => 2*slack a b c x y j < 1

theorem account (nd : net a b f = d) (c : E → ℝ) (x : Seed E r) (y : V → ℝ) :
    pair f (slack a b c x y) = cost c x f - dot d y := by
  rw [← nd,adjoint]
  simp [pair,slack,diff,cost,pay,mul_sub,sum_sub_distrib,mul_comm]

structure Last (a b : E → V) (d : V → ℝ) (c : E → ℝ) (x : Seed E r)
    (f : E → ℝ) (y : V → ℝ) where
  l : ℝ
  scale : ℝ
  neg : ℝ
  pos : 0 < scale
  late : 512*scale ≤ l
  loss : l*(cost c x f-dot d y) ≤ 50*scale
  good : 0 ≤ neg
  low : ∀ j, -neg ≤ slack a b c x y j
  size : 64*(2*neg*(∑ j ∈ CutBasis.support f, f j)) ≤ 1

variable {y : V → ℝ}

theorem debt (opt : optimal (TransportTie.feasible a b d) c x f)
    (unit : ∀ j ∈ CutBasis.support f, 1 ≤ f j) (endpt : Last a b d c x f y) :
    8*(∑ j ∈ CutBasis.support f, |slack a b c x y j|) ≤ 1 := by
  have h := Slack.absolute (CutBasis.support f) _ f endpt.good unit (fun j _ => endpt.low j)
  have eq := account opt.1.2 c x y
  rw [restrictSum _ opt.1.1] at eq
  rw [eq] at h
  exact Slack.budget (m := 1) (b := endpt.scale) (by norm_num) endpt.pos
    (by norm_num) (by simpa using endpt.late) (by simpa using endpt.loss) endpt.size h

theorem exactSet (opt : optimal (TransportTie.feasible a b d) c x f)
    (no : tie (TransportTie.feasible a b d) c x ≠ 1) (sep : separate d)
    (int : ∀ j, ∃ z : ℤ, pay c x j = z)
    (unit : ∀ j ∈ CutBasis.support f, 1 ≤ f j) (endpt : Last a b d c x f y) :
    readSet a b c x y = CutBasis.support f := by
  let B := derive opt no sep
  let s := slack a b c x y
  ext e
  rw [readSet,mem_filter,and_iff_right (mem_univ _)]
  have eq : price B s e = price B (pay c x) e := by
    rw [← value,← value]
    have z : pair (loop B e) (diff a b y) = 0 := by
      rw [value,price]
      exact sub_eq_zero.mpr (integrate B y (a e) (b e)).symm
    unfold pair s slack
    simp only [mul_sub,sum_sub_distrib]
    unfold pair at z
    rw [z,sub_zero]
  have near := (mul_le_mul_of_nonneg_left (error B s e) (by norm_num : (0:ℝ) ≤ 8)).trans
    (debt opt unit endpt)
  rw [eq,abs_sub_comm] at near
  by_cases he : e ∈ CutBasis.support f
  · rw [price,tight B _ e he,sub_self,sub_zero] at near
    exact iff_of_true (show 2*s e < 1 by linarith [le_abs_self (s e)]) he
  have z := gap B opt no int unit e he
  exact iff_of_false (by
    change ¬ 2*s e < 1
    linarith [neg_le_abs (s e-price B (pay c x) e)]) he

end
end Route1.Scan
