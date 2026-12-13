import Mathlib.Tactic

namespace Route1.Attempt

-- A finite history tree up to the *first* analytical stop.  A level may be
-- any fresh draw, including a zero-charge deterministic/adversarial choice.
-- Charge is common to a history, actual cost can depend on the next outcome.
inductive Ledger : ℝ → ℝ → Prop
  | stop (a : ℝ) (ok : 0 ≤ a) : Ledger a 0
  | draw (a c : ℝ) (n : ℕ) (w u v : Fin n → ℝ)
      (pos : ∀ i, 0 ≤ w i) (norm : ∑ i, w i = 1)
      (now : ∑ i, w i * u i ≤ c)
      (next : ∀ i, Ledger (a-c) (v i)) :
      Ledger a (∑ i, w i * (u i + v i))

theorem account {a z : ℝ} (h : Ledger a z) : z ≤ a := by
  induction h with
  | stop a ok => exact ok
  | draw a c n w u v pos norm now next ih =>
    have tail : ∑ i, w i * v i ≤ a-c := by
      calc
        _ ≤ ∑ i, w i * (a-c) := Finset.sum_le_sum fun i _ =>
          mul_le_mul_of_nonneg_left (ih i) (pos i)
        _ = _ := by rw [← Finset.sum_mul, norm, one_mul]
    simp only [mul_add, Finset.sum_add_distrib]
    linarith

-- No independence of the cost, abort flag and isolation event is assumed.
structure Trial (n : ℕ) where
  w : Fin n → ℝ
  stopped : Fin n → ℝ
  work : Fin n → ℝ
  broken : Fin n → ℝ
  tie : Fin n → ℝ
  timeout : Fin n → ℝ
  retry : Fin n → ℝ
  pos : ∀ i, 0 ≤ w i
  cover : ∀ i, retry i ≤ broken i + tie i + timeout i

def mean {n : ℕ} (t : Trial n) (x : Fin n → ℝ) := ∑ i, t.w i * x i

theorem once {n : ℕ} (t : Trial n) {cap ordinary reports unit : ℝ}
    (pc : 0 < cap) (pu : 0 ≤ unit)
    (ledger : Ledger reports (mean t t.stopped))
    (bad : cap * mean t t.broken ≤ 1)
    (fault : mean t t.broken ≤ 1/16)
    (isolate : mean t t.tie ≤ 1/8)
    (clock : ∀ i, cap * t.timeout i ≤ ordinary + unit * t.stopped i)
    (late : ∀ i, t.work i ≤ ordinary + unit * t.stopped i + cap * t.broken i)
    (sum : ∑ i, t.w i = 1)
    (room : 16 * (ordinary + unit * reports) ≤ cap) :
    mean t t.retry ≤ 1/4 ∧ mean t t.work ≤ ordinary + unit * reports + 1 := by
  have common : mean t (fun i => ordinary + unit*t.stopped i) ≤ ordinary + unit*reports := by
    unfold mean
    simp only [mul_add, Finset.sum_add_distrib]
    rw [← Finset.sum_mul, sum, one_mul]
    apply add_le_add le_rfl
    have b := mul_le_mul_of_nonneg_left (account ledger) pu
    unfold mean at b
    rw [Finset.mul_sum] at b
    simpa only [mul_left_comm] using b
  have bill : cap * mean t t.timeout ≤ ordinary + unit * reports := by
    refine le_trans ?_ common
    unfold mean
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun i _ => by
      rw [mul_left_comm]
      exact mul_le_mul_of_nonneg_left (clock i) (t.pos i)
  have slow : mean t t.timeout ≤ 1/16 := by
    apply le_of_mul_le_mul_left _ pc
    linarith
  constructor
  · have h : mean t t.retry ≤ mean t t.broken + mean t t.tie + mean t t.timeout := by
      unfold mean
      rw [← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      exact Finset.sum_le_sum fun i _ => by
        rw [← mul_add, ← mul_add]
        exact mul_le_mul_of_nonneg_left (t.cover i) (t.pos i)
    linarith
  · refine le_trans ?_ (add_le_add common bad)
    unfold mean
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_le_sum fun i _ => by
      rw [mul_left_comm cap, ← mul_add]
      exact mul_le_mul_of_nonneg_left (late i) (t.pos i)

-- Expected work truncated after n attempts, with a fresh attempt on failure.
theorem restarts {a p : ℝ} (ha : 0 ≤ a) (hp : 0 ≤ p) (low : p ≤ 1/4)
    (v : ℕ → ℝ) (init : v 0 = 0) (rec : ∀ i, v (i+1) ≤ a+p*v i) (n : ℕ) :
    v n ≤ 4*a/3 := by
  induction n with
  | zero => rw [init]; positivity
  | succ n ih =>
    have h := mul_le_mul_of_nonneg_left ih hp
    nlinarith [rec n, mul_le_mul_of_nonneg_right low ha]

end Route1.Attempt
