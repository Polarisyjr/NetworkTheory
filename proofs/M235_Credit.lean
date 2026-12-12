import M234_OneCut

namespace Route1.Credit
open Bank
noncomputable section
variable {P W : ℝ}

def rate (P : ℝ) := 1+2*P
def mean (P W : ℝ) (s : Chain) := 3*P*W + P*mass s
def seek (P W : ℝ) (s : Chain) :=
  bank (rate P) s + prob s * debit (rate P) (3*P) W s
def pick (P W : ℝ) (c : Cell) (s : Chain) :=
  rate P*bank (rate P) s + 2*c.p*prob s*mean P W s

theorem ge (hp : 0 ≤ P) : 1 ≤ rate P := by unfold rate; linarith

theorem positive (hp : 0 ≤ P) (hw : 0 ≤ W) (s : Chain) : 0 ≤ mean P W s := by
  have h := (bounds (ge hp) s).2.2.1
  unfold mean
  positivity

-- The installed value of c cancels when its coin is reached.
theorem split (P W : ℝ) (c : Cell) (s : Chain) :
    seek P W (c::s) =
      (1-c.p)*pick P W c s + c.p*(rate P*seek P W s) +
        2*c.p^2*prob s*mean P W s := by
  simp only [seek,pick,mean,bank,prob,debit,mass,List.length_cons,fee,pow_succ,rate]
  ring

theorem pick_pos (hp : 0 ≤ P) (hw : 0 ≤ W) (c : Cell) (s : Chain) :
    0 ≤ pick P W c s := by
  have h := bounds (ge hp) s
  obtain ⟨x,_,_,b⟩ := h
  have y := c.p0
  have z := positive hp hw s
  have u : 0 ≤ rate P := zero_le_one.trans (ge hp)
  unfold pick
  positivity

theorem relax (hp : 0 ≤ P) (hw : 0 ≤ W) (c : Cell) (s : Chain) :
    (1-c.p)*pick P W c s + c.p*(rate P*seek P W s) ≤ seek P W (c::s) := by
  rw [split]
  have h := (bounds (ge hp) s).1
  have m := positive hp hw s
  exact le_add_of_nonneg_right (by positivity)

theorem nonneg (hp : 0 ≤ P) (hw : 0 ≤ W) (s : Chain) : 0 ≤ seek P W s := by
  induction s with
  | nil => simp [seek,bank,debit,prob,fee,mass]
  | cons c s ih =>
    apply le_trans _ (relax hp hw c s)
    exact add_nonneg (mul_nonneg (sub_nonneg.mpr c.p1) (pick_pos hp hw c s))
      (mul_nonneg c.p0 (mul_nonneg (zero_le_one.trans (ge hp)) ih))

theorem sample (hp : 0 ≤ P) (c : Cell) (s : Chain) (L : Law Cell)
    (double : ∀ i, (L.x i).p ≤ 2*c.p) (bound : expect L Cell.h ≤ mean P W s) :
    expect L (fun y => bank (rate P) (y::s)) ≤ pick P W c s := by
  have h := (bounds (ge hp) s).1
  have q := c.p0
  unfold pick
  rw [add_comm]
  refine le_trans (expectation L _ Cell.h (2*c.p*prob s) (rate P*bank (rate P) s) ?_)
    (add_le_add (mul_le_mul_of_nonneg_left bound (by positivity)) le_rfl)
  intro i
  rw [bank,add_comm]
  exact add_le_add (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_right (double i) h) (L.x i).h0) le_rfl

end
end Route1.Credit
