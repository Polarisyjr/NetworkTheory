import M235_Credit

namespace Route1.Reserve
open Bank Credit
noncomputable section
variable {P W e : ℝ}

def fill (P e : ℝ) (k : ℕ) (s : Chain) :=
  (rate P)^k*bank (rate P) s+fee (rate P) k*e

def ask (P e W : ℝ) (k : ℕ) (s : Chain) :=
  (rate P)^k*seek P W s+fee (rate P) (k+s.length)*e

def draw (P e W : ℝ) (k : ℕ) (c : Cell) (s : Chain) :=
  (rate P)^k*pick P W c s+fee (rate P) k*e

theorem ready (P e : ℝ) (s : Chain) : fill P e 0 s = bank (rate P) s := by
  simp [fill,fee]

theorem mono (hp : 0 ≤ P) : Monotone (fee (rate P)) := by
  apply monotone_nat_of_le_succ
  intro n
  rw [fee]
  nlinarith [(geometric (ge hp) n).1,ge hp]

theorem pop (hp : 0 ≤ P) (he : 0 ≤ e) (hw : 0 ≤ W)
    (k : ℕ) (c : Cell) (s : Chain) :
    (1-c.p)*draw P e W k c s + c.p*ask P e W (k+1) s ≤ ask P e W k (c::s) := by
  have r := zero_le_one.trans (ge hp)
  have h := mul_le_mul_of_nonneg_left (relax hp hw c s)
    (show 0 ≤ (rate P)^k by positivity)
  have f := mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_right (mono hp (Nat.le_add_right k (s.length+1))) he)
    (sub_nonneg.mpr c.p1)
  unfold draw ask
  rw [List.length_cons,show k+1+s.length=k+(s.length+1) by omega,pow_succ]
  linarith only [h,f]

theorem push (hp : 0 ≤ P) (k : ℕ) (c : Cell) (s : Chain) (small : c.p*c.h ≤ e) :
    fill P e k (c::s) ≤ fill P e (k+1) s := by
  have a := mul_le_mul_of_nonneg_right (bounds (ge hp) s).2.1 (mul_nonneg c.p0 c.h0)
  have b : c.p*prob s*c.h ≤ e := by linarith
  have r := zero_le_one.trans (ge hp)
  have z := mul_le_mul_of_nonneg_left b (show 0 ≤ (rate P)^k by positivity)
  have geom := congrArg (fun x => x*e) (geometric (ge hp) k).2
  simp only at geom
  rw [fill,fill,bank,pow_succ,fee]
  linarith only [z,geom]

theorem redraw (hp : 0 ≤ P) (k : ℕ) (c : Cell) (s : Chain) (L : Law Cell)
    (double : ∀ i, (L.x i).p ≤ 2*c.p) (bound : expect L Cell.h ≤ mean P W s) :
    expect L (fun y => fill P e k (y::s)) ≤ draw P e W k c s := by
  have r := zero_le_one.trans (ge hp)
  have a := sample hp c s L double bound
  refine le_trans (expectation L _ (fun y => bank (rate P) (y::s))
    ((rate P)^k) (fee (rate P) k*e) (fun _ => le_rfl)) ?_
  exact add_le_add (mul_le_mul_of_nonneg_left a (by positivity)) le_rfl

theorem cancel (hp : 0 ≤ P) (s u : Chain) :
    (rate P)^s.length*bank (rate P) u ≤ bank (rate P) (s++u) := by
  induction s with
  | nil => simp
  | cons c s ih =>
    have a := mul_le_mul_of_nonneg_left ih (zero_le_one.trans (ge hp))
    rw [List.cons_append,List.length_cons,pow_succ',mul_assoc,bank]
    exact le_trans a (le_add_of_nonneg_right (mul_nonneg
      (mul_nonneg c.p0 (bounds (ge hp) _).1) c.h0))

theorem overflow (hp : 0 ≤ P) (he : 0 ≤ e) (s u : Chain) {d : ℕ} (h : s.length ≤ d) :
    fill P e s.length u ≤ fill P e 0 (s++u) + fee (rate P) d*e := by
  rw [ready]
  exact add_le_add (cancel hp s u) (mul_le_mul_of_nonneg_right (mono hp h) he)

theorem escape (hp : 0 ≤ P) (he : 0 ≤ e) (k : ℕ) :
    1 ≤ ask P e W k [] := by
  simp only [ask,seek,bank,prob,debit,mass,fee,pow_zero,mul_zero,add_zero,zero_add,one_mul,
    sub_zero,mul_one,List.length_nil]
  exact (one_le_pow₀ (ge hp)).trans (le_add_of_nonneg_right
    (mul_nonneg (geometric (ge hp) k).1 he))

end
end Route1.Reserve
