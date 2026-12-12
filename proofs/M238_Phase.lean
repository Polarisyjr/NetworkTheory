import M237_Fresh

namespace Route1.Phase
open Bank Quiet Credit Reserve
open scoped NNReal
noncomputable section

inductive Mode where
  | idle
  | build (k : ℕ) (s : Chain)
  | climb (w : ℝ≥0) (k : ℕ) (s : Chain)
  | self (w : ℝ≥0) (k : ℕ) (c : Cell) (s : Chain)
  | lost

def value (P e : ℝ) : Mode → ℝ
  | .idle => 0
  | .build k s => fill P e k s
  | .climb w k s => ask P e w k s
  | .self w k c s => draw P e w k c s
  | .lost => 1

variable {P e : ℝ} {d : ℕ}

theorem nonneg (hp : 0 ≤ P) (he : 0 ≤ e) (q : Mode) : 0 ≤ value P e q := by
  have r := zero_le_one.trans (ge hp)
  have f (n) := mul_nonneg (geometric (ge hp) n).1 he
  cases q with
  | idle => exact le_rfl
  | lost => exact zero_le_one
  | build k s => exact add_nonneg (mul_nonneg (pow_nonneg r _) (bounds (ge hp) s).2.2.2) (f _)
  | climb w k s => exact add_nonneg (mul_nonneg (pow_nonneg r _)
      (Credit.nonneg hp w.property s)) (f _)
  | self w k c s => exact add_nonneg (mul_nonneg (pow_nonneg r _)
      (pick_pos hp w.property c s)) (f _)

inductive Shift (P e : ℝ) (d : ℕ) : Mode → Mode → ℕ → Prop
  | start : Shift P e d .idle (.build d []) 1
  | finish (s) : Shift P e d (.build 0 s) .idle 0
  | reset (s u : Chain) (depth : s.length ≤ d) :
      Shift P e d (.build 0 (s++u)) (.build s.length u) 1
  | restore (k) (c : Cell) (s) (small : c.p*c.h ≤ e) :
      Shift P e d (.build (k+1) s) (.build k (c::s)) 0
  | failure {V E : Type} [Fintype V] [Fintype E] (I : Input V E) {s π t b err}
      (anc : Prefix I s π t) (test : EndTest I π) (change : t ≤ W I)
      (far : Remote I b err) (width : 24*(1+2*P)^s.length ≤ I.J)
      (depth : s.length ≤ d) :
      Shift P e d (.build 0 s) (.climb ⟨W I,zero_le_one.trans (size I)⟩ 0 s) 1
  | top (w k) : Shift P e d (.climb w k []) .lost 0
  | force (w k) (c : Cell) (s) (full : c.p = 1) :
      Shift P e d (.climb w k (c::s)) (.climb w (k+1) s) 0

theorem change (hp : 0 ≤ P) (he : 0 ≤ e) {q q' t} (a : Shift P e d q q' t) :
    value P e q' ≤ value P e q + t*(fee (rate P) d*e) := by
  cases a with
  | start => simp [value,fill,bank]
  | finish s => simpa [value,ready] using (bounds (ge hp) s).2.2.2
  | reset s u h => simpa only [value,Nat.cast_one,one_mul] using overflow hp he s u h
  | restore k c s small => simpa only [value,Nat.cast_zero,zero_mul,add_zero] using push hp k c s small
  | @failure V E _ _ I s π t b err anc test budget far width depth =>
    have z := debit_nonpos I anc test budget far hp width
    have u := mul_nonpos_of_nonneg_of_nonpos (bounds (ge hp) s).1 z
    simp only [value,ask,ready,pow_zero,one_mul,zero_add,Nat.cast_one,seek]
    exact add_le_add (add_le_of_nonpos_right u) (mul_le_mul_of_nonneg_right (mono hp depth) he)
  | top w k => simpa only [value,Nat.cast_zero,zero_mul,add_zero] using
      Reserve.escape (W := w) hp he k
  | force w k c s full =>
    simpa only [value,Nat.cast_zero,zero_mul,add_zero,full,sub_self,one_mul,zero_add] using
      pop hp he w.property k c s

end
end Route1.Phase
