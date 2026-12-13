import M126_Local
import M153_FlatChain

namespace Route1.Tickets
open Finset

-- A batch reaching level i has not overflowed anywhere above i.
structure Batch (i t : ℕ) where
  old : ℕ → ℕ
  fresh : ℕ → ℕ
  first : old 0 ≤ t
  fixed : fresh 0 = 0
  contract : ∀ u < i, old (u+1) ≤ old u
  extra : ∀ u < i, fresh (u+1) ≤ fresh u + 4*old u

variable {i t j K T A B C u r : ℕ}

def size (x : Batch i t) := x.old i + x.fresh i

theorem forward (x : Batch i t) : size x ≤ (1+4*i)*t := by
  have h := Local.requests x.old x.fresh t i x.first x.fixed x.contract x.extra
  rw [add_mul,one_mul]
  exact Nat.add_le_add h.1 h.2

-- T is charged at the top only. A counts installations inherited from
-- the parent; B starts a normal suffix here. C includes redraws.
-- u and r are current window usage and failure counter.
inductive Log (i j K : ℕ) : ℕ → ℕ → ℕ → ℕ → ℕ → ℕ → Prop
  | empty : Log i j K 0 0 0 0 0 0
  | read {T A B C u r} (h : Log i j K T A B C u r) (first : i = 0)
      (fee : ℕ) (paid : j ≤ fee) : Log i j K (T+fee) A (B+1) (C+1) 0 0
  | parent {T A B C u r} (h : Log i j K T A B C u r) :
      Log i j K T (A+1) B (C+1) 0 0
  | accept {T A B C u r t} (h : Log i j K T A B C u r) (x : Batch i t)
      (fit : u + size x ≤ j) :
      Log i j K (T+t) A B C (u+size x) r
  | spill {T A B C u r t} (h : Log i j K T A B C u r) (x : Batch i t)
      (full : j < u + size x) :
      Log i j K (T+t) A (B+1) (C+1) 0 0
  | redraw {T A B C u r} (h : Log i j K T A B C u r)
      (live : 0 < C) (coin : r < K) :
      Log i j K T A B (C+1) 0 (r+1)

theorem ordinary (h : Log i j K T A B C u r) :
    j*B + u ≤ (1+4*i)*T := by
  induction h with
  | empty => simp
  | read _ first fee paid ih =>
    subst i
    simp only [Nat.mul_zero,add_zero,one_mul,Nat.mul_succ] at *
    omega
  | parent _ ih => omega
  | accept _ x _ ih => rw [Nat.mul_add]; have := forward x; omega
  | spill _ x _ ih => rw [Nat.mul_add (1+4*i),Nat.mul_succ]; have := forward x; omega
  | redraw _ _ _ ih => omega

theorem counters (h : Log i j K T A B C u r) :
    r ≤ K ∧ (C = 0 ∨ C+K ≤ (K+1)*(B+A)+r) := by
  induction h with
  | empty => simp
  | read _ _ _ _ ih =>
    rw [show ∀ a b : ℕ, (K+1)*(a+1+b) = (K+1)*(a+b+1) by intros; ring,Nat.mul_succ]
    omega
  | parent _ ih => rw [show ∀ a b : ℕ, (K+1)*(a+(b+1)) = (K+1)*(a+b+1) by intros; ring,Nat.mul_succ]; omega
  | accept _ _ _ ih => exact ih
  | spill _ _ _ ih =>
    rw [show ∀ a b : ℕ, (K+1)*(a+1+b) = (K+1)*(a+b+1) by intros; ring,Nat.mul_succ]
    omega
  | redraw _ _ _ ih => omega

theorem installs (h : Log i j K T A B C u r) (c : ℕ → ℕ)
    (parent : A ≤ ∑ a ∈ range i, c a) :
    C ≤ (K+1)*(B+∑ a ∈ range i, c a) := by
  have := counters h
  exact le_trans (by omega : C ≤ (K+1)*(B+A))
    (Nat.mul_le_mul_left _ (Nat.add_le_add_left parent B))

-- Common bound, even for a layer never reached or interrupted mid-build.
structure Stream (i j K total : ℕ) (c : ℕ → ℕ) where
  charged : ℕ
  inherited : ℕ
  normal : ℕ
  window : ℕ
  coin : ℕ
  events : Log i j K charged inherited normal (c i) window coin
  source : charged ≤ total
  above : inherited ≤ ∑ a ∈ range i, c a

theorem tickets {c : ℕ → ℕ} (s : Stream i j K T c) :
    j*s.normal ≤ (1+4*i)*T :=
  (Nat.le_add_right _ s.window).trans ((ordinary s.events).trans (Nat.mul_le_mul_left _ s.source))

end Route1.Tickets
