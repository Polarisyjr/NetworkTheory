import M186_Changes
import M187_Tickets

namespace Route1.PrefixWork
open Finset FlatChain Tickets

-- All top fees use one common normalization: two names per changed
-- cache, and four times the arc count per full read of the input.
def pool (m phases steps : ℕ) := 4*m*phases+68*steps

structure Physical (E : Type) [Fintype E] (m phases steps : ℕ) where
  α : ℝ
  pos : 0 < α
  small : α ≤ 1/256
  ticks : ℕ
  cap : ticks ≤ steps
  state : ℕ → E → Changes.State α
  edits : ℕ → E → ℕ
  cost : ℕ → E → ℝ
  initial : ∀ e, (state 0 e).A = (state 0 e).x
  moves : ∀ i < ticks, ∀ e, Changes.Step α (state i e) (state (i+1) e) (edits i e) (cost i e)
  mass : ∀ i < ticks, (∑ e, cost i e) ≤ 32*α
  reads : ℕ
  period : m*reads ≤ m*phases + ticks

variable {E : Type} [Fintype E] {m phases steps : ℕ}
def funding (p : Physical E m phases steps) :=
  4*m*p.reads + 2*(∑ t ∈ range p.ticks, ∑ e, p.edits t e)

theorem limit (p : Physical E m phases steps) :
    funding p ≤ pool m phases steps := by
  have a := Changes.changes p.pos p.small p.ticks p.state p.edits p.cost
    p.initial p.moves p.mass
  unfold funding pool
  rw [mul_assoc 4,mul_assoc 4 m phases]
  have := p.cap
  have := p.period
  omega

-- s = k P₀. Q L a is a table edit coefficient, not a work coefficient.
def initial (s K d T : ℕ) := T + 4*(K+1)*s*d*(1+4*d)*T
def envelope (s K d k L a T : ℕ) := (1+2*Q L a)^d*((k+1)*initial s K d T)

structure Plan (s K d k L a T : ℕ) where
  n : ℕ → ℕ
  j : ℕ → ℕ
  c : ℕ → ℕ
  e : ℕ → ℕ
  w : ℕ → ℕ
  top : e 0 ≤ T
  pos : ∀ i < d, 1 ≤ n i
  wide : ∀ i < d, s ≤ n i
  logs : ∀ i < d, Tickets.Stream i (j i) K T c
  room : ∀ i < d, n i ≤ 2*s*j i
  shrink : ∀ i, i+1 < d → 2*(K+2)*n (i+1) ≤ n i
  data : ∀ i < d, Nonempty (Layer (n i) (c i) k L a (e i) (e (i+1)) (w i))

variable {s K d k L a T : ℕ}
theorem installs (p : Plan s K d k L a T) :
    T + Local.total p.n p.c d ≤ initial s K d T := by
  cases d with
  | zero => simp [initial,Local.total]
  | succ d =>
    let b (i : ℕ) := if hi : i < d+1 then (p.logs i hi).normal else 0
    have count (i) (hi : i ≤ d) : p.c i ≤ (K+1)*(b i + ∑ u ∈ range i, p.c u) := by
      let h := p.logs i (Nat.lt_succ_of_le hi)
      simpa only [b,dif_pos (Nat.lt_succ_of_le hi)] using Tickets.installs h.events p.c h.above
    have charge (i) (hi : i ≤ d) : p.j i * b i ≤ (1+4*i)*T := by
      simpa only [b,dif_pos (Nat.lt_succ_of_le hi)] using tickets (p.logs i (Nat.lt_succ_of_le hi))
    have h := Local.windows p.n p.c b p.j K d s T
      (fun i hi => p.shrink i (by omega)) count
      (fun i hi => p.room i (by omega)) charge
    apply Nat.add_le_add_left
    exact h.trans (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ (by omega)))

theorem monotone (s K d : ℕ) {r t : ℕ} (le : r ≤ t) :
    initial s K d r ≤ initial s K d t :=
  Nat.add_le_add le (Nat.mul_le_mul_left _ le)

-- Covers the forest sizes, every incoming edit including the top,
-- all local table work, and the number of suffix installations.
def units (p : Plan s K d k L a T) :=
  T + Local.total p.n p.c d + (∑ i ∈ range d, p.e (i+1)) + ∑ i ∈ range d, p.w i

theorem ceiling (p : Plan s K d k L a T) {U : ℕ} (hu : T ≤ U) :
    units p ≤ envelope s K d k L a U := by
  have room := (installs p).trans (monotone s K d hu)
  have top := (Nat.add_le_add_right p.top _).trans room
  apply le_trans _ (FlatChain.scale p.n p.c p.e p.w k L a _ d top p.data)
  unfold units paid
  apply Nat.add_le_add_right
  exact (Nat.add_le_add_right room _).trans
    (Nat.le_mul_of_pos_left _ (Nat.succ_pos k))

theorem decisions (p : Plan s K d k L a T) :
    (∑ i ∈ range d, p.c i) ≤ Local.total p.n p.c d := by
  exact sum_le_sum fun i hi => Nat.le_mul_of_pos_left _ (p.pos i (mem_range.mp hi))

theorem frequency (p : Plan s K d k L a T) {U : ℕ} (hu : T ≤ U) :
    (∑ i ∈ range d, p.c i) ≤ initial s K d U / max 1 s := by
  rw [Nat.le_div_iff_mul_le (by omega : 0 < max 1 s),mul_comm,mul_sum]
  have z := (installs p).trans (monotone s K d hu)
  apply le_trans _ ((Nat.le_add_left _ _).trans z)
  exact sum_le_sum fun i hi => Nat.mul_le_mul_right _ (max_le
    (p.pos i (mem_range.mp hi)) (p.wide i (mem_range.mp hi)))

theorem physical (p : Physical E m phases steps)
    (q : Plan s K d k L a (funding p)) :
    units q ≤ envelope s K d k L a (pool m phases steps) :=
  ceiling q (limit p)

end Route1.PrefixWork
