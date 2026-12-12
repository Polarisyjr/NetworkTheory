import M273_TableWork
import M274_TopFeed

namespace Route1.Transmit
open Classical Finset Stack TableWork PrefixWork Stopping
noncomputable section
variable {E : Type} [Fintype E] {m r t s K D k L d P : ℕ}

-- Build the stack only after charging each top arrival to a cache edit.
structure Source (p : Physical E m r t) (s K D k L d : ℕ) where
  n : ℕ → ℕ
  buf : ℕ → ℕ
  j : ℕ → ℕ
  c : ℕ → ℕ
  rows : ∀ i, Channel.Row (n i) (buf i) L d (c i)
  pos : ∀ i < D, 1 ≤ n i
  wide : ∀ i < D, s ≤ n i
  logs : ∀ i < D, Tickets.Stream i (j i) K (funding p) c
  room : ∀ i < D, n i ≤ 2*s*j i
  shrink : ∀ i, i+1 < D → 2*(K+2)*n (i+1) ≤ n i
  small : ∀ i < D, buf i ≤ n i
  scan : ∀ i < D, n i ≤ 4*k*buf i
  top : 0 < D → TopFeed.Source p (rows 0)
  wire : ∀ i, i+1 < D → Channel.Wire (rows i) (rows (i+1))

variable {p : Physical E m r t} (u : Source p s K D k L d)

def chain : Chain s K D k L d (funding p) where
  n := u.n
  buf := u.buf
  j := u.j
  c := u.c
  rows := u.rows
  pos := u.pos
  wide := u.wide
  logs := u.logs
  room := u.room
  shrink := u.shrink
  small := u.small
  scan := u.scan
  top h := TopFeed.bound p _ (u.top h)
  wire := u.wire

def steps (F : Books (chain u)) :=
  units (plan (chain u)) + (∑ i ∈ range D, visits (chain u) i) + extra (chain u) F

theorem covered (F : Books (chain u))
    (bound : ∀ i < D, ∀ j l, Ownership.rate ((F i j).blocks l) ≤ P) :
    steps u F ≤ mult P L d*units (plan (chain u)) := by
  unfold mult steps
  rw [add_mul,add_mul,one_mul]
  exact Nat.add_le_add (Nat.add_le_add_left (incidents _) _) (extras _ _ bound)

-- Price one table operation by rate. The fixed table price is paid on
-- the old units, with the extra factor applied once to the whole chain.
structure Bill (R : Rates) (P : ℕ) where
  blocks : Books (chain u)
  bound : ∀ i < D, ∀ j l, Ownership.rate ((blocks i j).blocks l) ≤ P
  rate : ℝ
  pos : 0 ≤ rate
  price : rate*mult P L d ≤ R.table
  queries : ℕ
  calls : queries ≤ 1+p.ticks+r+∑ i ∈ range D, u.c i
  startup : ℝ
  trees : ℝ
  tables : ℝ
  decisions : ℝ
  init : startup ≤ R.base*(4*m*p.reads+64*p.ticks : ℕ)
  install : trees ≤ R.forest*Local.total u.n u.c D
  actions : tables ≤ rate*steps u blocks
  decide : decisions ≤ R.test*queries

variable {R : Rates} (a : Bill u R P)

theorem transmit : a.tables ≤ R.table*units (plan (chain u)) := by
  have h : (steps u a.blocks:ℝ) ≤ (mult P L d:ℝ)*units (plan (chain u)) := by
    exact_mod_cast covered u a.blocks a.bound
  refine a.actions.trans ((mul_le_mul_of_nonneg_left h a.pos).trans ?_)
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right a.price (by positivity)

def charge : Charges R m r t s K D k L (RowCost.factor d) E where
  p := p
  q := plan (chain u)
  queries := a.queries
  covered := a.calls
  startup := a.startup
  trees := a.trees
  tables := a.tables
  decisions := a.decisions
  init := a.init
  install := a.install
  transmit := transmit u a
  decide := a.decide

theorem fixedBill : a.startup + a.trees + a.tables + a.decisions ≤
    fixed R m r t s K D k L (RowCost.factor d) :=
  bounded (charge u a)

end
end Route1.Transmit
