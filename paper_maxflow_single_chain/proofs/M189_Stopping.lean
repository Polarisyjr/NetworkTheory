import M188_PrefixWork
import M159_Windows
import M150_Trial

namespace Route1.Stopping
open PrefixWork Attempt Finset Bank

variable {E V : Type} [Fintype E] [Fintype V]
variable {m r t s K d k L a : ℕ}

-- Prices for preprocessing/reads, tree constructions, table traffic,
-- decisions (including the terminal solver), and individual reports.
structure Rates where
  base : ℝ
  forest : ℝ
  table : ℝ
  test : ℝ
  hit : ℝ
  b0 : 0 ≤ base
  f0 : 0 ≤ forest
  g0 : 0 ≤ table
  t0 : 0 ≤ test
  h0 : 0 ≤ hit

noncomputable def fixed (R : Rates) (m r t s K d k L a : ℕ) :=
  let U := pool m r t
  let I := initial s K d U
  R.base*U + R.forest*I + R.table*envelope s K d k L a U +
    R.test*(1+t+r+((I / max 1 s : ℕ):ℝ))

-- Each cost is cumulative from the initial empty state. This lets the
-- data structures pay amortized costs even for a partial operation.
structure Charges (R : Rates) (m r t s K d k L a : ℕ) (E : Type) [Fintype E] where
  p : Physical E m r t
  q : Plan s K d k L a (funding p)
  queries : ℕ
  covered : queries ≤ 1+p.ticks+r+∑ i ∈ range d, q.c i
  startup : ℝ
  trees : ℝ
  tables : ℝ
  decisions : ℝ
  init : startup ≤ R.base*(4*m*p.reads+64*p.ticks : ℕ)
  install : trees ≤ R.forest*Local.total q.n q.c d
  transmit : tables ≤ R.table*units q
  decide : decisions ≤ R.test*queries

variable {R : Rates}

theorem bounded (u : Charges R m r t s K d k L a E) :
    u.startup + u.trees + u.tables + u.decisions ≤ fixed R m r t s K d k L a := by
  have up := (installs u.q).trans (monotone s K d (limit u.p))
  have forest := (Nat.le_add_left _ _).trans up
  have query : u.queries ≤ 1+t+r+initial s K d (pool m r t) / max 1 s :=
    u.covered.trans (Nat.add_le_add (Nat.add_le_add_right (Nat.add_le_add_left u.p.cap _) _)
      (frequency u.q (limit u.p)))
  have setup : 4*m*u.p.reads+64*u.p.ticks ≤ pool m r t := by
    unfold pool
    rw [mul_assoc 4,mul_assoc 4 m r]
    have := u.p.period
    have := u.p.cap
    omega
  apply add_le_add
  · apply add_le_add
    · exact add_le_add (u.init.trans (mul_le_mul_of_nonneg_left (Nat.cast_le.mpr setup) R.b0))
        (u.install.trans (mul_le_mul_of_nonneg_left (Nat.cast_le.mpr forest) R.f0))
    · exact u.transmit.trans (mul_le_mul_of_nonneg_left
        (Nat.cast_le.mpr (physical u.p u.q)) R.g0)
  exact u.decide.trans (mul_le_mul_of_nonneg_left (by exact_mod_cast query) R.t0)

-- Stop immediately before using a bad object. The actual computation
-- can fail to notice a bad object and continue up to the hard cap.
structure Stop (R : Rates) (m r t s K d k L a : ℕ) (E : Type) [Fintype E]
    (cap hits timeout work broken : ℝ) extends Charges R m r t s K d k L a E where
  before : ℝ
  charge : before ≤ startup+trees+tables+decisions+R.hit*hits
  timer : cap*timeout ≤ before
  after : work ≤ before + cap*broken

variable {n h N : ℕ} {P e cap static fault : ℝ}

theorem once (z : Trial n)
    (pc : 0 < cap) (hp : 0 ≤ P) (he : 0 ≤ e)
    (parts : ∀ i, Stop R m r t s K d k L a E cap (z.stopped i)
      (z.timeout i) (z.work i) (z.broken i))
    (reports : WindowBudget.History h t (fun _ => 0) (mean z z.stopped))
    (samples : Ledger static fault)
    (v : Fin r → ℝ) (stages : ∀ i, TrialBound.Mix V E P e d N (v i))
    (cover : mean z z.broken ≤ fault + ∑ i, v i)
    (rare : cap*(static + r*((N+1 : ℝ)*fee (1+2*P) d*e)) ≤ 1)
    (large : 16 ≤ cap)
    (isolate : mean z z.tie ≤ 1/8)
    (sum : ∑ i, z.w i = 1)
    (room : 16*(fixed R m r t s K d k L a + R.hit*(128*(h:ℝ)^2*t)) ≤ cap) :
    mean z z.retry ≤ 1/4 ∧
    mean z z.work ≤ fixed R m r t s K d k L a + R.hit*(128*(h:ℝ)^2*t) + 1 := by
  have price (i) : (parts i).before ≤ fixed R m r t s K d k L a + R.hit*z.stopped i :=
    (parts i).charge.trans (add_le_add (bounded (parts i).toCharges) le_rfl)
  exact TrialBound.once z pc R.h0 hp he (WindowBudget.run_all reports) samples v stages
    cover rare large isolate (fun i => (parts i).timer.trans (price i))
    (fun i => (parts i).after.trans (add_le_add (price i) le_rfl)) sum room

end Route1.Stopping
