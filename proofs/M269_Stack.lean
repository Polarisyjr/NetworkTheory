import M268_RowCost
import M189_Stopping

namespace Route1.Stack
open Classical Finset Channel RowCost PrefixWork
noncomputable section

-- D active rows. All positions i >= D may be filled by empty rows.
structure Chain (s K D k L d T : ℕ) where
  n : ℕ → ℕ
  buf : ℕ → ℕ
  j : ℕ → ℕ
  c : ℕ → ℕ
  rows : ∀ i, Row (n i) (buf i) L d (c i)
  pos : ∀ i < D, 1 ≤ n i
  wide : ∀ i < D, s ≤ n i
  logs : ∀ i < D, Tickets.Stream i (j i) K T c
  room : ∀ i < D, n i ≤ 2*s*j i
  shrink : ∀ i, i+1 < D → 2*(K+2)*n (i+1) ≤ n i
  small : ∀ i < D, buf i ≤ n i
  scan : ∀ i < D, n i ≤ 4*k*buf i
  top : 0 < D → inputs (rows 0) ≤ T
  wire : ∀ i, i+1 < D → Wire (rows i) (rows (i+1))

variable {s K D k L d T : ℕ} (C : Chain s K D k L d T)

def debit : ℕ → ℕ
  | 0 => T
  | i+1 => bill (C.rows i)

theorem matchRow (i) (hi : i < D) : inputs (C.rows i) ≤ debit C i := by
  cases i with
  | zero => exact C.top hi
  | succ i => exact route _ _ (C.wire i hi)

def plan : Plan s K D k L (factor d) T where
  n := C.n
  j := C.j
  c := C.c
  e := debit C
  w i := work (C.rows i)
  top := le_rfl
  pos := C.pos
  wide := C.wide
  logs := C.logs
  room := C.room
  shrink := C.shrink
  data i hi := ⟨layer (C.rows i) (C.small i hi) (C.scan i hi) (matchRow C i hi)⟩

def visits (i) := ∑ j, Epoch.probes (C.rows i j)

theorem incidents : (∑ i ∈ range D, visits C i) ≤ 2*(2*d-1)*units (plan C) := by
  refine (sum_le_sum fun i hi => probes (C.rows i) (matchRow C i (mem_range.mp hi))).trans ?_
  rw [← mul_sum,sum_add_distrib]
  apply Nat.mul_le_mul_left
  have a : (∑ i ∈ range D, debit C i) + debit C D =
      T + ∑ i ∈ range D, debit C (i+1) := by
    rw [← sum_range_succ, sum_range_succ']
    rw [add_comm]
    rfl
  change _ + Local.total C.n C.c D ≤ T + Local.total C.n C.c D +
    (∑ i ∈ range D, debit C (i+1)) + _
  omega

theorem total {E : Type} [Fintype E] {m r t : ℕ} (p : Physical E m r t)
    (a : Chain s K D k L d (funding p)) :
    units (plan a)+(∑ i ∈ range D, visits a i) ≤
      (1+2*(2*d-1))*envelope s K D k L (factor d) (pool m r t) := by
  rw [add_mul,one_mul]
  have h := physical p (plan a)
  exact Nat.add_le_add h ((incidents a).trans (Nat.mul_le_mul_left _ h))

end
end Route1.Stack
