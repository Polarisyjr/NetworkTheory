import M265_TableLog

namespace Route1.Epoch
open Classical Finset Publication TableLog Projection
noncomputable section
variable {n B L d : ℕ}

-- Vertex/arc addresses are local natural numbers. One fixed-weight
-- lifetime per input identity, including edges hidden inside a root.
structure Snapshot (n B L d : ℕ) where
  ids : ℕ
  blocks : ℕ
  run : Run (Fin ids) (ℕ × ℕ) ℕ blocks B
  book : Record run L
  edge : Fin ids → Projection.Life ℕ
  rep : ℕ → ℕ → ℕ
  initial : (univ.filter fun j => (edge j).first = 0).card ≤ n
  existsAt : ∀ j, (edge j).first ≤ run.len
  stop : ∀ j, (edge j).first < (edge j).stop
  projected : ∀ i ≤ run.len, ∀ j, run.x i j = atTime (edge j) rep i
  size : ℕ → ℕ → ℕ
  start : ∀ v, size v 0 < 2^d
  positive : ∀ v i, i ≤ ∑ j ∈ range run.len, change rep v j → 1 ≤ size v i
  half : ∀ v i, 2*(i+1) ≤ ∑ j ∈ range run.len, change rep v j →
    2*size v (2*(i+1)) ≤ size v (2*i)

variable (s : Snapshot n B L d)

def alive (t : ℕ) := univ.filter fun j => (s.edge j).first ≤ t ∧ t < (s.edge j).stop
def intake (t) := EditSet.net (alive s t) (alive s (t+1))
def volume := ∑ t ∈ range s.run.len, intake s t

theorem born : s.ids ≤ n + volume s := by
  have each (j : Fin s.ids) :
      1 ≤ (if (s.edge j).first = 0 then 1 else 0) +
        ∑ i ∈ range s.run.len, if j ∈ alive s (i+1) \ alive s i then 1 else 0 := by
    by_cases h : (s.edge j).first = 0
    · rw [if_pos h]; omega
    obtain ⟨i,hi⟩ := Nat.exists_eq_succ_of_ne_zero h
    have ok : i ∈ range s.run.len := mem_range.mpr (by have := s.existsAt j; omega)
    have a : j ∈ alive s (i+1) \ alive s i := by
      have t := s.stop j
      simp [alive,hi] at *
      omega
    apply le_trans _ (Nat.le_add_left _ _)
    apply le_trans _ (single_le_sum (f := fun k => if j ∈ alive s (k+1) \ alive s k then 1 else 0)
      (fun _ _ => Nat.zero_le _) ok)
    simp [a]
  have z := sum_le_sum (s := univ) fun j _ => each j
  rw [sum_add_distrib,sum_comm (s := univ)] at z
  simp only [sum_const,card_univ,Fintype.card_fin,smul_eq_mul,mul_one] at z
  refine z.trans (Nat.add_le_add ?_ (sum_le_sum ?_))
  · simpa only [card_filter] using s.initial
  intro i _
  unfold intake EditSet.net
  simp only [sum_boole,filter_mem_eq_inter,univ_inter,Nat.cast_id]
  refine le_trans ?_ (Nat.le_add_left _ _)
  apply card_le_card
  intro x h
  exact (@Finset.mem_sdiff _ (fun a b => propDecidable (a = b)) _ _ _).mpr (mem_sdiff.mp h)

theorem cap (v : ℕ) : ∑ j ∈ range s.run.len, change s.rep v j ≤ 2*d-1 :=
  cap_from_pairs _ _ d v (s.size v) (s.start v) (s.positive v) (s.half v)

theorem project : edits s.run ≤ (2+4*(2*d-1))*(n+volume s) := by
  rw [TableLog.split]
  have eq : (∑ i ∈ range s.run.len, ∑ j, edit (s.run.x i j) (s.run.x (i+1) j)) =
      ∑ i ∈ range s.run.len, ∑ j,
        edit (atTime (s.edge j) s.rep i) (atTime (s.edge j) s.rep (i+1)) := by
    refine sum_congr rfl fun i hi => sum_congr rfl fun j _ => ?_
    have h := mem_range.mp hi
    rw [s.projected i h.le,s.projected (i+1) h]
  rw [eq]
  exact (switches s.edge s.rep _ _ (cap s)).trans
    (Nat.mul_le_mul_left _ (by simpa using born s))

def probes := ∑ i ∈ range s.run.len, ∑ j, (change s.rep (s.edge j).u i + change s.rep (s.edge j).v i)

theorem touch : probes s ≤ 2*(2*d-1)*(n+volume s) :=
  (visits s.edge s.rep _ _ (cap s)).trans (Nat.mul_le_mul_left _ (by simpa using born s))

end
end Route1.Epoch
