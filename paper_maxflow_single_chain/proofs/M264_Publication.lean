import M263_EditSet

namespace Route1.Publication
open Classical Finset EditSet Flat
noncomputable section
variable {E U K : Type} [Fintype E] {m B : ℕ}

structure Batch (E : Type) (m : ℕ) where
  notify : E → Option (Fin m)
  leave : Fin m → Finset E
  refresh : Bool

def pool (b : Batch E m) (x y : E → Option U) :=
  added x y ∪ univ.biUnion b.leave

-- Use all releases, including those cancelled within the same batch.
theorem reserve (b : Batch E m) (x y : E → Option U) :
    (pool b x y).card ≤ (added x y).card + ∑ j, (b.leave j).card :=
  card_union_le _ _ |>.trans (Nat.add_le_add_left (released _) _)

-- The initial table and every replacement are sized separately. A keep
-- may publish only old names and new buffer names. The actual names may
-- carry creation time, independent of the input address.
structure Step (B : ℕ) (b : Batch E m) (x y : E → Option U)
    (u v : Finset E) (s t : Finset K) : Prop where
  keep : b.refresh = false →
    v ⊆ u ∪ pool b x y ∧ v.card ≤ B ∧ ∃ key : E → K, t ⊆ s ∪ (pool b x y).image key
  fresh : b.refresh = true →
    B ≤ u.card + (pool b x y).card ∧ v = ∅ ∧ t.card ≤ B

theorem next {b : Batch E m} {x y : E → Option U} {u v : Finset E} {s t : Finset K}
    {g f z : ℕ} (h : Step B b x y u v s t) (past : Trace B u.card g f z) :
    Trace B v.card (g+(pool b x y).card) (f+if b.refresh then 1 else 0) (z+(t \ s).card) := by
  cases eq : b.refresh
  · obtain ⟨sub,room,key,old⟩ := h.keep eq
    simp only [Bool.false_eq_true,if_false,add_zero]
    refine .keep past _ _ _ ((card_le_card sub).trans (card_union_le _ _)) room ?_
    have inc : t \ s ⊆ (pool b x y).image key := by
      intro i hi
      obtain ⟨a,c⟩ := mem_sdiff.mp hi
      exact (mem_union.mp (old a)).resolve_left c
    exact (card_le_card inc).trans card_image_le
  obtain ⟨full,rfl,small⟩ := h.fresh eq
  rw [if_pos rfl,card_empty]
  exact .rebuild past _ _ full ((card_le_card sdiff_subset).trans small)

structure Run (E U K : Type) [Fintype E] (m B : ℕ) where
  x : ℕ → E → Option U
  buffer : ℕ → Finset E
  table : ℕ → Finset K
  cmd : ℕ → Batch E m
  len : ℕ
  empty : buffer 0 = ∅
  first : (table 0).card ≤ B
  ok : ∀ i < len, Step B (cmd i) (x i) (x (i+1)) (buffer i) (buffer (i+1)) (table i) (table (i+1))

variable (R : Run E U K m B)

def incoming (i) := (pool (R.cmd i) (R.x i) (R.x (i+1))).card
def build (i : ℕ) : ℕ := if (R.cmd i).refresh then 1 else 0
def births (i) := (R.table (i+1) \ R.table i).card

theorem trace (t) (atMost : t ≤ R.len) :
    Trace B (R.buffer t).card (∑ i ∈ range t, incoming R i) (∑ i ∈ range t, build R i)
      ((R.table 0).card + ∑ i ∈ range t, births R i) := by
  induction t with
  | zero => simpa [R.empty] using (Trace.start R.first)
  | succ t ih =>
    simp only [sum_range_succ,← add_assoc]
    exact next (R.ok t atMost) (ih (by omega))

end
end Route1.Publication
