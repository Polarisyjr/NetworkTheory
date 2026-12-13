import M223_BallPrefix
import M226_Bins

namespace Route1.ConeRecord
open Finset Classical ParentCuts Star Predecessors RootScale PartitionRow
noncomputable section
variable {V : Type} {p n m D H : ℕ} (G : Input V p) (T : Parent G.a G.b)
variable {N : Node V} (P : Parts N m)

def W := ∑ e, G.w e

def weightOK (N : Node V) := N.rank = 0 ∨ W G*2^N.rank ≤ volume G N
def price (P : Parts N m) (l : Fin m → ℕ) (i : Fin m) :=
  if i = P.mid then 0 else Bins.group N.rank (l i)

-- All comparisons can be checked on the parent graph before descending.
structure Local (D H : ℕ) where
  first : ∀ i, P.mid ≤ i
  r : ℝ
  low : N.R/3 ≤ r
  high : r ≤ N.R/2
  same : (P.child P.mid).o = N.o
  ball : ∀ v ∈ N.U, v ∈ (P.child P.mid).U ↔ N.dist v ≤ r
  cone : ∀ i, i ≠ P.mid → Search G (P.child i) N.dist (N.R/(4*D))
  bridge : ∀ i, i ≠ P.mid → Bridge G T P i
  level : Fin m → ℕ
  band : ∀ i, i ≠ P.mid → Bins.rank (W G) (level i) (part G P i)
  centerStop : N.R*bill G P P.mid ≤ 3*volume G N
  coneStop : ∀ i, i ≠ P.mid → N.R*bill G P i ≤
    16*(D:ℝ)*H*(Bins.group N.rank (level i)*part G P i)

variable {G T P}

theorem small (G : Input V p) (P : Parts N m) (i) : part G P i ≤ volume G N := by
  rw [← sumParts G P]
  exact single_le_sum (fun j _ => (mass G _).trans (Star.sub G P j)) (mem_univ i)

theorem ranks (pos : 0 < W G) (parent : Bins.rank (W G) N.rank (volume G N))
    (A : Local G T P D H) (ok : ∀ i, weightOK G (P.child i)) (i : Fin m) :
    price P A.level i+(P.child i).rank ≤ N.rank+1 := by
  have u := Star.sub G P i
  have t := small G P i
  unfold price
  split
  · rcases ok i with zero|low
    · omega
    have h := Bins.order pos low parent.2 (u.trans t)
    omega
  rename_i ne
  have band := A.band i ne
  have h := Bins.charge (Bins.order pos band.1 parent.2 t)
  rcases ok i with zero|low
  · omega
  have z := Bins.order pos low band.2 u
  omega

inductive Record (G : Input V p) (T : Parent G.a G.b) (n D H : ℕ) : Node V → Prop
  | leaf (N : Node V) (O : Order G N n) (one : ∀ v ∈ N.U, v = N.o)
      (zero : N.rank = 0) : Record G T n D H N
  | split {N : Node V} {m : ℕ} (O : Order G N n) (large : 0 < N.R)
      (rank : Bins.rank (W G) N.rank (volume G N))
      (P : Parts N m) (A : Local G T P D H)
      (kids : ∀ i, Record G T n D H (P.child i)) : Record G T n D H N

theorem convert (pos : 0 < W G) (data : Record G T n D H N) :
    Nonempty (Order G N n) ∧ weightOK G N ∧ Built G T D H N := by
  induction data with
  | leaf N O one zero => exact ⟨⟨O⟩,Or.inl zero,.leaf _ one O.label.zero⟩
  | @split N m O large rank P A _ ih =>
    have outer : ∃ i, i ≠ P.mid := by
      obtain ⟨v,hv,eq⟩ := O.label.far
      refine ⟨P.tag v,fun e => ?_⟩
      have h := (A.ball v hv).mp ((P.cell _ _).mpr ⟨hv,e⟩)
      linarith [A.high]
    have labels (i) : Labels G (P.child i) := (Classical.choice (ih i).1).label
    let a : Geometry G T P D :=
      ⟨A.r,A.low,A.high,A.same,A.ball,O.label.zero,labels,
        BallPrefix.central G O P A.r A.same A.ball,A.cone,A.bridge⟩
    refine ⟨⟨O⟩,Or.inr rank.1,.split P a outer (BallPrefix.distances G O)
      (price P A.level) (ranks pos rank A (fun i => (ih i).2.1)) ?_ (fun i => (ih i).2.2)⟩
    intro i
    by_cases h : i = P.mid
    · subst i
      simpa [price] using A.centerStop
    simpa [price,h] using A.coneStop i h

end
end Route1.ConeRecord
