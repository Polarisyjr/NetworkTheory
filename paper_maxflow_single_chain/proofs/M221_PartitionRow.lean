import M220_FirstSplit

namespace Route1.PartitionRow
open Finset Classical Star ParentCuts Routes Predecessors Stitch FirstSplit
noncomputable section
variable {V : Type} {p m : ℕ} (G : Input V p) (T : Parent G.a G.b)
variable (D H : ℕ)

-- All prices, ranks and normalized distances refer to the same MWU round.
-- No route lengths, recursive costs or depth bounds are supplied.
inductive Built : Node V → Prop
  | leaf (N : Node V) (one : ∀ v ∈ N.U, v = N.o) (zero : N.dist N.o = 0) : Built N
  | split {N : Node V} {n : ℕ} (P : Parts N n) (A : Geometry G T P D)
      (outer : ∃ i, i ≠ P.mid) (pos : ∀ v ∈ N.U, 0 ≤ N.dist v)
      (g : Fin n → ℕ)
      (rank : ∀ i, g i + (P.child i).rank ≤ N.rank+1)
      (stop : ∀ i, N.R*bill G P i ≤
        (if i=P.mid then 3*volume G N else 0) + 16*(D:ℝ)*H*(g i*part G P i))
      (children : ∀ i, Built (P.child i)) : Built N

variable {G T D H} {N : Node V}

def Bound (G : Input V p) (T : Parent G.a G.b) (D H k : ℕ) (N : Node V) :=
  Paths G T D k N ∧ ∃ u, valid G T N u ∧
    cost G N u ≤ Ranked.price D H k N.rank (volume G N)

theorem assemble (P : Parts N m) (A : Geometry G T P D) (g : Fin m → ℕ)
    (rank : ∀ i, g i + (P.child i).rank ≤ N.rank+1)
    (stop : ∀ i, N.R*bill G P i ≤
      (if i=P.mid then 3*volume G N else 0) + 16*(D:ℝ)*H*(g i*part G P i))
    (hd : 3 ≤ D) (k : ℕ) (rem : k+1 ≤ D)
    (child : ∀ i, Bound G T D H k (P.child i)) : Bound G T D H (k+1) N := by
  have path := Stitch.extend A hd rem (fun i => (child i).1)
  choose d ok price using fun i => (child i).2
  obtain ⟨u,works,bill⟩ := combine G T P path (by omega) rem d ok
  refine ⟨path,u,works,bill.trans ?_⟩
  rw [Nat.cast_add,Nat.cast_one]
  exact Ranked.recurse (fun i => volume G (P.child i)) (part G P)
    (fun i => ((P.child i).rank:ℝ)) (fun i => (g i:ℝ))
    (fun i => cost G (P.child i) (d i)) D H k N.rank _ _ (by positivity) (by positivity)
    (by positivity) (sumParts G P) (Star.sub G P)
    (fun i => Ranked.drop k N.rank _ _ _ _ (mass G _) (Star.sub G P i) (rank i))
    (Star.total G P g stop) price

theorem recur (path : Built G T D H N) (hd : 3 ≤ D)
    (k : ℕ) (rem : k ≤ D)
    (room : ∀ e, (3/4:ℝ)^k*N.R < length G.c G.w e) : Bound G T D H k N := by
  induction path generalizing k with
  | leaf N one zero =>
    have no (e) : ¬inside G N e := fun h => G.ne e ((one _ h.1).trans (one _ h.2).symm)
    refine ⟨single G T D k one zero,fun _ => 0,fun e h => (no e h).elim,?_⟩
    simp only [cost,entry,mul_zero,ite_self,sum_const_zero]
    unfold Ranked.price
    have := mass G N
    positivity
  | @split N n P A outer pos g rank stop _ ih =>
    cases k with
    | zero =>
      obtain ⟨i,ne⟩ := outer
      let B := A.bridge i ne
      have h := room B.e
      rw [pow_zero,one_mul] at h
      have z := pos B.a ((P.cell _ _).mp B.central).1
      have r := N.radius _ ((P.cell i _).mp (P.child i).root).1
      linarith [B.tight]
    | succ k =>
      apply assemble P A g rank stop hd k rem
      intro i
      have shrink : (P.child i).R ≤ 3*N.R/4 := by
        by_cases eq : i = P.mid
        · rw [eq]
          linarith [centerBound A,A.high,N.nonneg]
        exact (bounds A hd i eq).2.1
      apply ih i k (by omega)
      intro e
      have h := room e
      rw [pow_succ] at h
      linarith [mul_le_mul_of_nonneg_left shrink (show 0 ≤ (3/4:ℝ)^k by positivity)]

def factor (D H r : ℕ) : ℝ := 48*D+256*(D:ℝ)*H*(D+r)

theorem row (path : Built G T D H N) (hd : 3 ≤ D) (full : ∀ e, inside G N e)
    (room : ∀ e, (3/4:ℝ)^D*N.R < length G.c G.w e) :
    ∃ d, valid G T N d ∧ ∑ e, G.c e*d e ≤ factor D H N.rank*p*∑ e, G.w e := by
  obtain ⟨_,d,valid,b⟩ := recur path hd D le_rfl room
  rw [Star.all G N full,Ranked.root] at b
  refine ⟨d,valid,?_⟩
  simpa only [cost,entry,full,if_true,factor] using b

def build (path : Built G T D H N) (hd : 3 ≤ D) (full : ∀ e, inside G N e)
    (room : ∀ e, (3/4:ℝ)^D*N.R < length G.c G.w e) :
    Row V p G.c G.w (factor D H N.rank) where
  a := G.a
  b := G.b
  tree := ids T
  s := indicator T
  d := Classical.choose (row path hd full room)
  hc := G.pos
  hw := G.hw
  cut := fundamental T
  path e := (Classical.choose_spec (row path hd full room)).1 e (full e)
  bound := (Classical.choose_spec (row path hd full room)).2

end
end Route1.PartitionRow
