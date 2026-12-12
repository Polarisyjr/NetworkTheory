import M264_Publication

namespace Route1.TableLog
open Classical Finset EditSet Flat Publication
noncomputable section
variable {E U K : Type} [Fintype E] {m B n L : ℕ}
variable (R : Run E U K m B)

def removed (i) := gone (R.x i) (R.x (i+1))
def fresh (i) := added (R.x i) (R.x (i+1))
def sent (j : Fin m) := ∑ i ∈ range R.len, EditSet.count (removed R i) (R.cmd i).notify j
def returned (j : Fin m) := ∑ i ∈ range R.len, ((R.cmd i).leave j).card
def edits := ∑ i ∈ range R.len, ((removed R i).card+(fresh R i).card)
def output := (R.table 0).card + ∑ i ∈ range R.len, net (R.table i) (R.table (i+1))
def builds := ∑ i ∈ range R.len, build R i

theorem split : edits R = ∑ i ∈ range R.len, ∑ e, Projection.edit (R.x i e) (R.x (i+1) e) :=
  sum_congr rfl fun _ _ => charge _ _

theorem owner : ∑ j, sent R j ≤ edits R := by
  unfold sent edits
  rw [sum_comm]
  exact sum_le_sum fun _ _ => (single _ _).trans (Nat.le_add_right _ _)

theorem arrivals : ∑ i ∈ range R.len, incoming R i ≤ edits R + ∑ j, returned R j := by
  unfold edits returned
  rw [sum_comm (s := univ),← sum_add_distrib]
  exact sum_le_sum fun i _ => (reserve _ _ _).trans
    (Nat.add_le_add_right (Nat.le_add_left _ _) _)

-- No global owner, arrivals, output or refresh budget in this record.
structure Record (L : ℕ) where
  life : Fin m → Life L
  external : ∀ j, (life j).D = sent R j
  returns : ∀ j, (life j).moved = returned R j

def compile (n : ℕ) (P : Record R L) : Install n B L where
  u := (R.buffer R.len).card
  g := ∑ i ∈ range R.len, incoming R i
  f := builds R
  z := (R.table 0).card + ∑ i ∈ range R.len, births R i
  edits := edits R
  output := output R
  trace := Publication.trace R R.len le_rfl
  lifeCount := m
  lives := P.life
  owner := by simp_rw [P.external]; exact owner R
  arrivals := by simp_rw [P.returns]; exact arrivals R
  both := (Nat.le_add_right _ _).trans_eq (conservation R.table R.len)

theorem billed (P : Record R L) {k : ℕ} (scale : n ≤ 4*k*B) (space : B ≤ n) :
    output R ≤ 2*n+4*(L+1)*edits R ∧ n*(1+builds R) ≤ n+4*k*(L+1)*edits R :=
  local_cost (compile R n P) scale space

end
end Route1.TableLog
