import M216_ParentCuts
import M113_Cones

namespace Route1.Star
open Finset Classical Routes ParentCuts
noncomputable section
variable {V : Type} {p m : ℕ}

structure Input (V : Type) (p : ℕ) where
  a : Fin p → V
  b : Fin p → V
  c : Fin p → ℝ
  w : Fin p → ℝ
  pos : ∀ e, 0 < c e
  hw : ∀ e, 0 ≤ w e
  ne : ∀ e, a e ≠ b e

structure Node (V : Type) where
  U : Set V
  o : V
  root : o ∈ U
  dist : V → ℝ
  R : ℝ
  nonneg : 0 ≤ R
  radius : ∀ v ∈ U, dist v ≤ R
  rank : ℕ

structure Parts (N : Node V) (m : ℕ) where
  tag : V → Fin m
  child : Fin m → Node V
  cell : ∀ i v, v ∈ (child i).U ↔ v ∈ N.U ∧ tag v = i
  mid : Fin m

variable (G : Input V p) {N : Node V} (P : Parts N m)

def weight (e : Fin p) := (p:ℝ)*G.w e+∑ f, G.w f
def inside (N : Node V) (e : Fin p) := G.a e ∈ N.U ∧ G.b e ∈ N.U
def item (N : Node V) (e : Fin p) := if inside G N e then weight G e else 0
def volume (N : Node V) := ∑ e, 2*item G N e
def share (i : Fin m) (e : Fin p) :=
  (if P.tag (G.a e) = i then item G N e else 0) +
  (if P.tag (G.b e) = i then item G N e else 0)
def part (i : Fin m) := ∑ e, share G P i e

theorem nonneg (N : Node V) (e : Fin p) : 0 ≤ item G N e := by
  unfold item weight
  split
  · exact add_nonneg (mul_nonneg (by positivity) (G.hw e)) (sum_nonneg fun i _ => G.hw i)
  exact le_rfl

theorem mass (N : Node V) : 0 ≤ volume G N :=
  sum_nonneg fun e _ => mul_nonneg (by norm_num) (nonneg G N e)

theorem all (N : Node V) (full : ∀ e, inside G N e) :
    volume G N = 4*p*∑ f, G.w f := by
  simp only [volume,item,full,if_true,weight,← mul_sum,
    sum_add_distrib,sum_const,nsmul_eq_mul,card_univ,Fintype.card_fin]
  ring

theorem sumParts : ∑ i, part G P i = volume G N := by
  unfold part
  rw [sum_comm]
  apply sum_congr rfl
  intro e _
  simp [share,sum_add_distrib,two_mul]

theorem sub (i : Fin m) : volume G (P.child i) ≤ part G P i := by
  apply sum_le_sum
  intro e _
  by_cases h : inside G (P.child i) e
  · obtain ⟨a,b⟩ := h
    obtain ⟨a',x⟩ := (P.cell _ _).mp a
    obtain ⟨b',y⟩ := (P.cell _ _).mp b
    simp only [share,x,y,if_true,item,inside,a,b,a',b',and_self,two_mul]
    exact le_rfl
  have u := nonneg G N e
  rw [item,if_neg h, mul_zero]
  unfold share
  split_ifs <;> linarith

-- A crossing is billed to the earliest part that contains an endpoint.
def apart (e : Fin p) := inside G N e ∧ P.tag (G.a e) ≠ P.tag (G.b e)
def cap (e : Fin p) := if apart G P e then G.c e else 0
def bill (i : Fin m) := ∑ e, if min (P.tag (G.a e)) (P.tag (G.b e)) = i
  then cap G P e else 0

theorem first : ∑ i, bill G P i = ∑ e, cap G P e := by
  unfold bill
  rw [sum_comm]
  simp

theorem total {D H : ℝ} (g : Fin m → ℕ)
    (stop : ∀ i, N.R*bill G P i ≤
      (if i=P.mid then 3*volume G N else 0) + 16*D*H*(g i*part G P i)) :
    4*N.R*(∑ e, cap G P e) ≤ 12*volume G N+64*D*H*∑ i, g i*part G P i := by
  have h := sum_le_sum (s := univ) fun i _ => stop i
  rw [sum_add_distrib,← mul_sum,← mul_sum,first] at h
  simp only [sum_ite_eq',mem_univ,if_true] at h
  linarith

end
end Route1.Star
