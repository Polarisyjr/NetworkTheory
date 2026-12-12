import M227_ConeRecord

namespace Route1.CertifiedRow
open Finset Classical ParentCuts Star Routes ConeRecord PartitionRow
noncomputable section
variable {V : Type} {p n b H r : ℕ} {G : Input V p}

structure Entry (G : Input V p) (n b H r : ℕ) where
  T : Parent G.a G.b
  root : Node V
  full : ∀ e, inside G root e
  data : Record G T n (4*b) H root
  label : root.rank = r
  lo : ℝ
  hi : ℝ
  pos : 0 < lo
  top : 0 < hi
  range : ∀ e, lo ≤ G.c e ∧ G.c e ≤ hi
  bits : (n:ℝ)*(p+1)*hi < 2^b*lo
  big : 0 < b
  weights : 0 < W G

variable (A : Entry G n b H r)

def cost (e : Fin p) := Routes.load G.a G.b (indicator A.T) G.c e
def keep (t : ℝ) (e : Fin p) := if t*G.c e < cost A e then 0 else cost A e / G.c e

theorem certify :
    ∃ row : Row V p G.c G.w (factor (4*b) H r),
      (∀ e, raw row e = cost A e / G.c e) ∧
      (∀ t e, truncated row t e = keep A t e) := by
  obtain ⟨⟨O⟩,_,path⟩ := ConeRecord.convert A.weights A.data
  have hd : 3 ≤ 4*b := by have := A.big; omega
  have room := RootScale.room G A.root O A.lo A.hi A.pos A.top A.range A.weights A.bits
  obtain ⟨d,valid,bill⟩ := row path hd A.full room
  rw [A.label] at bill
  let R : Row V p G.c G.w (factor (4*b) H r) :=
    ⟨G.a,G.b,ids A.T,indicator A.T,d,G.pos,G.hw,fundamental A.T,
      fun e => valid e (A.full e),bill⟩
  have eq (e) : raw R e = cost A e/G.c e := rfl
  refine ⟨R,eq,fun t e => ?_⟩
  simp only [truncated,eq,keep,lt_div_iff₀ (G.pos e)]

theorem exceptions {t : ℝ} (ht : 0 < t) (j : ℕ)
    (cap : (p:ℝ)*factor (4*b) H r ≤ j*t) :
    ((univ.filter (fun e => t*G.c e < cost A e)).card:ℝ) ≤ j := by
  obtain ⟨R,raw,_⟩ := certify A
  have h := Routes.exceptions R j ht A.weights cap
  simpa only [raw,lt_div_iff₀ (G.pos _)] using h

theorem account (hp : 0 < p) (t : ℝ) :
    (∀ e, 0 ≤ keep A t e) ∧
    (∑ e, G.w e*keep A t e) ≤ factor (4*b) H r*∑ e, G.w e := by
  obtain ⟨R,_,eq⟩ := certify A
  simp_rw [← eq]
  refine ⟨?_,row_bound R hp t⟩
  intro e
  unfold truncated
  split
  · exact le_rfl
  exact Routes.positive R e

end
end Route1.CertifiedRow
