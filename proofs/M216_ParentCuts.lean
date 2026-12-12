import M145_Forest
import M161_Routes

namespace Route1.ParentCuts
open Classical Forest Coarea Routes
noncomputable section
variable {V : Type} {p : ℕ}

def joins (a b x y : V) := (a = x ∧ b = y) ∨ (a = y ∧ b = x)

structure Parent (a b : Fin p → V) where
  F : Layer V
  id : V → Fin p
  link : ∀ v, F.par v ≠ v → joins (a (id v)) (b (id v)) v (F.par v)

variable {a b : Fin p → V} (P : Parent a b)

def ids := {f | ∃ v, P.F.par v ≠ v ∧ P.id v = f}
def indicator (f : Fin p) (x : V) :=
  if h : f ∈ ids P then ind (side P.F (Classical.choose h)) x else 0

theorem unique (x y : V) (hx : P.F.par x ≠ x) (hy : P.F.par y ≠ y)
    (eq : P.id x = P.id y) : x = y := by
  have u := P.link x hx
  rw [eq] at u
  have v := P.link y hy
  have s := P.F.descend x hx
  have t := P.F.descend y hy
  rcases u with ⟨l,r⟩|⟨l,r⟩ <;> rcases v with ⟨i,j⟩|⟨i,j⟩
  · exact l.symm.trans i
  · rw [r.symm.trans j] at s
    rw [i.symm.trans l] at t
    omega
  · rw [l.symm.trans i] at s
    rw [j.symm.trans r] at t
    omega
  · exact r.symm.trans j

theorem slot (v : V) (h : P.F.par v ≠ v) :
    indicator P (P.id v) = ind (side P.F v) := by
  have ok : P.id v ∈ ids P := ⟨v,h,rfl⟩
  have a := Classical.choose_spec ok
  have eq := unique P _ _ a.1 h a.2
  funext x
  unfold indicator
  rw [dif_pos ok,eq]

theorem identity (f : Fin p) (hf : f ∈ ids P) (j : Fin p) :
    |indicator P j (a f)-indicator P j (b f)| = if j=f then 1 else 0 := by
  obtain ⟨v,h,rfl⟩ := hf
  by_cases e : j ∈ ids P
  · obtain ⟨x,k,rfl⟩ := e
    rw [slot P x k]
    have z : P.id x = P.id v ↔ x = v := ⟨unique P x v k h,congrArg _⟩
    simp only [z]
    have diff : |ind (side P.F x) v - ind (side P.F x) (P.F.par v)| =
        if x=v then 1 else 0 := by
      rw [split_side P.F x v h,add_sub_cancel_right]
      split <;> norm_num
    rcases P.link v h with ⟨l,r⟩|⟨l,r⟩
    · rwa [l,r]
    rwa [l,r,abs_sub_comm]
  have neq : j ≠ P.id v := fun eq => e ⟨v,h,eq.symm⟩
  simp [indicator,e,neq]

theorem fundamental (f : Fin p) (hf : f ∈ ids P) (j : Fin p) :
    |indicator P j (a f)-indicator P j (b f)| ≤ if j=f then 1 else 0 :=
  (identity P f hf j).le

theorem off (c : Fin p → ℝ) (f : Fin p) (hf : f ∉ ids P) :
    Routes.load a b (indicator P) c f = 0 := by
  unfold Routes.load
  simp [indicator,hf]

theorem traverse (len : Fin p → ℝ) (f : Fin p) (hf : f ∈ ids P)
    (u v : V) (edge : joins (a f) (b f) u v) :
    Walk a b (ids P) len u v (len f) := by
  rcases edge with ⟨rfl,rfl⟩|⟨rfl,rfl⟩
  · exact .edge f hf
  exact .rev (.edge f hf)

end
end Route1.ParentCuts
