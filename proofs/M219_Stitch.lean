import M218_Predecessors

namespace Route1.Stitch
open Star ParentCuts Routes Predecessors
noncomputable section
variable {V : Type} {p m : ℕ} (G : Input V p) (T : Parent G.a G.b)

abbrev Link := Walk G.a G.b (ids T) (length G.c G.w)

def Paths (D k : ℕ) (N : Node V) :=
  ∀ v ∈ N.U, ∃ t, Link G T N.o v t ∧ t ≤ N.dist v+(k:ℝ)/D*N.R

variable {G T} {N : Node V} {D k : ℕ} {P : Parts N m}

theorem single (G : Input V p) (T : Parent G.a G.b) (D k : ℕ)
    (one : ∀ v ∈ N.U, v = N.o) (zero : N.dist N.o = 0) : Paths G T D k N := by
  intro v h
  rw [one v h,zero]
  exact ⟨0,.stay _,by have := N.nonneg; positivity⟩

theorem extend (A : Geometry G T P D) (hd : 3 ≤ D) (rem : k+1 ≤ D)
    (child : ∀ i, Paths G T D k (P.child i)) : Paths G T D (k+1) N := by
  have d : 0 < (D:ℝ) := by exact_mod_cast (show 0 < D by omega)
  have q : (k:ℝ)/D ≤ 1 := (div_le_one d).mpr (by exact_mod_cast (show k ≤ D by omega))
  have fee : (k:ℝ)/D*N.R + 2*(N.R/(4*D)) ≤ ((k+1:ℕ):ℝ)/D*N.R := by
    push_cast
    rw [div_mul_eq_mul_div,div_mul_eq_mul_div,show 2*(N.R/(4*D)) = (N.R/2)/D by ring,
      ← add_div]
    exact div_le_div_of_nonneg_right (by linarith [N.nonneg]) d.le
  intro v hv
  let i := P.tag v
  have vi : v ∈ (P.child i).U := (P.cell i v).mpr ⟨hv,rfl⟩
  by_cases z : i = P.mid
  · rw [z] at vi
    obtain ⟨t,path,bill⟩ := child _ v vi
    rw [A.same] at path
    refine ⟨t,path,?_⟩
    have b : (P.child P.mid).R ≤ N.R := by linarith [centerBound A,A.high,N.nonneg]
    linarith [central A v vi,mul_le_mul_of_nonneg_left b (show 0 ≤ (k:ℝ)/D by positivity),
      show 0 ≤ N.R/(4*D) by have := N.nonneg; positivity]
  let B := A.bridge i z
  obtain ⟨r,left,u⟩ := child _ _ B.central
  obtain ⟨t,right,w⟩ := child i v vi
  rw [A.same] at left
  have bridge := traverse T (length G.c G.w) B.e B.chosen _ _ B.link
  refine ⟨r+length G.c G.w B.e+t,.join (.join left bridge) right,?_⟩
  have a := Cones.stitch ((k:ℝ)/D) _ _ _ _ _ _ _ (N.dist v) r t
    (by positivity) q (by have := N.nonneg; positivity : 0 ≤ N.R/(4*D))
    (bounds A hd i z).2.2 B.tight
    (u.trans (add_le_add (central A _ B.central) le_rfl))
    (w.trans (add_le_add (Predecessors.trace G _ _ _ (A.label i) (A.cone i z) v vi) le_rfl))
  linarith

theorem through (paths : Paths G T D k N) (hd : 0 < D) (rem : k ≤ D)
    (x y : V) (hx : x ∈ N.U) (hy : y ∈ N.U) :
    ∃ t, Link G T x y t ∧ t ≤ 4*N.R := by
  obtain ⟨u,a,b⟩ := paths _ hx
  obtain ⟨v,c,e⟩ := paths _ hy
  have q : (k:ℝ)/D ≤ 1 := (div_le_one (by positivity)).mpr (by exact_mod_cast rem)
  refine ⟨u+v,.join (.rev a) c,?_⟩
  linarith [N.radius x hx,N.radius y hy,mul_le_mul_of_nonneg_right q N.nonneg]

end
end Route1.Stitch
