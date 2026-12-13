import M217_Star

namespace Route1.Predecessors
open Classical ParentCuts Routes Star
noncomputable section
variable {V : Type} {p m : ℕ} (G : Input V p)

structure Labels (N : Node V) : Prop where
  zero : N.dist N.o = 0
  far : ∃ v ∈ N.U, N.dist v = N.R
  feasible : ∀ e x y, x ∈ N.U → y ∈ N.U → joins (G.a e) (G.b e) x y →
    N.dist y ≤ N.dist x + length G.c G.w e

-- d is the reduced length from the child root, delta is the
-- parent's original distance. Equal-length arcs must still go
-- forward in finalization order.
structure Search (C : Node V) (delta : V → ℝ) (budget : ℝ) where
  d : V → ℝ
  order : V → ℕ
  start : d C.o = 0
  limit : ∀ v ∈ C.U, d v ≤ budget
  prev : ∀ v ∈ C.U, v ≠ C.o → ∃ u ∈ C.U, order u < order v ∧
    ∃ e, joins (G.a e) (G.b e) u v ∧ d v = d u+length G.c G.w e+delta u-delta v

theorem trace (C : Node V) (delta : V → ℝ) (budget : ℝ)
    (h : Labels G C) (s : Search G C delta budget) (v : V) (hv : v ∈ C.U) :
    C.dist v ≤ delta v - delta C.o + budget := by
  suffices ∀ n : ℕ, ∀ x ∈ C.U, s.order x ≤ n →
      C.dist x ≤ delta x - delta C.o + s.d x from
    (this _ v hv le_rfl).trans (add_le_add le_rfl (s.limit v hv))
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro x hx le
    by_cases eq : x = C.o
    · simp [eq,h.zero,s.start]
    obtain ⟨u,hu,less,e,link,cost⟩ := s.prev x hx eq
    have prev := ih _ (less.trans_le le) u hu le_rfl
    linarith [h.feasible e u x hu hx link]

variable (T : Parent G.a G.b) {N : Node V} (P : Parts N m) (D : ℕ)

structure Bridge (i : Fin m) where
  a : V
  e : Fin p
  central : a ∈ (P.child P.mid).U
  chosen : e ∈ ids T
  link : joins (G.a e) (G.b e) a (P.child i).o
  tight : N.dist a + length G.c G.w e = N.dist (P.child i).o

structure Geometry where
  r : ℝ
  low : N.R/3 ≤ r
  high : r ≤ N.R/2
  same : (P.child P.mid).o = N.o
  ball : ∀ v ∈ N.U, v ∈ (P.child P.mid).U ↔ N.dist v ≤ r
  zero : N.dist N.o = 0
  label : ∀ i, Labels G (P.child i)
  center : Search G (P.child P.mid) N.dist 0
  cone : ∀ i, i ≠ P.mid → Search G (P.child i) N.dist (N.R/(4*D))
  bridge : ∀ i, i ≠ P.mid → Bridge G T P i

variable {G T P D}

theorem central (A : Geometry G T P D) (v : V) (hv : v ∈ (P.child P.mid).U) :
    (P.child P.mid).dist v ≤ N.dist v := by
  simpa only [A.same,A.zero,sub_zero,add_zero] using
    trace G _ _ _ (A.label _) A.center _ hv

theorem centerBound (A : Geometry G T P D) : (P.child P.mid).R ≤ A.r := by
  obtain ⟨v,hv,f⟩ := (A.label P.mid).far
  rw [← f]
  exact (central A v hv).trans ((A.ball v ((P.cell _ _).mp hv).1).mp hv)

theorem bounds (A : Geometry G T P D) (hd : 3 ≤ D) (i : Fin m) (ne : i ≠ P.mid) :
    (P.child P.mid).R ≤ 3*N.R/4 ∧ (P.child i).R ≤ 3*N.R/4 ∧
      (P.child P.mid).R+(P.child i).R ≤ N.R+N.R/(4*D) := by
  have root := (P.cell i _).mp (P.child i).root
  have outside : A.r ≤ N.dist (P.child i).o := by
    by_contra! h
    have e := (A.ball _ root.1).mpr h.le
    exact ne (root.2.symm.trans ((P.cell _ _).mp e).2)
  have k : (3:ℝ) ≤ D := by exact_mod_cast hd
  have small : N.R/(4*D) ≤ N.R/12 := by
    exact div_le_div_of_nonneg_left N.nonneg (by norm_num) (by linarith)
  apply Cones.radii _ _ _ _ _ _ A.low A.high outside small (centerBound A)
  obtain ⟨v,hv,f⟩ := (A.label i).far
  rw [← f]
  exact (trace G _ _ _ (A.label _) (A.cone i ne) _ hv).trans
    (add_le_add (sub_le_sub_right (N.radius v ((P.cell _ _).mp hv).1) _) le_rfl)

end
end Route1.Predecessors
