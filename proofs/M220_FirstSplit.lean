import M219_Stitch

namespace Route1.FirstSplit
open Classical Finset Star ParentCuts Routes Stitch
noncomputable section
variable {V : Type} {p m : ℕ} (G : Input V p) (T : Parent G.a G.b)
variable {N : Node V} (P : Parts N m)

def entry (N : Node V) (d : Fin p → ℝ) (e : Fin p) :=
  if inside G N e then G.c e*d e else 0
def cost (N : Node V) (d : Fin p → ℝ) := ∑ e, entry G N d e
def valid (N : Node V) (d : Fin p → ℝ) :=
  ∀ e, inside G N e → Link G T (G.a e) (G.b e) (d e)

theorem within (e : Fin p) (i : Fin m) :
    inside G (P.child i) e ↔
    inside G N e ∧ P.tag (G.a e) = i ∧ P.tag (G.b e) = i := by
  simp only [inside,P.cell]
  tauto

def pick (d : Fin m → Fin p → ℝ) (fresh : Fin p → ℝ) (e : Fin p) :=
  if apart G P e then fresh e else d (P.tag (G.a e)) e

theorem pay (d : Fin m → Fin p → ℝ) (fresh : Fin p → ℝ)
    (h : ∀ e, apart G P e → fresh e ≤ 4*N.R) (e : Fin p) :
    entry G N (pick G P d fresh) e ≤
      4*N.R*cap G P e + ∑ i, entry G (P.child i) (d i) e := by
  by_cases cut : apart G P e
  · have miss (i) : ¬inside G (P.child i) e := fun t =>
      cut.2 (((within G P e i).mp t).2.1.trans ((within G P e i).mp t).2.2.symm)
    simp only [entry,cap,pick,if_pos cut,if_pos cut.1,if_neg (miss _),sum_const_zero,add_zero]
    rw [mul_comm (4*N.R)]
    exact mul_le_mul_of_nonneg_left (h e cut) (G.pos e).le
  by_cases yes : inside G N e
  · have eq : P.tag (G.a e) = P.tag (G.b e) := Classical.byContradiction fun q => cut ⟨yes,q⟩
    simp [entry,cap,pick,cut,yes,within,eq]
  simp [entry,cap,cut,yes,within]

theorem combine {D k : ℕ} (paths : Paths G T D k N) (hd : 0 < D) (rem : k ≤ D)
    (d : Fin m → Fin p → ℝ) (ok : ∀ i, valid G T (P.child i) (d i)) :
    ∃ u, valid G T N u ∧ cost G N u ≤
      4*N.R*(∑ e, cap G P e) + ∑ i, cost G (P.child i) (d i) := by
  have per (e : Fin p) : ∃ w, apart G P e → Link G T (G.a e) (G.b e) w ∧ w ≤ 4*N.R := by
    by_cases h : apart G P e
    · obtain ⟨w,a⟩ := through paths hd rem _ _ h.1.1 h.1.2
      exact ⟨w,fun _ => a⟩
    exact ⟨0,fun q => (h q).elim⟩
  choose fresh spec using per
  refine ⟨pick G P d fresh,?_,?_⟩
  · intro e he
    unfold pick
    split
    · exact (spec e (by assumption)).1
    rename_i no
    have eq : P.tag (G.a e) = P.tag (G.b e) := Classical.byContradiction fun q => no ⟨he,q⟩
    exact ok _ e ((within G P e _).mpr ⟨he,rfl,eq.symm⟩)
  have u := sum_le_sum (s := univ) fun e _ => pay G P d fresh (fun j hj => (spec j hj).2) e
  rw [sum_add_distrib,← mul_sum,sum_comm (s := univ) (f := fun e i => entry G (P.child i) (d i) e)] at u
  exact u

end
end Route1.FirstSplit
