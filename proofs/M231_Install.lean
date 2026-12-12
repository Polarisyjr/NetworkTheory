import M230_Postorder
import M147_Stage

namespace Route1.Install
open Classical Finset ParentCuts Forest Coarea Quiet Stage Bank FamilyBill CertifiedRow
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {p n b H r : ℕ} {t : ℝ}

-- The remaining forest may be reoriented towards any new roots.
theorem reindex {a d : Fin p → V} (U : Parent a d) (w : Fin p → ℝ)
    (agree : ∀ v, U.F.par v ≠ v → U.F.price v = w (U.id v)) (x : V → ℝ) :
    loss U.F x = tv a d (fun f => if f ∈ ids U then w f else 0) x := by
  unfold loss tv
  simp only [ite_mul,zero_mul,← sum_filter]
  have trim : (∑ v, U.F.price v*|x (id v)-x (U.F.par v)|) =
      ∑ v ∈ univ.filter (fun v => U.F.par v ≠ v), U.F.price v*|x (id v)-x (U.F.par v)| := by
    rw [sum_filter]
    apply sum_congr rfl
    intro v _
    by_cases h : U.F.par v = v <;> simp [h]
  rw [trim]
  apply sum_bij (fun v _ => U.id v)
  · intro v hv
    exact mem_filter.mpr ⟨mem_univ _,v,(mem_filter.mp hv).2,rfl⟩
  · intro v hv u hu h
    exact ParentCuts.unique U v u (mem_filter.mp hv).2 (mem_filter.mp hu).2 h
  · intro f hf
    obtain ⟨v,h,eq⟩ := (mem_filter.mp hf).2
    exact ⟨v,mem_filter.mpr ⟨mem_univ _,h⟩,eq⟩
  intro v hv
  have h := (mem_filter.mp hv).2
  rw [agree v h]
  rcases U.link v h with ⟨l,k⟩|⟨l,k⟩
  · rw [l,k]; rfl
  rw [l,k,abs_sub_comm]; rfl

theorem coin {I : Input V E} {P e y} {s : Chain} {π : V → V}
    (anc : Prefix I s π y) (budget : y ≤ W I) (c : Cell)
    (L : Law Cell) (pass : Law (Option Chain × Cell))
    (double : ∀ i, (L.x i).p ≤ 2*c.p)
    (small : ∀ i, (pass.x i).2.p * (pass.x i).2.h ≤ e)
    (F : Family V p n b H r L.n t)
    (U : ∀ i : Fin L.n, Parent (F.G i.val).a (F.G i.val).b)
    (amount : ∀ i, (L.x i).h = loss (U i).F I.x)
    (price : ∀ i v, (U i).F.par v ≠ v →
      (U i).F.price v = 2*cost (F.row i) ((U i).id v))
    (drop : ∀ i f, f ∈ ids (U i) → cost (F.row i) f ≤ t*(F.G i.val).c f)
    (equal : ∀ i, L.w i = 1/(L.n:ℝ))
    (scale : 2*(8*PartitionRow.factor (4*b) H r+4) ≤ P)
    (dom : ∀ S : Set V, tv (F.G 0).a (F.G 0).b (F.G 0).c (ind S) ≤
      2*tv I.a I.b I.w (ind S ∘ π))
    (up : Draw I P e s (expect pass (fun z => pay (1+2*P) z.1))) :
    Draw I P e (c::s) ((1-c.p)*expect L (fun z => bank (1+2*P) (z::s)) +
      c.p*expect pass (fun z => pay (1+2*P) (restore z))) := by
  let mask (i : Fin L.n) (f : Fin p) := f ∈ ids (U i)
  refine Draw.coin anc budget c L pass double small p _ _ _ dom (payment L F mask)
    ?_ (uniform L F mask equal drop scale) up
  intro i
  rw [amount i,reindex (U i) (fun f => 2*cost (F.row i) f) (price i),← F.left i,← F.right i]
  exact le_rfl

theorem empty {I : Input V E} {P e y} {s : Chain} {π : V → V}
    (anc : Prefix I s π y) (budget : y ≤ W I) (c : Cell)
    (L : Law Cell) (pass : Law (Option Chain × Cell))
    (double : ∀ i, (L.x i).p ≤ 2*c.p)
    (small : ∀ i, (pass.x i).2.p * (pass.x i).2.h ≤ e)
    (zero : ∀ i, (L.x i).h = 0)
    (up : Draw I P e s (expect pass (fun z => pay (1+2*P) z.1))) :
    Draw I P e (c::s) ((1-c.p)*expect L (fun z => bank (1+2*P) (z::s)) +
      c.p*expect pass (fun z => pay (1+2*P) (restore z))) := by
  refine Draw.coin anc budget c L pass double small 0 Fin.elim0 Fin.elim0
    (fun _ => 0) ?_ (fun _ _ => 0) ?_ (fun j => Fin.elim0 j) up
  · intro S
    simp only [tv,mul_zero,zero_mul,sum_const_zero]
    exact mul_nonneg (by norm_num) (sum_nonneg fun e _ =>
      mul_nonneg ((I.cost e).1.trans (I.cost e).2.1) (abs_nonneg _))
  intro i
  simp [zero,tv]

end
end Route1.Install
