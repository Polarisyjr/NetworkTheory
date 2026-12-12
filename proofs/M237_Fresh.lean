import M236_Reserve

namespace Route1.Fresh
open Classical Finset ParentCuts Forest Coarea Quiet Bank FamilyBill CertifiedRow
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {p n b H r : ℕ} {t P w : ℝ}
variable {s : Chain} {c : Cell} {L : Law Cell}

-- Only required if the self branch gets as far as the uniform sample.
structure Round (P w : ℝ) (s : Chain) (c : Cell) (L : Law Cell) : Prop where
  double : ∀ i, (L.x i).p ≤ 2*c.p
  bound : expect L Cell.h ≤ Credit.mean P w s

theorem empty (hp : 0 ≤ P) (hw : 0 ≤ w)
    (twice : ∀ i, (L.x i).p ≤ 2*c.p) (zero : ∀ i, (L.x i).h = 0) :
    Round P w s c L := by
  refine ⟨twice,?_⟩
  simpa [Bank.expect,zero] using Credit.positive hp hw s

theorem ranked {I : Input V E} {y} {π : V → V}
    (anc : Prefix I s π y) (budget : y ≤ W I) (hp : 0 ≤ P)
    (twice : ∀ i, (L.x i).p ≤ 2*c.p)
    (F : Family V p n b H r L.n t)
    (U : ∀ i : Fin L.n, Parent (F.G i.val).a (F.G i.val).b)
    (amount : ∀ i, (L.x i).h = loss (U i).F I.x)
    (price : ∀ i v, (U i).F.par v ≠ v →
      (U i).F.price v = 2*cost (F.row i) ((U i).id v))
    (drop : ∀ i f, f ∈ ids (U i) → cost (F.row i) f ≤ t*(F.G i.val).c f)
    (equal : ∀ i, L.w i = 1/(L.n:ℝ))
    (scale : 2*(8*PartitionRow.factor (4*b) H r+4) ≤ P)
    (dom : ∀ S : Set V, tv (F.G 0).a (F.G 0).b (F.G 0).c (ind S) ≤
      2*tv I.a I.b I.w (ind S ∘ π)) :
    Round P (W I) s c L := by
  let mask (i : Fin L.n) (f : Fin p) := f ∈ ids (U i)
  refine ⟨twice,?_⟩
  have prices (i) : (L.x i).h ≤ tv (F.G 0).a (F.G 0).b (payment L F mask i) I.x := by
    rw [amount i,Install.reindex (U i) (fun f => 2*cost (F.row i) f)
      (price i),← F.left i,← F.right i]
    exact le_rfl
  have h := draw_moment I anc budget hp _ _ _ dom L _ prices
    (uniform L F mask equal drop scale)
  unfold Credit.mean
  linarith

theorem small {S : ℝ} (hs : 0 < S) (init : c.p = 1/S^128)
    (bound : c.h ≤ S^40) : c.p*c.h ≤ 1/S^88 := by
  rw [init]
  calc
    _ ≤ 1/S^128*S^40 := mul_le_mul_of_nonneg_left bound (by positivity)
    _ = 1/S^88 := by
      rw [show (128:ℕ) = 88+40 by decide,pow_add]
      field_simp
      ring

theorem counter (k i : ℕ) (h : i < k) :
    1/(2:ℝ)^(k-(i+1)) = 2*(1/(2:ℝ)^(k-i)) := by
  rw [show k-i = k-(i+1)+1 by omega,pow_succ]
  field_simp

end
end Route1.Fresh
