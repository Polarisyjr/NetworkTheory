import M228_CertifiedRow

namespace Route1.FamilyBill
open Classical Finset Star CertifiedRow PartitionRow Bank
noncomputable section
variable {V : Type} {p n b H r k : ℕ} {t : ℝ}

structure Family (V : Type) (p n b H r k : ℕ) (t : ℝ) where
  G : ℕ → Input V p
  row : ∀ i : Fin k, Entry (G i.val) n b H r
  same : ∀ i : Fin k, (G i.val).c = (G 0).c
  left : ∀ i : Fin k, (G i.val).a = (G 0).a
  right : ∀ i : Fin k, (G i.val).b = (G 0).b
  edges : 0 < p
  count : 0 < k
  threshold : 0 < t
  start : ∀ f, (G 0).w f = t
  update : ∀ i : Fin k, ∀ f, (G (i.val+1)).w f =
    (G i.val).w f + ⌈(G i.val).w f*keep (row i) t f/t⌉₊
  bits : ℕ
  cover : p ≤ 2^bits
  many : t*bits ≤ k*factor (4*b) H r

variable (A : Family V p n b H r k t)

def rounds : Weights.Rounds p k t (factor (4*b) H r) where
  w i := (A.G i).w
  z i := keep (A.row i) t
  positive := A.threshold
  count := A.count
  start := A.start
  row i := (account (A.row i) A.edges t).2
  range i f := by
    dsimp only
    refine ⟨(account (A.row i) A.edges t).1 f,?_⟩
    unfold keep
    split
    · exact A.threshold.le
    exact (div_le_iff₀ ((A.G i.val).pos f)).mpr (le_of_not_gt (by assumption))
  lo i f := by
    dsimp only
    rw [A.update i f]
    exact add_le_add le_rfl (Nat.le_ceil _)
  hi i f := by
    dsimp only
    rw [A.update i f,add_assoc]
    have h := (account (A.row i) A.edges t).1 f
    exact add_le_add le_rfl (Nat.ceil_lt_add_one
      (div_nonneg (mul_nonneg ((A.G i.val).hw f) h) A.threshold.le)).le
  long := by
    have a : (2:ℝ) ≤ Real.exp 1 := by linarith [Real.add_one_le_exp 1]
    have h : (p:ℝ) ≤ Real.exp A.bits := by
      apply le_trans (show (p:ℝ) ≤ 2^A.bits by exact_mod_cast A.cover)
      simpa [← Real.exp_nat_mul] using pow_le_pow_left₀ (by norm_num) a A.bits
    exact (mul_le_mul_of_nonneg_left ((Real.log_le_iff_le_exp
      (show (0:ℝ) < p by exact_mod_cast A.edges)).mpr h) A.threshold.le).trans A.many

variable (L : Law Cell) (F : Family V p n b H r L.n t)
    (retained : Fin L.n → Fin p → Prop)

def payment (i : Fin L.n) (f : Fin p) :=
  if retained i f then 2*cost (F.row i) f else 0

-- The retained mask may depend on the sampled row and the comparison
-- vector. It must drop every exception, but can drop any other edges.
theorem uniform (equal : ∀ i, L.w i = 1/(L.n:ℝ))
    (drop : ∀ i f, retained i f → cost (F.row i) f ≤ t*(F.G i.val).c f)
    {P : ℝ} (scale : 2*(8*factor (4*b) H r+4) ≤ P) (f : Fin p) :
    ∑ i, L.w i*payment L F retained i f ≤ P/2*(F.G 0).c f := by
  apply Weights.rows L (rounds F) equal (F.G 0).c (fun e => ((F.G 0).pos e).le)
    (payment L F retained) _ scale f
  intro i e
  unfold payment
  rw [← F.same i]
  change _ ≤ 2*(F.G i.val).c e*keep (F.row i) t e
  split
  · rename_i h
    rw [keep,if_neg (not_lt_of_ge (drop i e h)),mul_assoc,
      mul_div_cancel₀ _ ((F.G i.val).pos e).ne']
  exact mul_nonneg (mul_nonneg (by norm_num) ((F.G i.val).pos e).le)
    ((account (F.row i) F.edges t).1 e)

end
end Route1.FamilyBill
