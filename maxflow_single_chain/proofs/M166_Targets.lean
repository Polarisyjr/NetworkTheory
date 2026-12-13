import M165_Coins

namespace Route1.Targets

open Coins Finset Real Classical
noncomputable section

variable {E I : Type} [Fintype E] [Fintype I]

-- An edge goes to the first departing endpoint, if any. This map
-- is fixed before evaluating the independent coin bound for a word.
def coef (first : E → Option I) (s : I → ℝ) (e : E) :=
  ((first e).map s).getD 0

def row (first : E → Option I) (y : E → ℝ) (i : I) :=
  ∑ e, if first e = some i then y e else 0

theorem assign (first : E → Option I) (s : I → ℝ) (y : E → ℝ) :
    ∑ e, coef first s e * y e = ∑ i, s i * row first y i := by
  unfold row
  simp_rw [mul_sum]
  rw [sum_comm (s := univ) (t := univ) (f := fun i e =>
    s i * (if first e = some i then y e else 0))]
  apply sum_congr rfl
  intro e _
  cases h : first e <;> simp [coef,h,mul_ite]

theorem norm (first : E → Option I) (s : I → ℝ) {D : ℝ}
    (degree : ∀ i, row first (fun _ => 1) i ≤ D) :
    ∑ e, (coef first s e)^2 ≤ D*∑ i, (s i)^2 := by
  have a (e) : (coef first s e)^2 = coef first (fun i => (s i)^2) e*1 := by
    cases h : first e <;> simp [coef,h]
  simp_rw [a]
  rw [assign,mul_sum]
  exact sum_le_sum fun i _ => by
    rw [mul_comm D]
    exact mul_le_mul_of_nonneg_left (degree i) (sq_nonneg _)

omit [Fintype E] [Fintype I] in
theorem bounded (first : E → Option I) (s : I → ℝ)
    (hs : ∀ i, |s i| ≤ 1) (e : E) : |coef first s e| ≤ 1 := by
  cases h : first e <;> simp [coef,h,hs]

def discrepancy (p : ℝ) (first : E → Option I) (x : E → Bool) (i : I) :=
  row first (fun e => centered p (x e)) i / p

theorem exact_sum {p : ℝ} (hp : 0 < p) (first : E → Option I) (s : I → ℝ)
    (x : E → Bool) :
    score p (coef first s) x = p * ∑ i, s i*discrepancy p first x i := by
  unfold score discrepancy
  rw [assign,mul_sum]
  apply sum_congr rfl
  intro i _
  field_simp

-- The threshold only has to hold for words with enough nonzero signs.
def many (b : ℝ) (s : I → ℝ) :=
  (Fintype.card I : ℝ) ≤ 16*b*∑ i, (s i)^2

def fails (p δ D b : ℝ) (first : E → Option I) (s : I → ℝ) (x : E → Bool) :=
  many b s ∧ δ*D*(∑ i, (s i)^2)/2 < ∑ i, s i*discrepancy p first x i

theorem word {p δ D b h : ℝ} (hp : 0 < p) (one : p ≤ 1)
    (hd : 0 < δ) (small : δ ≤ 1) (hh : 0 ≤ h)
    (need : 65536*h*b ≤ p*δ^2*D)
    (first : E → Option I) (s : I → ℝ)
    (degree : ∀ i, row first (fun _ => 1) i ≤ D) (hs : ∀ i, |s i| ≤ 1) :
    prob p (fails p δ D b first s) ≤ exp (-(256*h*Fintype.card I)) := by
  by_cases ok : many b s
  · have u := tail hp.le one _ (bounded first s hs) hd small (norm first s degree)
    apply le_trans _ (u.trans (scale hh (sum_nonneg fun _ _ => sq_nonneg _) need ok))
    apply sum_le_sum
    intro x _
    by_cases bad : fails p δ D b first s x
    · have strict : p*δ*(D*∑ i, (s i)^2)/2 < score p (coef first s) x := by
        rw [exact_sum hp]
        linarith only [mul_lt_mul_of_pos_left bad.2 hp]
      simp [bad,strict]
    simp only [if_neg bad]
    split
    · exact nonneg hp.le one _
    exact le_rfl
  simpa [prob,fails,ok] using (exp_pos (-(256*h*Fintype.card I))).le

-- The witness may be selected using the entire sample.
theorem cover {p : ℝ} (hp : 0 ≤ p) (one : p ≤ 1)
    (Q : (E → Bool) → Prop) (P : I → (E → Bool) → Prop)
    (incl : ∀ x, Q x → ∃ i, P i x)
    (u : ℝ) (bounds : ∀ i, prob p (P i) ≤ u) :
    prob p Q ≤ Fintype.card I*u := by
  have a := sum_le_sum (s := univ) (fun i _ => bounds i)
  rw [sum_const,card_univ,nsmul_eq_mul] at a
  apply le_trans _ a
  unfold prob
  rw [sum_comm (s := univ) (t := univ)
    (f := fun i x => if P i x then weight p x else 0)]
  apply sum_le_sum
  intro x _
  have nn (i) : 0 ≤ if P i x then weight p x else 0 := by
    split
    · exact nonneg hp one _
    exact le_rfl
  split
  · rename_i bad
    obtain ⟨i,h⟩ := incl _ bad
    have z := single_le_sum (f := fun j => if P j x then weight p x else 0)
      (fun j _ => nn j) (mem_univ i)
    simpa only [if_pos h] using z
  exact sum_nonneg (fun j _ => nn j)

end
end Route1.Targets
