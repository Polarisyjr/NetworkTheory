import M160_Ranked

namespace Route1.Intervals
open Finset Classical
noncomputable section
variable {E : Type} [Fintype E] {n : ℕ}

-- Exact integer sweep ticks. a,b are endpoint entry times clipped to n.
structure Scan (E : Type) (n : ℕ) where
  a : E → ℕ
  b : E → ℕ
  c : E → ℝ
  mass : E → ℝ
  pos : ∀ e, 0 ≤ c e
  nonneg : ∀ e, 0 ≤ mass e

variable (S : Scan E n)

def lo (e : E) := min (S.a e) (S.b e)
def hi (e : E) := max (S.a e) (S.b e)
def hit (i : Fin n) (e : E) := lo S e ≤ i.val ∧ i.val < hi S e
def fee (i : Fin n) (e : E) := if hit S i e then S.c e else 0
def cut (i : Fin n) := ∑ e, fee S i e
def incidence (i : Fin n) (e : E) :=
  (if S.a e ≤ i.val then S.mass e else 0)+(if S.b e ≤ i.val then S.mass e else 0)
def volume (i : Fin n) := ∑ e, incidence S i e

omit [Fintype E] in
theorem span (U : Finset (Fin n)) (e : E) :
    ∑ i ∈ U, fee S i e ≤ ((hi S e-lo S e:ℕ):ℝ)*S.c e := by
  let B := U.filter (fun i => hit S i e)
  have sub : B.image Fin.val ⊆ Ico (lo S e) (hi S e) := by
    intro i h
    obtain ⟨x,hx,rfl⟩ := mem_image.mp h
    exact mem_Ico.mpr (mem_filter.mp hx).2
  have bound := card_le_card sub
  rw [card_image_of_injective _ Fin.val_injective,Nat.card_Ico] at bound
  unfold fee
  rw [← sum_filter,sum_const,nsmul_eq_mul]
  exact mul_le_mul_of_nonneg_right (Nat.cast_le.mpr bound) (S.pos e)

def narrow (w scale : ℝ) :=
  ∀ e, w*((hi S e-lo S e:ℕ):ℝ)*S.c e ≤ scale*S.mass e

theorem center (w : ℝ) (hw : 0 < w) (bound : narrow S w 1) :
    w*(∑ i, cut S i) ≤ ∑ e, S.mass e := by
  unfold cut
  rw [sum_comm,mul_sum]
  apply sum_le_sum
  intro e _
  have h := mul_le_mul_of_nonneg_left (span S univ e) hw.le
  rw [← mul_assoc] at h
  exact h.trans (by simpa using bound e)

theorem bucket (w : ℝ) (hw : 0 < w) (bound : narrow S w 2)
    (U : Finset (Fin n)) (hn : U.Nonempty) :
    w*(∑ i ∈ U, cut S i) ≤ 2*volume S (U.max' hn) := by
  unfold cut volume
  rw [sum_comm,mul_sum,mul_sum]
  apply sum_le_sum
  intro e _
  have m := S.nonneg e
  by_cases t : lo S e ≤ (U.max' hn).val
  · have high : S.mass e ≤ incidence S (U.max' hn) e := by
      unfold lo at t
      unfold incidence
      split_ifs <;> first | linarith | omega
    have h := mul_le_mul_of_nonneg_left (span S U e) hw.le
    rw [← mul_assoc] at h
    exact h.trans ((bound e).trans (by linarith))
  have z (i) (hi : i ∈ U) : fee S i e = 0 :=
    if_neg (fun h => t (h.1.trans (show i.val ≤ (U.max' hn).val from le_max' U i hi)))
  rw [sum_eq_zero z,mul_zero]
  unfold incidence
  split_ifs <;> linarith

end
end Route1.Intervals
