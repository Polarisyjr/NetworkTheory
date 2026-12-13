import M257_Scan

namespace Route1.Prior
open Classical Finset Isolation Fibers Coarea Terminal SpanCut CutBasis Exchange
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}
variable {a b : E → V} {T : Finset E} (B : Basis a b T) {x : Seed E r}
variable {g : E → ℝ} {d : V → ℝ} {A : ℝ} {w : E → ℝ}

omit [Fintype V] in
theorem bound (x : Seed E r) (e : E) :
    |price B (fun i => ((x i).val:ℝ)+1) e| ≤ (Fintype.card E+1:ℝ)*r := by
  let v := fun i => ((x i).val:ℝ)+1
  have h (i) : |v i| ≤ r := by
    unfold v
    rw [abs_of_nonneg (by positivity)]
    exact_mod_cast (x i).isLt
  have le : ∑ j ∈ T, |v j| ≤ (Fintype.card E:ℝ)*r := by
    have z := sum_le_sum (s := T) (fun i _ => h i)
    rw [sum_const,nsmul_eq_mul] at z
    exact z.trans (mul_le_mul_of_nonneg_right (by exact_mod_cast card_le_univ T) (by positivity))
  change |price B v e| ≤ _
  have q := (error B v e).trans le
  rw [abs_le] at q ⊢
  have t := abs_le.mp (h e)
  constructor <;> linarith

omit [Fintype V] in
theorem remove (ints : ∀ j, ∃ z : ℤ, w j = z)
    (room : (Fintype.card E+1:ℝ)*r < A)
    (e : E) (pos : 0 ≤ price B (pay (fun i => A*w i) x) e) :
    0 ≤ price B w e := by
  have eq : price B (pay (fun i => A*w i) x) e =
      A*price B w e + price B (fun i => ((x i).val:ℝ)+1) e := by
    rw [← value,← value,← value]
    unfold pair pay
    rw [mul_sum,← sum_add_distrib]
    apply sum_congr rfl
    intro j _
    ring
  obtain ⟨z,hz⟩ := integer B w ints e
  rw [eq,hz] at pos
  rw [hz]
  by_contra! neg
  have h : z < 0 := by exact_mod_cast neg
  have u : (z:ℝ) ≤ -1 := by exact_mod_cast (show z ≤ -1 by omega)
  have ha : 0 < A := lt_of_le_of_lt (by positivity) room
  linarith only [mul_le_mul_of_nonneg_left u ha.le,pos,room,(abs_le.mp (bound B x e)).2]

theorem dual (w : E → ℝ) (g : E → ℝ) (nd : net a b g = d) :
    pair g w = dot d (lift B w) + pair g (price B w) := by
  rw [← nd,adjoint]
  simp [pair,price,diff,mul_sub,sum_sub_distrib]

theorem best (tightPrice : ∀ e, 0 ≤ price B w e)
    (support : ∀ e ∉ T, g e = 0) (feas : g ∈ TransportTie.feasible a b d)
    (h) (ok : h ∈ TransportTie.feasible a b d) : pair g w ≤ pair h w := by
  rw [dual B w g feas.2,dual B w h ok.2]
  apply add_le_add_left
  unfold pair
  apply sum_le_sum
  intro j _
  by_cases hj : j ∈ T
  · simp [price,tight B _ _ hj]
  rw [support j hj,zero_mul]
  exact mul_nonneg (ok.1 j) (tightPrice j)

end
end Route1.Prior
