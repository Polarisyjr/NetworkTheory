import M255_CutBasis

namespace Route1.Exchange
open Classical Finset Isolation Fibers Coarea Terminal SpanCut CutBasis
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}
variable {a b : E → V} {f : E → ℝ} {d : V → ℝ} {c : E → ℝ} {x : Seed E r}
variable {T : Finset E} (B : Basis a b T)

def delta (e j : E) : ℝ := if j=e then 1 else 0
def loop (e j : E) :=
  delta e j - if j ∈ T then diff a b (ind (B.side j)) e else 0

omit [Fintype V] in
theorem value (w : E → ℝ) (e) : pair (loop B e) w = price B w e := by
  unfold loop pair delta price diff lift
  simp only [sub_mul,sum_sub_distrib,ite_mul,zero_mul,one_mul,sum_ite_eq',mem_univ,if_true,
    ← sum_filter,filter_mem_eq_inter,univ_inter]
  simp [mul_sub,sub_mul,sum_sub_distrib,mul_comm]

omit [Fintype V] [Fintype E] in
theorem small (j e) : |diff a b (ind (B.side j)) e| ≤ 1 := by
  unfold diff ind
  split_ifs <;> norm_num

omit [Fintype V] [Fintype E] in
theorem error (w : E → ℝ) (e) :
    |price B w e - w e| ≤ ∑ j ∈ T, |w j| := by
  unfold price
  rw [sub_right_comm,sub_self,zero_sub,abs_neg]
  unfold diff lift
  rw [← sum_sub_distrib]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum ?_)
  intro i _
  rw [← mul_sub,abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg _) (small B i e)

omit [Fintype V] [Fintype E] in
theorem integer (w : E → ℝ) (int : ∀ j, ∃ z : ℤ, w j = z) (e) :
    ∃ z : ℤ, price B w e = z := by
  choose z hz using int
  let u (v) := ∑ j ∈ T, if v ∈ B.side j then z j else 0
  refine ⟨z e-(u (a e)-u (b e)),?_⟩
  simp [price,diff,lift,hz,ind,u,mul_ite]

variable (B' : Basis a b (CutBasis.support f))

theorem gap (opt : optimal (TransportTie.feasible a b d) c x f)
    (no : tie (TransportTie.feasible a b d) c x ≠ 1)
    (int : ∀ j, ∃ z : ℤ, pay c x j = z)
    (unit : ∀ j ∈ CutBasis.support f, 1 ≤ f j)
    (e : E) (off : e ∉ CutBasis.support f) : 1 ≤ price B' (pay c x) e := by
  let g (j) := f j+loop B' e j
  have good : g ∈ TransportTie.feasible a b d := by
    constructor
    · intro j
      have t : 0 ≤ delta e j := by unfold delta; split <;> norm_num
      unfold g loop
      split
      next hj => linarith only [t,unit j hj,(abs_le.mp (small B' j e)).2]
      next => linarith only [t,opt.1.1 j]
    apply extNet
    intro y
    have circ : pair (loop B' e) (diff a b y) = 0 := by
      rw [value,price]
      exact sub_eq_zero.mpr (integrate B' y (a e) (b e)).symm
    rw [← opt.1.2,adjoint]
    simp only [pair,g,add_mul,sum_add_distrib] at circ ⊢
    rw [circ,add_zero]
    rfl
  have cash : cost c x g = cost c x f+price B' (pay c x) e := by
    rw [← value]
    simp [cost,pair,g,pay,mul_add,sum_add_distrib,mul_comm]
  have pos : 0 < price B' (pay c x) e := by
    by_contra! h
    have win : optimal (TransportTie.feasible a b d) c x g :=
      ⟨good,fun z hz => by linarith only [cash,h,opt.2 z hz]⟩
    have eq := congrFun (TransportTie.unique a b d c x no opt win) e
    simp [g,loop,delta,off] at eq
  obtain ⟨z,eq⟩ := integer B' _ int e
  rw [eq] at pos ⊢
  have hz : 0 < z := by exact_mod_cast pos
  exact_mod_cast (show 1 ≤ z by omega)

end
end Route1.Exchange
