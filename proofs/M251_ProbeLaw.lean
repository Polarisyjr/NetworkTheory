import M250_Used
import M215_StaticNode

namespace Route1.ProbeLaw
open Classical Finset Bank Probe
noncomputable section
variable {I : Type} [Fintype I]

def signs (I : Type) [Fintype I] : Law (I → Bool) :=
  FlatLaw.list (fun _ => p I) (fun _ => Probe.unit I) (Probe.total I) id

theorem average (f : (I → Bool) → ℝ) :
    Bank.expect (signs I) f = ∑ g, p I*f g := FlatLaw.sum _ _ _ _ _

def test (a : I → I → ℝ) (n : ℕ) : Law Bool :=
  FlatLaw.list (fun _ : Fin n → (I → Bool) => ∏ _ : Fin n, p I)
    (fun _ => prod_nonneg (fun _ _ => Probe.unit I))
    (by rw [← Fintype.prod_sum (κ := fun _ : Fin n => I → Bool)
          (fun _ _ => p I)]; simp only [Probe.total,prod_const_one])
    (fun g => Used.onEvent (∀ j, quiet a (g j) = 1))

theorem success (a : I → I → ℝ) (n : ℕ) :
    Bank.expect (test a n) Used.flag = Checkpoints.accept a n := by
  rw [test,FlatLaw.sum,Checkpoints.accept]
  apply sum_congr rfl
  intro g _
  rw [prod_mul_distrib]
  congr 1
  by_cases h : ∀ j, quiet a (g j) = 1
  · simp [Used.onEvent,h,Used.flag]
  have z : ∏ j, quiet a (g j) = 0 := by
    push_neg at h
    obtain ⟨j,no⟩ := h
    apply prod_eq_zero (mem_univ j)
    unfold quiet at no ⊢
    split
    · rename_i h
      exact (no (if_pos h)).elim
    rfl
  simp [Used.onEvent,h,Used.flag,z]

def gate (a : I → I → ℝ) (n : ℕ) (check : Bool) : Law Bool :=
  if check then test a n else FlatLaw.pure false

theorem mixture (a : I → I → ℝ) (n : ℕ) (check : Bool) (f : Bool → ℝ) :
    let q := if check then Checkpoints.accept a n else 0
    Bank.expect (gate a n check) f = q*f true+(1-q)*f false := by
  have h : Bank.expect (gate a n check) Used.flag =
      if check then Checkpoints.accept a n else 0 := by
    unfold gate
    split
    · exact success a n
    rw [FlatLaw.point]
    rfl
  dsimp only
  rw [← h]
  let L := gate a n check
  calc
    _ = ∑ i, (L.w i*Used.flag (L.x i)*f true+
        (L.w i-L.w i*Used.flag (L.x i))*f false) := by
      apply sum_congr rfl
      intro i _
      change L.w i * f (L.x i) = _
      cases L.x i <;> simp [Used.flag]
    _ = _ := by rw [sum_add_distrib,← sum_mul,← sum_mul,sum_sub_distrib,L.total]; rfl

end
end Route1.ProbeLaw
