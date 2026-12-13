import M229_FamilyBill
import M183_Terminal

namespace Route1.Postorder
open Finset Classical ParentCuts Coarea Forest Terminal
noncomputable section
variable {V : Type} [Fintype V] {p : ℕ} {a b : Fin p → V}
variable (T : Parent a b)

def differences (a b : Fin p → V) (c : Fin p → ℝ) (lca : Fin p → V) (i : V) :=
  collect a c 1 i+collect b c 1 i - 2*collect lca c 1 i

theorem gather (f : Fin p → V) (g : Fin p → ℝ) (x : V → ℝ) :
    dot (collect f g 1) x = dot g (x ∘ f) := by
  unfold collect dot
  simp only [sum_mul,ite_mul,zero_mul,one_mul]
  rw [sum_comm]
  simp

theorem subtotal (v : V) (hv : T.F.par v ≠ v) (q : V → ℝ) :
    dot (fun i => q i - collect T.F.par q 1 i) (ind (side T.F v)) = q v := by
  let s := ind (side T.F v)
  have eq (i) : s i - s (T.F.par i) = if i = v then 1 else 0 := by
    by_cases h : T.F.par i = i
    · have ne : i ≠ v := by rintro rfl; exact hv h
      simp [h,ne]
    unfold s
    rw [split_side _ _ _ h,add_sub_cancel_right]
    simp only [eq_comm (a := v) (b := i)]
  have t := projected T.F.par q 1 s
  change dot _ s = _
  unfold dot at t ⊢
  simp only [sub_mul,sum_sub_distrib]
  rw [t,one_mul,← sum_sub_distrib]
  simp only [Function.comp_apply,← mul_sub,eq,mul_ite,mul_one,mul_zero]
  simp

-- lca membership is the defining common-ancestor property.
theorem load (c : Fin p → ℝ) (lca : Fin p → V) (q : V → ℝ)
    (meet : ∀ f v, lca f ∈ side T.F v ↔ a f ∈ side T.F v ∧ b f ∈ side T.F v)
    (add : ∀ i, differences (a := a) (b := b) c lca i = q i - collect T.F.par q 1 i)
    (v : V) (hv : T.F.par v ≠ v) :
    Routes.load a b (indicator T) c (T.id v) = q v := by
  let s := ind (side T.F v)
  have e := subtotal T v hv q
  rw [← show differences (a := a) (b := b) c lca =
      fun i => q i - collect T.F.par q 1 i from funext add] at e
  unfold Routes.load
  rw [slot T v hv,← e]
  have u := gather a c s
  have w := gather b c s
  have z := gather lca c s
  change _ = dot _ s
  unfold dot at u w z ⊢
  simp only [differences,sub_mul,add_mul,mul_assoc,sum_sub_distrib,sum_add_distrib,
    ← mul_sum]
  rw [u,w,z,mul_sum,← sum_add_distrib,← sum_sub_distrib]
  apply sum_congr rfl
  intro f _
  by_cases l : a f ∈ side T.F v <;> by_cases r : b f ∈ side T.F v <;>
    norm_num [Function.comp_apply,s,ind,meet,l,r]
  ring

end
end Route1.Postorder
