import Mathlib.Tactic

namespace Route1.Heights

-- Each vertex is the sole owner of its height. Nothing is stored on
-- an edge except the endpoints and its live flag.
def clip (k x : ℤ) := max (-k) (min k x)

def cost (k x : ℤ) := 2*x*clip k x - (clip k x)^2

variable {k : ℤ} (hk : 0 ≤ k)
include hk

theorem sign (x : ℤ) : clip k (-x) = -clip k x := by
  unfold clip
  omega

theorem range (x : ℤ) : -k ≤ clip k x ∧ clip k x ≤ k := by
  unfold clip
  omega

theorem saturated {x : ℤ} (h : k ≤ x) : clip k x = k := by
  unfold clip
  omega

omit hk in
theorem unit (k x : ℤ) : clip k x ≤ clip k (x+1) ∧ clip k (x+1) ≤ clip k x+1 := by
  unfold clip
  omega

theorem even (x : ℤ) : cost k (-x) = cost k x := by
  unfold cost
  rw [sign hk]
  ring

theorem project (x t : ℤ) (ht : -k ≤ t ∧ t ≤ k) :
    (x-clip k x)*(t-clip k x) ≤ 0 := by
  by_cases u : k ≤ x
  · rw [saturated hk u]
    exact mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr u) (sub_nonpos.mpr ht.2)
  by_cases l : x ≤ -k
  · have a : clip k x = -k := by unfold clip; omega
    rw [a]
    exact mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr l) (sub_nonneg.mpr ht.1)
  have a : clip k x = x := by unfold clip; omega
  simp [a]

theorem nonneg (x : ℤ) : 0 ≤ cost k x := by
  have p := project hk x 0 (by omega)
  unfold cost
  nlinarith [sq_nonneg (clip k x)]

theorem smooth (x t : ℤ) :
    cost k (x+t) - cost k x ≤ 2*t*clip k x + t^2 := by
  have a := project hk x (clip k (x+t)) (range hk _)
  unfold cost
  nlinarith [sq_nonneg (clip k (x+t) - clip k x - t)]

def localEnergy (k d b lost H z : ℤ) {I : Type} [Fintype I] (a : I → ℤ) :=
  30*d*z+32*b*lost*(H-z)+∑ i, cost k (z-a i)

def excess (k b lost z : ℤ) {I : Type} [Fintype I] (a : I → ℤ) :=
  16*b*lost-∑ i, clip k (z-a i)

variable {I : Type} [Fintype I] {d : ℤ} (a : I → ℤ)
    (hd : (Fintype.card I:ℤ) ≤ d)
include hd

theorem change (b lost H z t : ℤ) :
    localEnergy k d b lost H (z+t) a - localEnergy k d b lost H z a ≤
      (30*d-2*excess k b lost z a)*t + d*t^2 := by
  have h (i) : cost k (z+t-a i)-cost k (z-a i) ≤
      2*t*clip k (z-a i) + t^2 := by
    rw [show z+t-a i = z-a i+t by ring]
    exact smooth hk _ _
  have q := Finset.sum_le_sum (s := Finset.univ) (fun i _ => h i)
  rw [Finset.sum_sub_distrib,Finset.sum_add_distrib,← Finset.mul_sum,
    Finset.sum_const,Finset.card_univ,nsmul_eq_mul] at q
  unfold localEnergy excess
  linarith [mul_le_mul_of_nonneg_right hd (sq_nonneg t)]

theorem descent (b lost H z t : ℤ)
    (move : (16*d < excess k b lost z a ∧ t = 1) ∨
      (excess k b lost z a < 14*d ∧ t = -1)) :
    localEnergy k d b lost H (z+t) a + d ≤ localEnergy k d b lost H z a := by
  have q := change hk a hd b lost H z t
  rcases move with ⟨h,rfl⟩|⟨h,rfl⟩ <;> linarith

omit hk in
theorem cap (k b lost z : ℤ) :
    excess k b lost z a - d ≤ excess k b lost (z+1) a ∧
    excess k b lost (z+1) a ≤ excess k b lost z a := by
  have h (i) := unit k (z-a i)
  have q := Finset.sum_le_sum (s := Finset.univ) (fun i _ => (h i).2)
  rw [Finset.sum_add_distrib,Finset.sum_const,Finset.card_univ,nsmul_eq_mul] at q
  have r := Finset.sum_le_sum (s := Finset.univ) (fun i _ => (h i).1)
  unfold excess
  simp_rw [show ∀ i, z+1-a i = z-a i+1 by intro i; ring]
  constructor <;> linarith

end Route1.Heights
