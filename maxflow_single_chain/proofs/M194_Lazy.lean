import M183_Terminal
import M190_AdaptiveRound

namespace Route1.Lazy
open Finset Classical Probe AdaptiveRound Terminal Coarea
noncomputable section

variable {I E V : Type} [Fintype E] [Fintype I] [Fintype V] {d : ℝ}

structure Graph (I E : Type) [Fintype E] (d : ℝ) where
  u : E → I
  v : E → I
  degree : ∀ i, collect u (fun _ => 1) 1 i + collect v (fun _ => 1) 1 i ≤ d

variable (G : Graph I E d)

omit [Fintype I] in
def diff (x : I → ℝ) (e : E) := x (G.u e)-x (G.v e)

def energy (x : I → ℝ) := ∑ e, (diff G x e)^2

theorem incidence (x : I → ℝ) :
    (∑ e, ((x (G.u e))^2+(x (G.v e))^2)) ≤ d*∑ i, (x i)^2 := by
  have one (u : E → I) :
      (∑ i, collect u (fun _ => 1) 1 i * (x i)^2) = ∑ e, (x (u e))^2 := by
    simp only [collect,sum_mul,ite_mul,zero_mul,one_mul]
    rw [sum_comm]
    simp
  rw [sum_add_distrib,← one,← one G.v,← sum_add_distrib,mul_sum]
  apply sum_le_sum
  intro i _
  rw [← add_mul]
  exact mul_le_mul_of_nonneg_right (G.degree i) (sq_nonneg _)

theorem upper (x : I → ℝ) : energy G x ≤ 2*d*∑ i, (x i)^2 := by
  have h := mul_le_mul_of_nonneg_left (incidence G x) (by norm_num : (0:ℝ) ≤ 2)
  rw [mul_sum,← mul_assoc] at h
  apply le_trans _ h
  apply sum_le_sum
  intro e _
  unfold diff
  linarith [sq_nonneg (x (G.u e)+x (G.v e))]

-- The actual simultaneous update. Each unoriented edge is stored once.
def update (x y : I → ℝ) :=
  ∀ i, 2*d*(x i-y i) = net G.u G.v (diff G x) i

theorem pairing (x y : I → ℝ) (step : update G x y) (z : I → ℝ) :
    2*d*(∑ i, (x i-y i)*z i) = ∑ e, diff G x e * diff G z e := by
  have h := Terminal.adjoint G.u G.v (diff G x) z
  unfold dot at h
  rw [mul_sum]
  unfold update at step
  simp_rw [← mul_assoc,step]
  exact h

theorem preserve (hd : 0 < d) (x y : I → ℝ) (step : update G x y) :
    ∑ i, x i = ∑ i, y i := by
  have h := pairing G x y step (fun _ => 1)
  simp [diff,sum_sub_distrib,hd.ne'] at h
  exact sub_eq_zero.mp h

theorem descent (x y : I → ℝ) (step : update G x y) :
    energy G x ≤ 2*d*((∑ i, (x i)^2)-(∑ i, (y i)^2)) := by
  let z := fun i => x i - y i
  have a := pairing G x y step x
  have b := pairing G x y step z
  have c := upper G z
  have h : 2*∑ e, diff G x e*diff G z e ≤ energy G x + energy G z := by
    unfold energy
    rw [mul_sum,← sum_add_distrib]
    exact sum_le_sum fun e _ => by linarith [sq_nonneg (diff G x e-diff G z e)]
  have id : (∑ i, (x i)^2)-(∑ i, (y i)^2) =
      2*(∑ i, (x i-y i)*x i) - ∑ i, (z i)^2 := by
    rw [mul_sum,← sum_sub_distrib,← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by unfold z; ring
  rw [id]
  change 2*d*(∑ i, z i*z i) = _ at b
  unfold energy at *
  simp only [← sq] at a b
  linarith

-- Row differences need not be formed by the implementation.
def row (a : I → V → ℝ) (e : E) (j : V) := a (G.u e) j-a (G.v e) j
def walk (a : I → V → ℝ) (g : V → Bool) := (∑ e, val (row G a) g e)/d

theorem mean (hd : 0 < d) (a b : I → V → ℝ)
    (step : ∀ j, update G (fun i => a i j) (fun i => b i j)) :
    (∑ g, p V*walk G a g) ≤ 2*(phi a-phi b) := by
  have h := sum_le_sum (s := univ) (fun j _ => descent G _ _ (step j))
  unfold walk
  simp_rw [← mul_div_assoc,← sum_div,mul_sum]
  rw [sum_comm]
  simp_rw [second]
  rw [div_le_iff₀ hd]
  unfold energy diff at h
  rw [sum_comm,← mul_sum,sum_sub_distrib,sum_comm (f := fun j i => (a i j)^2),
    sum_comm (f := fun j i => (b i j)^2)] at h
  unfold phi Probe.norm row
  linarith

end
end Route1.Lazy
