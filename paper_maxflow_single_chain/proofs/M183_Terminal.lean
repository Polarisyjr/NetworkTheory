import M146_Quiet

namespace Route1.Terminal
open Coarea Quiet Finset
noncomputable section
open Classical
variable {V E F : Type} [Fintype V] [Fintype E] [Fintype F]

def collect {A : Type} [Fintype A] (p : A → V) (g : A → ℝ) (J : ℝ) (v : V) :=
  ∑ u, if p u = v then J*g u else 0

theorem projected (p : V → V) (g : V → ℝ) (J : ℝ) (x : V → ℝ) :
    dot (collect p g J) x = J * dot g (x ∘ p) := by
  unfold collect dot
  simp only [sum_mul,ite_mul,zero_mul]
  rw [sum_comm,mul_sum]
  simp [mul_assoc]

variable (a b : F → V) (w f : F → ℝ)
def net (v : V) := collect a f 1 v - collect b f 1 v

theorem adjoint (x : V → ℝ) :
    dot (net a b f) x = ∑ e, f e * (x (a e)-x (b e)) := by
  unfold dot net collect
  simp only [sub_mul,sum_mul,ite_mul,zero_mul,one_mul,sum_sub_distrib]
  rw [sum_comm,sum_comm (f := fun v e => if b e = v then f e * x v else 0)]
  simp [mul_sub,sum_sub_distrib]

theorem feasible (cap : ∀ e, |f e| ≤ w e) (x : V → ℝ) :
    |dot (net a b f) x| ≤ tv a b w x := by
  rw [adjoint]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum ?_)
  intro e _
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_right (cap e) (abs_nonneg _)

theorem quiet (I : Input V E) (p : V → V)
    (cap : ∀ e, |f e| ≤ w e) (balance : collect p I.g I.J = net a b f)
    (upper : ∀ S, tv a b w (ind S) ≤ 2*tv I.a I.b I.w (ind S ∘ p)) :
    EndTest I p := by
  intro S
  rw [← projected,balance]
  exact (feasible a b w f cap _).trans (upper S)

theorem violation (g : V → ℝ) (S : Set V)
    (pos : 0 < dot (fun v => g v - net a b f v) (ind S))
    (outgoing : ∀ e, a e ∈ S → b e ∉ S → f e = w e)
    (incoming : ∀ e, b e ∈ S → a e ∉ S → f e = -w e) :
    tv a b w (ind S) < dot g (ind S) := by
  have sat : dot (net a b f) (ind S) = tv a b w (ind S) := by
    rw [adjoint]
    apply sum_congr rfl
    intro e _
    by_cases u : a e ∈ S <;> by_cases v : b e ∈ S
    · simp [ind,u,v]
    · simp [ind,u,v,outgoing e u v]
    · simp [ind,u,v,incoming e v u]
    · simp [ind,u,v]
  rw [← sat]
  unfold dot at *
  simpa only [sub_mul,sum_sub_distrib,sub_pos] using pos

end
end Route1.Terminal
