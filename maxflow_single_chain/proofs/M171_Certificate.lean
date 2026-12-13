import Mathlib.Tactic

namespace Route1.Certificate

open Finset Classical
noncomputable section

variable {V E : Type} [Fintype E]

structure Network (V E : Type) where
  a : E → V
  b : E → V
  s : V
  t : V
  distinct : s ≠ t
  u : E → ℝ

variable (G : Network V E)

def div (x : E → ℝ) (v : V) : ℝ :=
  ∑ e, ((if G.a e = v then x e else 0) - (if G.b e = v then x e else 0))

structure Flow (x : E → ℝ) (F : ℝ) : Prop where
  box : ∀ e, 0 ≤ x e ∧ x e ≤ G.u e
  balance : ∀ v, div G x v = (if G.s = v then F else 0) - (if G.t = v then F else 0)

def Cut (S : Finset V) := G.s ∈ S ∧ G.t ∉ S

def cap (S : Finset V) :=
  ∑ e, if G.a e ∈ S ∧ G.b e ∉ S then G.u e else 0

def flux (x : E → ℝ) (S : Finset V) (e : E) :=
  (if G.a e ∈ S then x e else 0) - (if G.b e ∈ S then x e else 0)

variable {G} {x : E → ℝ} {F : ℝ} {S : Finset V}

theorem value (f : Flow G x F) (s : Cut G S) :
    F = ∑ e, flux G x S e := by
  have h := sum_congr (s₁ := S) rfl (fun v _ => f.balance v)
  unfold div at h
  rw [sum_comm] at h
  simpa [flux,sum_sub_distrib,s.1,s.2] using h.symm

theorem weak (f : Flow G x F) (s : Cut G S) : F ≤ cap G S := by
  rw [value f s]
  apply sum_le_sum
  intro e _
  have h := f.box e
  by_cases a : G.a e ∈ S <;> by_cases b : G.b e ∈ S <;>
    simp [flux,a,b,h.1,h.2]

theorem saturated (f : Flow G x F) (s : Cut G S)
    (out : ∀ e, G.a e ∈ S → G.b e ∉ S → x e = G.u e)
    (back : ∀ e, G.b e ∈ S → G.a e ∉ S → x e = 0) :
    F = cap G S := by
  rw [value f s]
  apply sum_congr rfl
  intro e _
  by_cases a : G.a e ∈ S
  · by_cases b : G.b e ∈ S
    · simp [flux,a,b]
    simp [flux,a,b,out e a b]
  by_cases b : G.b e ∈ S
  · simp [flux,a,b,back e b a]
  simp [flux,a,b]

theorem optimal (f : Flow G x F) (s : Cut G S) (eq : F = cap G S) :
    (∀ y H, Flow G y H → H ≤ F) ∧ (∀ A, Cut G A → cap G S ≤ cap G A) := by
  exact ⟨fun _ _ g => (weak g s).trans_eq eq.symm,
    fun _ a => eq.symm.trans_le (weak f a)⟩

-- The two choices for each original edge are x and u-x. The return
-- edge contributes F at t and U-F at s. Left supply is IN-capacity.
def ledger (G : Network V E) (x : E → ℝ) (F U : ℝ) (v : V) : Prop :=
  (∑ e, ((if G.a e = v then x e else 0) +
      (if G.b e = v then G.u e-x e else 0))) +
      (if G.t = v then F else 0) + (if G.s = v then U-F else 0) =
    (∑ e, if G.b e = v then G.u e else 0) + (if G.s = v then U else 0)

theorem decode (box : ∀ e, 0 ≤ x e ∧ 0 ≤ G.u e-x e) {U : ℝ}
    (bill : ∀ v, ledger G x F U v) : Flow G x F := by
  refine ⟨fun e => ⟨(box e).1,sub_nonneg.mp (box e).2⟩,?_⟩
  intro v
  have h := bill v
  unfold ledger at h
  have edge (e : E) : (if G.b e = v then G.u e-x e else 0) =
      (if G.b e = v then G.u e else 0) - (if G.b e = v then x e else 0) := by
    split <;> simp
  simp_rw [edge] at h
  rw [sum_add_distrib,sum_sub_distrib] at h
  unfold div
  rw [sum_sub_distrib]
  by_cases a : G.s = v <;> simp only [a,if_true,if_false] at * <;> linarith

end
end Route1.Certificate
