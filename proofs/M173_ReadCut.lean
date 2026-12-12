import M143_Slack
import M172_Threshold

namespace Route1.ReadCut

open Certificate Threshold Finset Classical
noncomputable section

theorem support {I : Type} (T : Finset I) (s f : I → ℝ) {V R l b m : ℝ}
    (nonneg : 0 ≤ V) (unit : ∀ e ∈ T, 1 ≤ f e) (low : ∀ e ∈ T, -V ≤ s e)
    (phase : l*(∑ e ∈ T, f e*s e) ≤ 50*b*m)
    (last : 128*b*m ≤ l*R) (pos : 0 < l) (hr : 0 < R)
    (debt : 32*V*(∑ e ∈ T, f e) ≤ R) :
    ∀ e ∈ T, s e ≤ R/2 := by
  have g : 128*(∑ e ∈ T, f e*s e) ≤ 50*R := by
    apply le_of_mul_le_mul_left _ pos
    linarith
  have a := Slack.absolute T s f nonneg unit low
  intro e he
  have c := single_le_sum (f := fun i => |s i|) (fun i _ => abs_nonneg _) he
  linarith [le_abs_self (s e)]

variable {V E : Type} [Fintype E] {G : Network V E} {x : E → ℝ} {F R A : ℝ}

-- Each supported choice may be loose by R/2. Costs are within R of
-- their base values, and feasibility violation is at most R/2.
def dual (p : V → ℝ) (q : E → ℝ) (r : ℝ)
    (tail : ∀ e, p (G.a e) - q e ≤ 2*A+R+R/2)
    (head : ∀ e, p (G.b e) - q e ≤ 2*A+R+R/2)
    (used : ∀ e, 0 < x e → 2*A-R/2 ≤ p (G.a e) - q e)
    (free : ∀ e, x e < G.u e → 2*A-R/2 ≤ p (G.b e) - q e)
    (back : p G.t - r ≤ A+R+R/2)
    (slack : F < ∑ e, G.u e → 2*A-R/2 ≤ p G.s - r) :
    Dual G x F p (2*R) A := by
  have w := widen q r (R/2) (R/2) tail head used free back slack
  rw [show R+R/2+R/2 = 2*R by ring] at w
  exact w

-- The empty bin can be chosen before the existence proof supplies x.
theorem readout [Fintype V] (G : Network V E) (p : V → ℝ)
    {N D : ℕ} (extra : Fintype.card V+2 ≤ N) (mass : 3 ≤ D)
    (pos : 0 < R) (eq : A = 1+R*((N:ℝ)-1)*D) :
    ∃ i < Fintype.card V, ∀ x F, Flow G x F → Dual G x F p (2*R) A →
      let S := Threshold.read G p (2*R) i
      Cut G S ∧ F = cap G S ∧
        (∀ y H, Flow G y H → H ≤ F) ∧ (∀ Y, Cut G Y → cap G S ≤ cap G Y) := by
  have hp : 0 < 2*R := by positivity
  obtain ⟨i,hi,empty⟩ := gap p G.s hp
  refine ⟨i,hi,?_⟩
  intro x F f z
  have h := extract f z hp (early extra mass pos eq) i hi empty
  exact ⟨h.1,h.2,optimal f h.1 h.2⟩

end
end Route1.ReadCut
