import M194_Lazy

namespace Route1.Decision
open Finset Classical Probe AdaptiveRound Lazy
noncomputable section
variable {I E V : Type} [Fintype I] [Fintype E] [Fintype V] {d p2 : ℝ}

-- Keep zero rows at discarded indices so the ambient space stays fixed.
def mark (S : Finset I) (i : I) : ℝ := if i ∈ S then 1 else 0

theorem recenter (a b : I → V → ℝ) (S : Finset I) (mu : V → ℝ)
    (after : ∀ i j, b i j = if i ∈ S then 0 else a i j-mu j)
    (center : ∀ j, ∑ i, b i j = 0) :
    ∑ i, mark S i*Probe.norm a i ≤ phi a-phi b := by
  have point (i j) : mark S i*(a i j)^2 + (b i j)^2 + 2*mu j*b i j ≤ (a i j)^2 := by
    rw [after]
    unfold mark
    split <;> nlinarith [sq_nonneg (mu j)]
  have column (j) :
      (∑ i, mark S i*(a i j)^2) + (∑ i, (b i j)^2) ≤ ∑ i, (a i j)^2 := by
    have h := sum_le_sum (s := univ) fun i _ => point i j
    simpa only [sum_add_distrib,← mul_sum,center,mul_zero,add_zero] using h
  have u := sum_le_sum (s := univ) fun j _ => column j
  rw [sum_add_distrib,sum_comm,sum_comm (f := fun j i => (b i j)^2),
    sum_comm (f := fun j i => (a i j)^2)] at u
  unfold phi Probe.norm
  simp_rw [mul_sum]
  exact le_sub_iff_add_le.mpr u

variable (G : Graph I E d) (a : I → V → ℝ)

-- One outcome, with the sweep certificate supplied by the sorted
-- threshold scan. The averaging branch uses the incidence update.
inductive Outcome (p2 : ℝ) (g : V → Bool) :
    ℝ → (I → ℝ) → (I → V → ℝ) → Prop
  | average (b : I → V → ℝ)
      (test : p2*(∑ i, val a g i) ≤ 128*walk G a g)
      (step : ∀ j, update G (fun i => a i j) (fun i => b i j)) :
      Outcome p2 g 1 (fun _ => 0) b
  | remove (S : Finset I) (b : I → V → ℝ) (mu : V → ℝ)
      (test : (∑ i, val a g i) ≤ 4*∑ i, mark S i*val a g i)
      (after : ∀ i j, b i j = if i ∈ S then 0 else a i j-mu j)
      (center : ∀ j, ∑ i, b i j = 0) :
      Outcome p2 g 0 (mark S) b

omit [Fintype I] in
theorem nonneg (hd : 0 < d) (g : V → Bool) : 0 ≤ walk G a g :=
  div_nonneg (sum_nonneg fun _ _ => sq_nonneg _) hd.le

def round (hd : 0 < d) (f : (V → Bool) → ℝ)
    (m : (V → Bool) → I → ℝ) (b : (V → Bool) → I → V → ℝ)
    (result : ∀ g, Outcome G a p2 g (f g) (m g) (b g)) :
    Round a p2 where
  avg := f
  mask := m
  energy := walk G a
  next := fun g => phi (b g)
  coin := by
    intro g
    have h := result g
    generalize f g = t, m g = u, b g = y at h ⊢
    cases h <;> norm_num
  part := by
    intro g i
    have h := result g
    generalize f g = t, m g = u, b g = y at h ⊢
    cases h
    · norm_num
    unfold mark
    split <;> norm_num
  test := by
    intro g
    have h := result g
    generalize f g = t, m g = u, b g = y at h ⊢
    cases h with
    | average _ test _ => simpa using test
    | remove => simp; linarith [nonneg G a hd g]
  sweep := by
    intro g
    have h := result g
    generalize f g = t, m g = u, b g = y at h ⊢
    cases h with
    | average => simp
    | remove _ _ _ test _ _ => simpa using test
  mean := by
    intro g
    dsimp only
    have h := result g
    generalize f g = t, m g = u, b g = y at h ⊢
    cases h with
    | average _ _ step => simpa using Lazy.mean G hd a y step
    | remove S _ mu _ after center =>
      have pos : 0 ≤ ∑ i, mark S i*Probe.norm a i := sum_nonneg fun i _ =>
        mul_nonneg (by unfold mark; split <;> norm_num)
          (sum_nonneg fun _ _ => sq_nonneg _)
      linarith [recenter a y S mu after center]
  remove := by
    intro g
    dsimp only
    have h := result g
    generalize f g = t, m g = u, b g = y at h ⊢
    cases h with
    | average _ _ step =>
      have pos : 0 ≤ ∑ g, p V*walk G a g :=
        sum_nonneg (fun g _ => mul_nonneg (unit V) (nonneg G a hd g))
      simp only [zero_mul,sum_const_zero]
      linarith [Lazy.mean G hd a y step]
    | remove S _ mu _ after center => exact recenter a y S mu after center

theorem decrease (hd : 0 < d) (f : (V → Bool) → ℝ)
    (m : (V → Bool) → I → ℝ) (b : (V → Bool) → I → V → ℝ)
    (result : ∀ g, Outcome G a p2 g (f g) (m g) (b g))
    (pos : 0 < p2) (small : p2 ≤ 1) (large : 0 < phi a) :
    (∑ g, p V*phi (b g)) ≤ (1-p2/49152)*phi a :=
  progress (round G a hd f m b result) pos small large

end
end Route1.Decision
