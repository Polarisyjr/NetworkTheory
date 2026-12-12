import M169_Interior

namespace Route1.SampleCap
open Classical Finset Coins Orders Departures Interior
noncomputable section
variable {V E : Type} [Fintype E] {D δ p b : ℝ} {N : ℕ}
variable (G : Graph V E D) (x : E → Bool)

def selected := univ.filter fun e => x e = true
def row (v : V) := (selected x).filter fun e => touches G.u G.v v e

theorem count (hp : 0 < p) (v : V) :
    ((row G x v).card:ℝ) = p*(gross G {v} p x +
      ∑ e, if touches G.u G.v v e then (1:ℝ) else 0) := by
  unfold row selected gross
  rw [filter_filter,card_filter,Nat.cast_sum,← sum_add_distrib,mul_sum]
  apply sum_congr rfl
  intro i _
  simp only [incident,mem_singleton]
  unfold touches centered
  by_cases h : G.u i = v ∨ G.v i = v
  · cases a : x i <;> simp [a,h] <;> field_simp
  simp [h]

theorem cap (hp : 0 < p) (small : δ ≤ 1) (pos : 0 ≤ D) (hb : 1 ≤ b)
    (ne : 0 < N) (good : Good (scheme G) N p δ b x) (v : V) :
    ((row G x v).card:ℝ) ≤ 2*(p*D) := by
  have h : |gross G {v} p x| ≤ δ*D/2 := by
    simpa using amount G good hb ne (fun _ => v)
  rw [count G x hp v,mul_left_comm]
  apply mul_le_mul_of_nonneg_left _ hp.le
  linarith only [G.degree v,(abs_le.mp h).2,mul_le_mul_of_nonneg_right small pos,pos]

variable [Fintype V]
theorem all (B : ℕ) (fit : ∀ v, (row G x v).card ≤ B) :
    (selected x).card ≤ B*Fintype.card V := by
  have sub : selected x ⊆ univ.biUnion (row G x) := by
    intro e h
    exact mem_biUnion.mpr ⟨G.u e,mem_univ _,mem_filter.mpr ⟨h,Or.inl rfl⟩⟩
  refine (card_le_card sub).trans (card_biUnion_le.trans ?_)
  simpa only [sum_const,card_univ,smul_eq_mul,mul_comm] using
    (sum_le_sum (s := univ) fun v _ => fit v)

theorem block {T : ℕ} (hp : 0 < p) (small : δ ≤ 1) (pos : 0 ≤ D) (hb : 1 ≤ b)
    (ne : 0 < N) (budget : p*D ≤ T)
    (draw : Good (scheme G) N p δ b x ∨ (p = 1 ∧ ∀ e, x e = true)) :
    (selected x).card ≤ (2*T)*Fintype.card V := by
  apply all G x
  intro v
  rcases draw with good|⟨rfl,allOn⟩
  · have z := (cap G x hp small pos hb ne good v).trans
      (mul_le_mul_of_nonneg_left budget (by norm_num : (0:ℝ) ≤ 2))
    exact_mod_cast z
  have z := G.degree v
  rw [sum_boole] at z
  rw [one_mul] at budget
  have le : (univ.filter (touches G.u G.v v)).card ≤ T := by exact_mod_cast z.trans budget
  simp [row,selected,allOn]
  exact le.trans (by omega)

end
end Route1.SampleCap
