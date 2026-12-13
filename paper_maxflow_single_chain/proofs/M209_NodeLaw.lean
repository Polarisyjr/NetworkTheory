import M206_CoreExpansion
import M208_Evolve
import M192_StaticCalls

namespace Route1.NodeLaw
open Finset Classical Evolve AdaptiveRound Decision Replay Centered OuterPorts
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {D : ℤ}

-- We charge even the existence of an expansion failure
-- among ALL cores meeting the local height conditions.
def bad (G : Lazy.Graph I E (D:ℝ)) (t : ℕ) (R : Finset I) : ℝ :=
  if ∃ (C X : Finset I) (h : I → ℤ), C ⊆ R ∧ X ⊆ C ∧ 2*X.card ≤ C.card ∧
      (∀ i ∈ C, HeightCut.q (core G C) h (8*t) (8*t) i ≤ 16*D) ∧
      16*(t:ℤ)*(∑ e, HeightCut.width (core G C) X e) < 3*D*X.card
  then 1 else 0

def finish (G : Lazy.Graph I E (D:ℝ)) (t : ℕ) (R : Finset I) : ℝ :=
  if 128*t*(Fintype.card I-R.card) ≥ Fintype.card I then 0 else bad G t R

variable (G : Lazy.Graph I E (D:ℝ)) (p : ℝ)

theorem safe (hd : 0 < D) (L : List (Finset I)) (R : Finset I) (t : ℕ)
    (time : L.length ≤ t) (low : phi (state G L R) ≤ 1/16) : bad G t R = 0 := by
  apply if_neg
  rintro ⟨C,X,h,sub,inside,half,quiet,fail⟩
  exact (not_lt_of_ge low) (CoreExpansion.fault G L R C hd sub t time h quiet X inside half fail)

theorem prob (a : I → I → ℝ) (j : ℕ) :
    0 ≤ Checkpoints.accept a j ∧ Checkpoints.accept a j ≤ 1 := by
  rw [Checkpoints.repeated]
  have h : 0 ≤ ∑ g, Probe.p I * Probe.quiet a g := by
    apply sum_nonneg
    intro g _
    apply mul_nonneg (Probe.unit _)
    unfold Probe.quiet
    split <;> norm_num
  have k : ∑ g, Probe.p I * Probe.quiet a g ≤ 1 := by
    apply le_trans _ (Probe.total I).le
    apply sum_le_sum
    intro g _
    apply mul_le_of_le_one_right (Probe.unit _)
    unfold Probe.quiet
    split <;> norm_num
  exact ⟨pow_nonneg h _,pow_le_one₀ h k⟩

-- n remaining decisions, t completed decisions, j current checkpoint
-- exponent. The choice to probe uses only the observed state.
abbrev Schedule (I : Type) := ℕ → Finset I → Bool

def risk (probe : Schedule I) : ℕ → ℕ → ℕ → List (Finset I) → Finset I → ℝ
  | 0,t,_,_,R => finish G t R
  | n+1,t,j,L,R =>
    if 128*t*(Fintype.card I-R.card) ≥ Fintype.card I then 0 else
    let a := state G L R
    let q := if probe t R then Checkpoints.accept a (12*j) else 0
    let k := if probe t R then j+1 else j
    q*bad G t R + (1-q)*(∑ g, Probe.p I *
      risk probe n (t+1) k (history G p L R g) (active G p L R g))

theorem seed (N : ℕ) (room : Fintype.card I ≤ N) :
    phi (state G [] univ) ≤ N := by
  let F := matrix G []
  have pt (j : I) : ∑ i, (rows F univ i j)^2 ≤ 1 := by
    let m := Centered.mean univ (fun k => F k j)
    have a (i) : (rows F univ i j)^2 + 2*m*rows F univ i j ≤ (F i j)^2 := by
      have eq : rows F univ i j = F i j-m := by simp [rows,center,m]
      rw [eq]
      linarith [sq_nonneg m]
    have h := sum_le_sum (s := univ) fun i _ => a i
    have z : ∑ i, rows F univ i j = 0 := Centered.total _ _
    rw [sum_add_distrib,← mul_sum,z,mul_zero,add_zero] at h
    simpa [F,matrix,run,ite_pow] using h
  unfold phi Probe.norm state
  rw [sum_comm]
  have s := sum_le_sum (s := univ) fun j _ => pt j
  simp only [sum_const,card_univ,nsmul_eq_mul,mul_one] at s
  exact s.trans (by exact_mod_cast room)

end
end Route1.NodeLaw
