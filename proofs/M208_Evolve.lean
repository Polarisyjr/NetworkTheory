import M207_ActiveRows

namespace Route1.Evolve
open Finset Classical Lazy Decision Levels Replay Centered AdaptiveRound SweepCut
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {d : ℝ}
variable (G : Graph I E d) (p : ℝ) (L : List (Finset I)) (R : Finset I)

def state := rows (matrix G L) R
def Z (g : I → Bool) := ∑ i, Probe.val (state G L R) g i
def test (g : I → Bool) := p^2*Z G L R g ≤ 128*Lazy.walk (induced G R) (state G L R) g
def floor (g : I → Bool) := Z G L R g / (8*size R)
def cut (g : I → Bool) :=
  let x := Projected.side (Projected.project (state G L R) g)
  let U := good (induced G R) x p (floor G L R g)
  if h : U.Nonempty then level (Capture.square x) (U.min' h) else ∅

def history (g : I → Bool) := if test G p L R g then R::L else L
def active (g : I → Bool) := if test G p L R g then R else R \ cut G p L R g
def flag (g : I → Bool) : ℝ := if test G p L R g then 1 else 0
def mask (g : I → Bool) : I → ℝ :=
  if test G p L R g then fun _ => 0 else mark (Rᶜ ∪ cut G p L R g)
def next (g : I → Bool) := state G (history G p L R g) (active G p L R g)

theorem length (g : I → Bool) : (history G p L R g).length ≤ L.length+1 := by
  unfold history
  split <;> simp

theorem take (hd : 0 < d) (hp : 0 < p) (g : I → Bool) (fail : ¬test G p L R g) :
    cert (induced G R) (Projected.side (Projected.project (state G L R) g))
      R p (cut G p L R g) ∧
    Outcome (induced G R) (state G L R) (p^2) g 0
      (mark (Rᶜ ∪ cut G p L R g)) (state G L (R \ cut G p L R g)) := by
  have live (i) (hi : i ∉ R) (j) : state G L R i j = 0 := by simp [state,rows,center,hi]
  have n : R.Nonempty := by
    by_contra h
    have z : Z G L R g = 0 := by
      have e (i) : i ∉ R := fun mem => h ⟨i,mem⟩
      simp [Z,Probe.val,Signs.scalar,live _ (e _)]
    apply fail
    rw [test,z,mul_zero]
    exact mul_nonneg (by norm_num) (Decision.nonneg _ _ hd _)
  have a : 0 < size R := by
    simp only [size,mark,← sum_filter,filter_mem_eq_inter,univ_inter,sum_const,nsmul_eq_mul,
      mul_one]
    exact_mod_cast card_pos.mpr n
  have fl : 8*size R*floor G L R g = Z G L R g :=
    mul_div_cancel₀ _ (by positivity)
  obtain ⟨ne,ok,done⟩ := Projected.remove (induced G R) (state G L R) g R live
    (fun j => Centered.total _ _) p _ hp hd (lt_of_not_ge fail) fl
  unfold cut
  dsimp only
  rw [dif_pos ne]
  refine ⟨ok,?_⟩
  obtain ⟨mu,eq⟩ := ActiveRows.after R (matrix G L) (cut G p L R g)
  unfold cut at eq
  dsimp only at eq
  rw [dif_pos ne] at eq
  exact done _ mu eq (fun j => Centered.total _ _)

theorem decision (hd : 0 < d) (hp : 0 < p) (g : I → Bool) :
    Outcome (induced G R) (state G L R) (p^2) g
      (flag G p L R g) (mask G p L R g) (next G p L R g) := by
  by_cases h : test G p L R g
  · simp only [flag,mask,next,history,active,if_pos h]
    exact Outcome.average _ h (ActiveRows.average G R hd L)
  simp only [flag,mask,next,history,active,if_neg h]
  exact (take G p L R hd hp g h).2

def record (hd : 0 < d) (hp : 0 < p) : Round (state G L R) (p^2) :=
  Decision.round (induced G R) (state G L R) hd (flag G p L R) (mask G p L R)
    (next G p L R) (decision G p L R hd hp)

theorem down (hd : 0 < d) (hp : 0 < p) (g : I → Bool) :
    phi (next G p L R g) ≤ phi (state G L R) := by
  let u := record G p L R hd hp
  have upper := u.remove g
  have z : 0 ≤ ∑ i, u.mask g i * Probe.norm (state G L R) i :=
    sum_nonneg fun i _ => mul_nonneg (u.part g i).1 (sum_nonneg fun _ _ => sq_nonneg _)
  exact sub_nonneg.mp (z.trans upper)

end
end Route1.Evolve
