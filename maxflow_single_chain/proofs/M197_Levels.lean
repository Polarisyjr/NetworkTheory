import M195_Decision

namespace Route1.Levels
open Finset Classical Lazy Decision
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {d : ℝ}

def level (w : I → ℝ) (a : ℝ) := univ.filter (fun i => a ≤ w i)
def clip (w : I → ℝ) (b : ℝ) (i : I) := max (w i - b) 0
def size (S : Finset I) := ∑ i, mark S i
def mass (S : Finset I) (w : I → ℝ) := ∑ i, mark S i*w i
def variation (G : Graph I E d) (w : I → ℝ) := ∑ e, |diff G w e|

variable (G : Graph I E d)
omit [Fintype I] in
theorem positive (w : I → ℝ) : 0 ≤ variation G w :=
  sum_nonneg fun _ _ => abs_nonneg _

theorem peel (w : I → ℝ) (b a : ℝ) (lt : b < a)
    (gap : ∀ i, b < w i → a ≤ w i) :
    (∑ i, clip w b i) = (∑ i, clip w a i) + (a-b)*size (level w a) ∧
    variation G (clip w b) =
      variation G (clip w a) + (a-b)*variation G (mark (level w a)) := by
  have one (i) : clip w b i = clip w a i + (a-b)*mark (level w a) i := by
    by_cases h : b < w i
    · have q := gap i h
      simp [clip,mark,level,q,max_eq_left (sub_nonneg.mpr q),
        max_eq_left (sub_nonneg.mpr h.le)]
    · have q : ¬a ≤ w i := by linarith
      simp [clip,mark,level,q,max_eq_right (sub_nonpos.mpr (le_of_not_gt h)),
        max_eq_right (sub_nonpos.mpr (le_of_not_ge q))]
  have two (i j) :
      |clip w b i-clip w b j| = |clip w a i-clip w a j| +
        (a-b)*|mark (level w a) i - mark (level w a) j| := by
    rw [one,one j]
    simp only [clip,mark,level,mem_filter,mem_univ,true_and]
    split <;> split
    · simp
    · rename_i hi hj
      have j0 : max (w j-a) 0 = 0 := max_eq_right (by linarith)
      rw [j0]
      have i0 := le_max_right (w i-a) 0
      simp [abs_of_nonneg i0,abs_of_nonneg (show 0 ≤ max (w i-a) 0 + (a-b) by linarith)]
    · rename_i hi hj
      have i0 : max (w i-a) 0 = 0 := max_eq_right (by linarith)
      rw [i0]
      have j0 := le_max_right (w j-a) 0
      simp [abs_of_nonneg j0,abs_of_nonneg (show 0 ≤ max (w j-a) 0 + (a-b) by linarith)]
      rw [abs_of_nonpos (by linarith)]
      ring
    · simp
  constructor
  · simp only [one,sum_add_distrib,← mul_sum,size]
  unfold variation diff
  simp_rw [two,sum_add_distrib,← mul_sum]

-- The first attained level above the floor that passes the width
-- test still has at least the target mass. Ties move together.
theorem scan (w : I → ℝ) (r T : ℝ) (hr : 0 < r) (ht : 0 ≤ T)
    (b : ℝ) (hb : 0 ≤ b)
    (budget : variation G (clip w b) < r*((∑ i, clip w b i)-T)) :
    ∃ a ∈ univ.image w, b < a ∧ T ≤ mass (level w a) w ∧
      variation G (mark (level w a)) ≤ r*size (level w a) := by
  suffices ∀ s : Finset ℝ, ∀ c : ℝ, 0 ≤ c →
      s = (univ.image w).filter (fun x => c < x) →
      variation G (clip w c) < r*((∑ i, clip w c i)-T) →
      ∃ a ∈ univ.image w, c < a ∧ T ≤ mass (level w a) w ∧
        variation G (mark (level w a)) ≤ r*size (level w a) from
    this _ b hb rfl budget
  intro s
  induction s using Finset.strongInductionOn with
  | _ s ih =>
    intro c hc eq cost
    have ht' : T < ∑ i, clip w c i :=
      sub_pos.mp (pos_of_mul_pos_right ((positive G _).trans_lt cost) hr.le)
    have mem (i) (h : c < w i) : w i ∈ s := by
      rw [eq]
      exact mem_filter.mpr ⟨mem_image_of_mem _ (mem_univ _),h⟩
    have ne : s.Nonempty := by
      by_contra h
      have all (i) : clip w c i = 0 :=
        max_eq_right (sub_nonpos.mpr (le_of_not_gt fun hi => h ⟨_,mem i hi⟩))
      simp only [all,sum_const_zero] at ht'
      exact (not_lt_of_ge ht) ht'
    let a := s.min' ne
    have ha : a ∈ s := min'_mem _ _
    have both := mem_filter.mp (eq ▸ ha : a ∈ (univ.image w).filter (fun x => c < x))
    have g (i) (h : c < w i) : a ≤ w i := min'_le _ _ (mem i h)
    by_cases ok : variation G (mark (level w a)) ≤ r*size (level w a)
    · refine ⟨a,both.1,both.2,ht'.le.trans ?_,ok⟩
      apply sum_le_sum
      intro i _
      by_cases h : c < w i
      · simp [clip,mark,level,g i h,max_eq_left (sub_nonneg.mpr h.le),hc]
      · have q : ¬a ≤ w i := not_le.mpr (lt_of_le_of_lt (le_of_not_gt h) both.2)
        simp [clip,mark,level,q,max_eq_right (sub_nonpos.mpr (le_of_not_gt h))]
    have sub : (univ.image w).filter (fun x => a < x) ⊂ s := by
      refine ⟨?_, fun h => (lt_irrefl a) (mem_filter.mp (h ha)).2⟩
      intro x hx
      rw [eq]
      exact mem_filter.mpr ⟨(mem_filter.mp hx).1,both.2.trans (mem_filter.mp hx).2⟩
    obtain ⟨u,v⟩ := peel G w c a both.2 g
    rw [u,v] at cost
    have next : variation G (clip w a) < r*((∑ i, clip w a i)-T) := by
      linarith [mul_lt_mul_of_pos_left (lt_of_not_ge ok) (sub_pos.mpr both.2)]
    obtain ⟨t,m,l,h⟩ := ih _ sub a (hc.trans both.2.le) rfl next
    exact ⟨t,m,both.2.trans l,h⟩

end
end Route1.Levels
