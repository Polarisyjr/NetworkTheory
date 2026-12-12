import M210_NodeBound
import M214_Recursion

namespace Route1.StaticNode
open Finset Classical Split NodeLaw Recursion
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {D : ℤ}
variable (G : Lazy.Graph I E (D:ℝ))
def rounds (h : ℕ) := 17*h*49152*(512*h)^2
def psi (h : ℕ) : ℝ := 1/(512*h)

theorem range (h : ℕ) (pos : 0 < h) : 0 < psi h ∧ psi h ≤ 1 := by
  unfold psi
  have u : (1:ℝ) ≤ h := by exact_mod_cast pos
  exact ⟨by positivity, (div_le_iff₀ (by positivity)).mpr (by linarith)⟩

theorem bound (hd : 0 < D) (probe : Schedule I) {N h : ℕ}
    (big : 16 ≤ N) (room : Fintype.card I ≤ N) (binary : N ≤ 2^h) :
    risk G (psi h) probe (rounds h) 0 (10*h+1) [] univ ≤ 1/(N:ℝ)^8 := by
  have pos : 0 < h := by
    by_contra! u
    rw [show h = 0 by omega,pow_zero] at binary
    omega
  obtain ⟨p,q⟩ := range h pos
  have bits : (N:ℝ) ≤ Real.exp h := by
    have u : (2:ℝ) ≤ Real.exp 1 := by linarith [Real.add_one_le_exp 1]
    apply le_trans (show (N:ℝ) ≤ 2^h by exact_mod_cast binary)
    simpa [← Real.exp_nat_mul] using pow_le_pow_left₀ (by norm_num) u h
  apply NodeBound.node G _ _ hd p (by nlinarith) big room bits binary
  have eq : ((rounds h):ℝ)*(psi h^2/49152) = 17*h := by
    unfold rounds psi
    push_cast
    field_simp
    ring
  rw [eq]
  linarith [Nat.cast_nonneg (α := ℝ) h]

abbrev Work (h : ℕ) := Tree (16*psi h*D) (128*rounds h)

variable {h t : ℕ} {L : List (Finset I)} {R : Finset I} {a b : ℝ} {v w : ℕ}
theorem fork (hd : 0 < D) (ph : 0 < h) (r : Reach G (psi h) t L R)
    (stop : Fintype.card I ≤ 128*t*(Fintype.card I-R.card)) (ht : 0 < t) (cap : t ≤ rounds h)
    (left : Work (D := D) h R.card a v)
    (right : Work (D := D) h (Fintype.card I-R.card) b w) :
    Work (D := D) h (Fintype.card I) (Levels.variation G (Decision.mark R)+a+b)
      (Fintype.card I+v+w) := by
  obtain ⟨c,f⟩ := Split.recurse G _ hd (range h ph).1 r stop ht
  have z := f.trans (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left 128 cap))
  have size := card_le_univ R
  unfold Price at c
  rcases le_total R.card (Fintype.card I-R.card) with l|l
  · rw [min_eq_left l] at c z
    have eq : R.card+(Fintype.card I-R.card) = Fintype.card I := by omega
    have out := Tree.both left right l (eq.le.trans z) _ c
    rw [eq] at out
    exact out
  rw [min_eq_right l] at c z
  have eq : Fintype.card I-R.card+R.card = Fintype.card I := by omega
  have out := Tree.both right left l (eq.le.trans z) _ c
  rw [eq,add_right_comm,add_right_comm (Fintype.card I)] at out
  exact out

theorem emit (hd : 0 < D) (ph : 0 < h) (r : Reach G (psi h) t L R)
    (stay : 128*t*(Fintype.card I-R.card) < Fintype.card I) (ht : 0 < t)
    (C : Finset I) (run : Trims.Chain G (8*t) R C)
    (child : Work (D := D) h (Fintype.card I-C.card) a v) :
    Work (D := D) h (Fintype.card I) (Levels.variation G (Decision.mark C)+a)
      (Fintype.card I+v) := by
  obtain ⟨u,y⟩ := range h ph
  obtain ⟨c,f,_⟩ := Split.output G _ hd u y r stay ht C run
  have l : Fintype.card I-C.card ≤ C.card := by omega
  unfold Price at c
  rw [min_eq_right l] at c
  have out := Tree.emit child _ l _ c
  rw [Nat.sub_add_cancel (card_le_univ C)] at out
  exact out

end
end Route1.StaticNode
