import M98_Relay
import M156_Reports

namespace Route1.Readout

open Blocks Marks

def Silent (w eps : ℝ) (d : ℤ) : Prop :=
  ∃ (x y : ℤ) (r j : ℕ), 0 < r ∧ (r = 1 ∨ w*r ≤ eps) ∧
    x-y = d ∧ (x+j)/r = (y+j)/r

theorem absent {V E : Type} [Fintype E] {n t : ℕ} {h τ eps : ℝ}
    (B : Reports.Block V E n t h τ) (i : Fin n) (e : E)
    (small : B.r e = 1 ∨ B.w e * B.r e ≤ eps) (miss : e ∉ B.out i) :
    Silent (B.w e) eps (B.x e - B.y e) := by
  obtain ⟨_,all,_⟩ := exact_output _ _ _ _ (B.run i) (begin_query _ _ _ _ _ _ B.reps)
  refine ⟨_,_,_,B.shift i e,B.width e,small,rfl,(B.align i e).mp ?_⟩
  by_contra ne
  exact miss ((all e).mpr ⟨Set.mem_univ _,ne⟩)

variable {w eps : ℝ} {l r k : ℕ} {p : ℕ → ℤ}

theorem one (hw : 0 ≤ w) (he : 0 ≤ eps) {a b : ℤ} (z : Silent w eps (a-b)) :
    |w*(a:ℝ)-w*(b:ℝ)| ≤ eps := by
  obtain ⟨x,y,u,j,hu,small,equal,col⟩ := z
  have h := same x y (j:ℤ) (u:ℤ) (by exact_mod_cast hu) col
  rw [equal] at h
  rcases small with rfl|s
  · have e : a = b := by omega
    simpa [e]
  have v : |(a : ℝ)-b| ≤ u := by exact_mod_cast h.le
  rw [← mul_sub, abs_mul, abs_of_nonneg hw]
  exact (mul_le_mul_of_nonneg_left v hw).trans s

def AllSilent (p : ℕ → ℤ) (w eps : ℝ) (l r k : ℕ) :=
  ∀ j ≤ k, ∀ a, 2^j ∣ a → l ≤ a → a+2^j ≤ r → Silent w eps (p (a+2^j)-p a)

theorem quiet_tree (hw : 0 ≤ w) (he : 0 ≤ eps) (z : AllSilent p w eps l r k)
    (j a : ℕ) (hj : j ≤ k) (align : 2^j ∣ a) :
    Quiet (fun i => w*(p i:ℝ)) eps l r j a := by
  have top := z j hj a align
  induction j generalizing a with
  | zero =>
    rw [Quiet]
    simp only [pow_zero] at top
    intro hl hr
    rw [abs_sub_comm]
    exact one hw he (top hl hr)
  | succ j ih =>
    rw [Quiet]
    have dv : 2^j ∣ a := dvd_trans (pow_dvd_pow 2 (by omega : j ≤ j+1)) align
    have lo : j ≤ k := by omega
    have right := dvd_add dv (dvd_refl _)
    refine ⟨?_,ih _ lo dv (z j lo a dv),ih _ lo right (z j lo _ right)⟩
    intro hl hr
    rw [abs_sub_comm]
    exact one hw he (top hl hr)

-- Two halves of the padded axis, no query at the artificial root.
theorem interval_bound (hw : 0 ≤ w) (he : 0 ≤ eps) (z : AllSilent p w eps l r k)
    (lr : l ≤ r) (endtime : r ≤ 2^(k+1)) :
    |w*(p l:ℝ)-w*(p r:ℝ)| ≤ 2*((k:ℝ)+1)*eps := by
  have u := quiet_tree hw he z k 0 le_rfl (dvd_zero _)
  have v := quiet_tree hw he z k (2^k) le_rfl (dvd_refl _)
  rw [pow_succ] at endtime
  by_cases left : r ≤ 2^k
  · exact (interval _ _ he k 0 l r (by omega) lr (by omega) u).1
  by_cases right : 2^k ≤ l
  · exact (interval _ _ he k (2^k) l r right lr (by omega) v).1
  have a := restrictBlock le_rfl (le_of_not_ge left) k 0 u
  have b := restrictBlock (le_of_not_ge right) le_rfl k (2^k) v
  have x := (interval _ _ he k 0 l (2^k) (by omega) (by omega) (by omega) a).2
    (Or.inr (by omega))
  have y := (interval _ _ he k (2^k) (2^k) r le_rfl (by omega) (by omega) b).2 (Or.inl rfl)
  linarith [abs_sub_le (w*(p l:ℝ)) (w*(p (2^k):ℝ)) (w*(p r:ℝ))]

end Route1.Readout
