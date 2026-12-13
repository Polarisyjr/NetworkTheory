import Mathlib.Tactic

namespace Route1.Blocks

-- Equal shifted integer labels cannot hide a difference of one bin or more.
theorem same (a b z r : ℤ) (hr : 0 < r)
    (he : (a+z)/r = (b+z)/r) : |a-b| < r := by
  have ha := Int.emod_add_ediv (a+z) r
  rw [he] at ha
  exact abs_lt.mpr (by
    have := Int.emod_add_ediv (b+z) r
    have ha' := Int.emod_nonneg (a+z) hr.ne'
    have hb' := Int.emod_nonneg (b+z) hr.ne'
    have ha'' := Int.emod_lt_of_pos (a+z) hr
    have hb'' := Int.emod_lt_of_pos (b+z) hr
    omega)

-- Sum over all shifts first. A unit change crosses exactly one boundary.
theorem shifts (a : ℤ) (r d : ℕ) (hr : 0 < r) :
    ∑ i ∈ Finset.range r, ((a+d+i)/r - (a+(i:ℤ))/r : ℤ) = d := by
  have hp : (r:ℤ) ≠ 0 := by omega
  induction d with
  | zero => simp
  | succ d ih =>
    let f (i : ℕ) := (a+d+i)/r
    have h := Finset.sum_range_sub f r
    have e : f r - f 0 = 1 := by
      dsimp [f]
      rw [Int.add_ediv_of_dvd_right (dvd_refl (r:ℤ)), Int.ediv_self hp]
      simp
    rw [e] at h
    rw [Nat.cast_succ]
    conv_rhs => rw [← ih, ← h, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    dsimp [f]
    rw [Nat.cast_succ, show a+(d+1:ℤ)+i = a+d+(i+1) by ring]
    ring

theorem reports (a : ℤ) (r d : ℕ) (hr : 0 < r) :
    ∑ i ∈ Finset.range r, (if (a+d+i)/r = (a+(i:ℤ))/r then (0:ℤ) else 1) ≤ d := by
  apply le_trans _ (shifts a r d hr).le
  apply Finset.sum_le_sum
  intro i _
  have h := Int.ediv_le_ediv (show 0 < (r:ℤ) by omega)
    (show a+(i:ℤ) ≤ a+d+i by omega)
  split <;> omega

-- Every fully contained dyadic subblock was quiet for this edge.
def Quiet (p : ℕ → ℝ) (eps : ℝ) (l r : ℕ) : ℕ → ℕ → Prop
  | 0, a => l ≤ a → a+1 ≤ r → |p a - p (a+1)| ≤ eps
  | k+1, a => (l ≤ a → a+2^(k+1) ≤ r → |p a - p (a+2^(k+1))| ≤ eps) ∧
      Quiet p eps l r k a ∧ Quiet p eps l r k (a+2^k)

theorem restrictBlock {p : ℕ → ℝ} {eps : ℝ} {l r l' r' : ℕ}
    (hl : l ≤ l') (hr : r' ≤ r) (k a : ℕ) (h : Quiet p eps l r k a) :
    Quiet p eps l' r' k a := by
  induction k generalizing a with
  | zero => exact fun ha hb => h (hl.trans ha) (hb.trans hr)
  | succ k ih =>
    rw [Quiet] at h ⊢
    exact ⟨fun ha hb => h.1 (hl.trans ha) (hb.trans hr), ih _ h.2.1, ih _ h.2.2⟩

theorem interval (p : ℕ → ℝ) (eps : ℝ) (he : 0 ≤ eps) (k a l r : ℕ)
    (hal : a ≤ l) (hlr : l ≤ r) (hra : r ≤ a+2^k) (h : Quiet p eps l r k a) :
    |p l-p r| ≤ 2*((k:ℝ)+1)*eps ∧
      (l = a ∨ r = a+2^k → |p l-p r| ≤ ((k:ℝ)+1)*eps) := by
  induction k generalizing a l r with
  | zero =>
    rw [Quiet] at h
    simp only [pow_zero] at hra ⊢
    have hb : |p l-p r| ≤ eps := by
      by_cases e : l = r
      · simpa [e]
      rw [show l=a by omega, show r=a+1 by omega]
      exact h (by omega) (by omega)
    push_cast
    exact ⟨by linarith, fun _ => by linarith⟩
  | succ k ih =>
    rw [Quiet] at h
    rw [pow_succ] at hra ⊢
    push_cast
    by_cases left : r ≤ a+2^k
    · have z := ih a l r hal hlr left h.2.1
      exact ⟨by linarith [z.1], fun e => by linarith [z.2 (by omega)]⟩
    by_cases right : a+2^k ≤ l
    · have z := ih (a+2^k) l r right hlr (by omega) h.2.2
      exact ⟨by linarith [z.1], fun e => by linarith [z.2 (by omega)]⟩
    have u := restrictBlock le_rfl (le_of_not_ge left) k a h.2.1
    have v := restrictBlock (le_of_not_ge right) le_rfl k (a+2^k) h.2.2
    have x := (ih a l (a+2^k) hal (by omega) le_rfl u).2 (Or.inr rfl)
    have y := (ih (a+2^k) (a+2^k) r le_rfl (by omega) (by omega) v).2 (Or.inl rfl)
    have tri := abs_sub_le (p l) (p (a+2^k)) (p r)
    refine ⟨by linarith, ?_⟩
    rintro (ha|ha)
    · subst l
      have w : |p a-p (a+2^k)| ≤ eps := by
        cases k <;> simp only [Quiet,pow_zero] at u ⊢
        · exact u le_rfl le_rfl
        · exact u.1 le_rfl le_rfl
      linarith
    · rw [show r=a+2^k+2^k by omega] at v
      have w : |p (a+2^k)-p (a+2^k+2^k)| ≤ eps := by
        cases k <;> simp only [Quiet,pow_zero] at v ⊢
        · exact v le_rfl le_rfl
        · exact v.1 le_rfl le_rfl
      rw [← show r=a+2^k+2^k by omega] at w
      linarith

end Route1.Blocks
