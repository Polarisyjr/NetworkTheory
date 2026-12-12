import M174_Heights

namespace Route1.Bands

open Heights Finset

-- s 0 is the top occupied band's volume at a height-cap event.
-- s i includes the i next lower bands; band j records the new layer.
theorem thin (s band : ℕ → ℕ) (k bits : ℕ) (pos : 0 < k)
    (top : 1 ≤ s 0) (total : s (bits*k) < 2^bits)
    (add : ∀ j < bits*k, s (j+1) = s j + band j) :
    ∃ j < bits*k, k*band j ≤ s (j+1) := by
  by_contra! heavy
  have dbl (a : ℕ) (ha : a+k ≤ bits*k) : 2*s a ≤ s (a+k) := by
    have bound (i : ℕ) (hi : i ≤ k) :
        s a ≤ s (a+i) ∧ k*s a + i*s a ≤ k*s (a+i) := by
      induction i with
      | zero => simp
      | succ i ih =>
        obtain ⟨x,y⟩ := ih (by omega)
        have h : a+i < bits*k := by omega
        have p := add _ h
        have q := heavy _ h
        rw [← Nat.add_assoc,p,Nat.mul_add k (s (a+i)),Nat.succ_mul]
        omega
    have h := (bound k le_rfl).2
    rw [← Nat.mul_add,← two_mul] at h
    exact Nat.le_of_mul_le_mul_left h pos
  have lower (i : ℕ) (hi : i ≤ bits) : 2^i ≤ s (i*k) := by
    induction i with
    | zero => simpa using top
    | succ i ih =>
      have h := Nat.mul_le_mul_right k hi
      rw [Nat.succ_mul] at h
      rw [Nat.succ_mul,pow_succ']
      exact (Nat.mul_le_mul_left 2 (ih (by omega))).trans (dbl _ h)
  exact (not_le_of_gt total) (lower bits le_rfl)

theorem shortcut (a b rest k : ℕ) (hk : 1 ≤ k)
    (h : (k-1)*a ≤ b) : k*a ≤ a+b+rest := by
  have p : k*a = (k-1)*a + a := by
    rw [← Nat.succ_mul,Nat.succ_eq_add_one,Nat.sub_add_cancel hk]
  omega

-- A crossing edge has endpoints at heights x >= t > y. The hole in
-- saturation is paid only by the first k levels of the removed side.
theorem hole (k t x y : ℤ) (hk : 0 ≤ k) (inside : t ≤ x) (outside : y < t) :
    0 ≤ k-clip k (x-y) ∧
    k-clip k (x-y) ≤ if x < t+k then k else 0 := by
  have a := Heights.range hk (x-y)
  split <;> unfold clip at * <;> omega

variable {E : Type} [Fintype E]

theorem charge (k t vol band : ℤ) (x y : E → ℤ)
    (hk : 0 ≤ k) (inside : ∀ e, t ≤ x e) (outside : ∀ e, y e < t)
    (ports : (∑ e, if x e < t+k then (1:ℤ) else 0) ≤ band)
    (narrow : k*band ≤ vol) :
    k*(Fintype.card E:ℤ) - (∑ e, clip k (x e-y e)) ≤ vol := by
  have each (e : E) : k-clip k (x e-y e) ≤
      k*(if x e < t+k then 1 else 0) := by
    simpa [mul_ite] using (hole k t _ _ hk (inside e) (outside e)).2
  have z := sum_le_sum (s := univ) (fun i _ => each i)
  rw [sum_sub_distrib,sum_const,card_univ,nsmul_eq_mul,← mul_sum] at z
  linarith [mul_le_mul_of_nonneg_left ports hk]

end Route1.Bands
