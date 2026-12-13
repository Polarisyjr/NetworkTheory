import M166_Targets

namespace Route1.Orders

open Finset Real Classical Targets Coins
noncomputable section

variable {V E : Type} [Fintype V] [Fintype E]

def trit (u : Fin 3) : ℝ := if u.val = 0 then 0 else if u.val = 1 then 1 else -1

theorem size (u : Fin 3) : |trit u| ≤ 1 := by
  fin_cases u <;> norm_num [trit]

abbrev Word (V : Type) (r : ℕ) := Fin r → V × Fin 3

theorem count (r : ℕ) {h : ℝ} (bound : (Fintype.card V:ℝ)*3 ≤ exp (2*h)) :
    (Fintype.card (Word V r):ℝ) ≤ exp (2*h*r) := by
  rw [mul_comm (2*h),exp_nat_mul]
  simpa [Word,Fintype.card_fun] using pow_le_pow_left₀ (by positivity) bound r

variable {N : ℕ} {p δ D b h : ℝ}

-- Repetitions are allowed in the union bound. The readout only uses
-- injective lists. Empty rows may be assigned to repeated vertices.
structure Scheme (V E : Type) [Fintype E] (D : ℝ) where
  first : ∀ r : ℕ, (Fin r → V) → E → Option (Fin r)
  degree : ∀ r v i, row (first r v) (fun _ => 1) i ≤ D

def event (A : Scheme V E D) (p δ b : ℝ) {r : ℕ} (w : Word V r) :=
  fails p δ D b (A.first r (fun i => (w i).1)) (fun i => trit (w i).2)

def Good (A : Scheme V E D) (N : ℕ) (p δ b : ℝ) (x : E → Bool) :=
  ∀ j : Fin N, ∀ w : Word V (j.val+1), ¬event A p δ b w x

theorem simultaneous (A : Scheme V E D)
    (hp : 0 < p) (one : p ≤ 1) (hd : 0 < δ) (small : δ ≤ 1)
    (hh : 0 ≤ h) (need : 65536*h*b ≤ p*δ^2*D)
    (vn : Fintype.card V ≤ N) (big : 3 ≤ N) (bits : (N:ℝ) ≤ exp h) :
    prob p (fun x => ¬Good A N p δ b x) ≤ exp (-(253*h)) := by
  let Q (j : Fin N) (x : E → Bool) := ∃ w : Word V (j.val+1), event A p δ b w x
  have alphabet : (Fintype.card V:ℝ)*3 ≤ exp (2*h) := by
    rw [two_mul,exp_add]
    apply mul_le_mul _ _ (by norm_num) (exp_pos _).le
    · exact (show (Fintype.card V:ℝ) ≤ N by exact_mod_cast vn).trans bits
    · exact (show (3:ℝ) ≤ N by exact_mod_cast big).trans bits
  have piece (j : Fin N) : prob p (Q j) ≤ exp (-(254*h)) := by
    let r := j.val+1
    have each (w : Word V r) : prob p (event A p δ b w) ≤ exp (-(256*h*r)) := by
      simpa only [Fintype.card_fin] using word hp one hd small hh need
        (A.first r (fun i => (w i).1)) (fun i => trit (w i).2)
        (A.degree _ _) (fun _ => size _)
    apply (cover hp.le one (Q j) (event A p δ b) (fun _ q => q) _ each).trans
    apply (mul_le_mul_of_nonneg_right (count r alphabet) (exp_pos _).le).trans
    rw [← exp_add,exp_le_exp]
    unfold r
    push_cast
    linarith [mul_nonneg hh (Nat.cast_nonneg (α := ℝ) j.val)]
  have incl (x) (bad : ¬Good A N p δ b x) : ∃ j, Q j x := by
    unfold Good at bad
    push_neg at bad
    exact bad
  apply (cover hp.le one _ Q incl _ piece).trans
  rw [Fintype.card_fin]
  apply (mul_le_mul_of_nonneg_right bits (exp_pos _).le).trans
  rw [← exp_add]
  exact le_of_eq (by congr 1; ring)

omit [Fintype V] in
theorem test {A : Scheme V E D} {x : E → Bool}
    (good : Good A N p δ b x) {r : ℕ} (room : r < N)
    (v : Fin (r+1) → V) (s : Fin (r+1) → Fin 3)
    (enough : (↑(r+1:ℕ):ℝ) ≤ 16*b*∑ i, (trit (s i))^2) :
    (∑ i, trit (s i)*discrepancy p (A.first (r+1) v) x i) ≤
      δ*D*(∑ i, (trit (s i))^2)/2 := by
  by_contra! fail
  apply good ⟨r,room⟩ (fun i => (v i,s i))
  refine ⟨?_,fail⟩
  unfold many
  rw [Fintype.card_fin]
  exact enough

end
end Route1.Orders
