import M225_RankedStop

namespace Route1.Bins
open Classical RankedStop Intervals
noncomputable section
variable {n H r l : ℕ} {W : ℝ}

def rank (W : ℝ) (l : ℕ) (V : ℝ) := W*2^l ≤ V ∧ V < W*2^(l+1)
def group (r l : ℕ) := 2^(Nat.log 2 (r+1-l))

theorem order {A B : ℝ} (pos : 0 < W) (lower : W*2^l ≤ A)
    (upper : B < W*2^(r+1)) (le : A ≤ B) : l ≤ r := by
  by_contra! h
  exact (not_le_of_gt upper) (le_trans (mul_le_mul_of_nonneg_left
    (pow_le_pow_right₀ (by norm_num : (1:ℝ) ≤ 2) h) pos.le) (lower.trans le))

theorem charge (le : l ≤ r) : group r l + l ≤ r+1 := by
  have h : group r l ≤ r+1-l := Nat.pow_log_le_self 2 (by omega)
  omega

def slot (room : r+1 < 2^H) (le : l ≤ r) : Slot H := by
  let x := r+1-l
  let j := Nat.log 2 x
  have pos : x ≠ 0 := by unfold x; omega
  have h : x < 2^H := (Nat.sub_le _ _).trans_lt room
  have b : j < H := Nat.log_lt_of_lt_pow pos h
  have u := Nat.lt_pow_succ_log_self (by decide : 1 < 2) x
  rw [pow_succ] at u
  have a : x-2^j < 2^j := by unfold j; omega
  exact ⟨⟨j,b⟩,⟨x-2^j,a⟩⟩

def decode (r : ℕ) (s : Slot H) := r+1-(2^s.1.val+s.2.val)

theorem undo (room : r+1 < 2^H) (le : l ≤ r) : decode r (slot room le) = l := by
  have f := Nat.pow_log_le_self 2 (show r+1-l ≠ 0 by omega)
  simp only [decode,slot]
  omega

theorem stop {E : Type} [Fintype E] (S : Scan E n)
    (w D R : ℝ) (hw : 0 < w) (hd : 0 < D) (hr : 0 < R) (hh : 0 < H)
    (span : 4*D*(n*w) = R) (bound : narrow S w 2)
    (pos : 0 < W) (room : r+1 < 2^H) (V : Fin n → ℝ) (level : Fin n → ℕ)
    (paid : ∀ i, volume S i ≤ V i)
    (hi : ∀ i, V i < W*2^(r+1)) (bins : ∀ i, rank W (level i) (V i)) :
    ∃ i, R*cut S i ≤ 16*D*H*(group r (level i)*V i) := by
  have le (i) := order pos (bins i).1 (hi i) le_rfl
  let f := fun i => slot room (le i)
  let b := fun s : Slot H => W*2^(decode r s)
  have fit (i) : 0 < b (f i) ∧ b (f i) ≤ V i ∧ V i < 2*b (f i) := by
    unfold b f
    rw [undo]
    have k := (bins i).2
    rw [pow_succ] at k
    exact ⟨by positivity,(bins i).1,by linarith⟩
  obtain ⟨i,h⟩ := cone S w D R hw hd hr hh span bound f b V paid fit
  refine ⟨i,?_⟩
  rw [← mul_assoc]
  unfold group
  push_cast
  exact h

end
end Route1.Bins
