import M271_BlockLog
import M265_TableLog

namespace Route1.Ownership
open Classical Finset Publication TableLog BlockLog
noncomputable section
variable {E U K : Type} [Fintype E] {m B L : ℕ}
variable (R : Run E U K m B)

-- A release that disappears before publication retains its timestamp.
def received (j : Fin m) (i : ℕ) :=
  (removed R i).filter fun e => (R.cmd i).notify e = some j
def leaving (j : Fin m) (i : ℕ) := (R.cmd i).leave j

abbrev Stamp (R : Run E U K m B) (f : ℕ → Finset E) :=
  Σ i : Fin R.len, ↥(f i.val)

theorem tally (f : ℕ → Finset E) :
    Fintype.card (Stamp R f) = ∑ i ∈ range R.len, (f i).card := by
  rw [Fintype.card_sigma]
  simp only [Fintype.card_coe]
  exact Fin.sum_univ_eq_sum_range (fun i => (f i).card) _

-- Blocks with probability one are direct, hence have no entry in this
-- array. Use none for direct, exact-buffer and cancelled notifications.
structure Match (L : ℕ) where
  blocks : Fin m → Block L
  erase : ∀ j, Stamp R (received R j) ≃ ↥(blocks j).R
  live : ∀ j, Stamp R (leaving R j) ≃ ↥(blocks j).M

variable (M : Match R L)

theorem deleted (j : Fin m) : (M.blocks j).R.card = sent R j := by
  have h := Fintype.card_congr (M.erase j)
  rw [tally,Fintype.card_coe] at h
  exact h.symm

theorem released (j : Fin m) : (M.blocks j).M.card = returned R j := by
  have h := Fintype.card_congr (M.live j)
  rw [tally,Fintype.card_coe] at h
  exact h.symm

def record : Record R L where
  life j := life (M.blocks j)
  external := deleted R M
  returns := released R M

theorem total : (∑ j, (M.blocks j).R.card) ≤ edits R := by
  simp_rw [deleted R M]
  exact owner R

theorem retired : (∑ j, (M.blocks j).D*(M.blocks j).k) ≤ L*edits R := by
  refine (sum_le_sum (fun j _ => rowsBill (M.blocks j))).trans ?_
  rw [← mul_sum]
  exact Nat.mul_le_mul_left _ (total R M)

theorem internal : (∑ j, (M.blocks j).J.card) ≤ (1+L)*edits R := by
  refine (sum_le_sum (fun j _ => prune (M.blocks j))).trans ?_
  rw [← mul_sum]
  exact Nat.mul_le_mul_left _ (total R M)

def rate (t : Block L) := 32*t.b*t.H*((1+2*t.b)*2*(1+L:ℤ))

theorem height {P : ℤ} (hp : 0 ≤ P) (wide : ∀ j, rate (M.blocks j) ≤ P) :
    (∑ j, (M.blocks j).scans) ≤ P*edits R := by
  have each (j) : (M.blocks j).scans ≤ P*(M.blocks j).R.card := by
    refine (scansBill (M.blocks j)).trans ?_
    have h := mul_le_mul_of_nonneg_right (wide j) (Int.natCast_nonneg (M.blocks j).R.card)
    unfold rate at h
    linarith only [h]
  refine (sum_le_sum (fun j _ => each j)).trans ?_
  rw [← mul_sum]
  exact mul_le_mul_of_nonneg_left (by exact_mod_cast total R M) hp

end
end Route1.Ownership
