import M269_Stack
import M272_Ownership

namespace Route1.TableWork
open Classical Finset Epoch Channel Stack TableLog Ownership PrefixWork
noncomputable section
variable {n B L d c s K D k T : ℕ}

def counter {E U V : Type} [Fintype E] {m : ℕ} (r : Publication.Run E U V m B)
    (M : Match r L) :=
  ∑ j, ((M.blocks j).scans.toNat + (M.blocks j).D*(M.blocks j).k + (M.blocks j).J.card)

theorem perInstall {E U V : Type} [Fintype E] {m : ℕ} (r : Publication.Run E U V m B)
    (M : Match r L) {P : ℕ} (wide : ∀ j, rate (M.blocks j) ≤ P) :
    counter r M ≤ (P+L+(1+L))*edits r := by
  have each (j) : (M.blocks j).scans.toNat ≤ P*(M.blocks j).R.card := by
    apply Int.toNat_le.mpr
    rw [Int.natCast_mul]
    refine (BlockLog.scansBill (M.blocks j)).trans ?_
    have h := mul_le_mul_of_nonneg_right (wide j) (Int.natCast_nonneg (M.blocks j).R.card)
    unfold rate at h
    linarith only [h]
  unfold counter
  rw [sum_add_distrib,sum_add_distrib,add_mul,add_mul P]
  refine Nat.add_le_add (Nat.add_le_add ?_ (retired r M)) (internal r M)
  refine (sum_le_sum fun j _ => each j).trans ?_
  rw [← mul_sum]
  exact Nat.mul_le_mul_left _ (total r M)

variable (C : Chain s K D k L d T)
abbrev Books := ∀ i, ∀ j, Match ((C.rows i j).run) L
variable (F : Books C)

def extra := ∑ i ∈ range D, ∑ j, counter _ (F i j)

theorem extras {P : ℕ} (wide : ∀ i < D, ∀ j l, rate ((F i j).blocks l) ≤ P) :
    extra C F ≤ (P+L+(1+L))*units (plan C) := by
  let A := P+L+(1+L)
  have one (i) (hi : i ∈ range D) :
      (∑ j, counter _ (F i j)) ≤ A*RowCost.work (C.rows i) := by
    refine (sum_le_sum (fun j _ => perInstall _ (F i j) (wide i (mem_range.mp hi) j))).trans ?_
    rw [← mul_sum]
    exact Nat.mul_le_mul_left _ (Nat.le_add_left _ _)
  refine (sum_le_sum one).trans ?_
  rw [← mul_sum]
  exact Nat.mul_le_mul_left _ (Nat.le_add_left _ _)

def mult (P L d : ℕ) := 1 + 2*(2*d-1) + (P+L+(1+L))

theorem full {E : Type} [Fintype E] {m r t : ℕ} (p : Physical E m r t)
    (a : Chain s K D k L d (funding p)) (f : Books a) {P : ℕ}
    (wide : ∀ i < D, ∀ j l, rate ((f i j).blocks l) ≤ P) :
    units (plan a)+(∑ i ∈ range D, Stack.visits a i)+extra a f ≤
      mult P L d*envelope s K D k L (RowCost.factor d) (pool m r t) := by
  unfold mult
  rw [add_mul]
  exact Nat.add_le_add (Stack.total p a)
    ((extras a f wide).trans (Nat.mul_le_mul_left _ (physical p (plan a))))

end
end Route1.TableWork
