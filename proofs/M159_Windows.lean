import M156_Reports

namespace Route1.WindowBudget

open Reports Attempt Finset

-- A level counts the steps since its last charged block or full read.
-- All levels see the same motion. Closing one does not charge any other.
def bank {h : ℕ} (free : ℕ) (pending : Fin h → ℕ) : ℕ :=
  h*free + ∑ j, pending j

theorem advance {h : ℕ} (free : ℕ) (pending : Fin h → ℕ) :
    bank free (fun j => pending j + 1) = bank (free+1) pending := by
  simp [bank,sum_add_distrib,Nat.mul_succ,add_assoc,add_comm,add_left_comm]

theorem consume {h : ℕ} (free : ℕ) (pending : Fin h → ℕ) (j : Fin h) :
    bank free (Function.update pending j 0) + pending j = bank free pending := by
  have a : ∀ i : Fin h, Function.update pending j 0 i + (if j = i then pending j else 0) =
      pending i := by
    intro i
    by_cases eq : j = i
    · subst i; simp
    simp [eq,Ne.symm eq]
  have e := sum_congr (s₁ := univ) rfl (fun i _ => a i)
  rw [sum_add_distrib] at e
  simp only [bank,add_assoc]
  simpa using congrArg (fun t => h*free + t) e

-- On a complete step, each level either wraps exactly or stays open.
-- Apply independently at every level selected by the trailing-zero loop.
theorem wraps (t j : ℕ) :
    (2^j ∣ t+1 ↔ t % 2^j + 1 = 2^j) ∧
    (t+1) % 2^j = if 2^j ∣ t+1 then 0 else t % 2^j + 1 := by
  have h : 0 < 2^j := by positivity
  have lt := Nat.mod_lt t h
  have e : (t+1) % 2^j = (t % 2^j + 1) % 2^j := by simp
  simp only [Nat.dvd_iff_mod_eq_zero,e]
  by_cases eq : t % 2^j + 1 = 2^j
  · simp [eq]
  simp only [Nat.mod_eq_of_lt (show t % 2^j + 1 < 2^j by omega)]
  simp [eq]

-- Other draws can choose the entire future including when to end a stage.
-- Types and eligible edge sets may change at every close.
inductive History (h : ℕ) : ℕ → (Fin h → ℕ) → ℝ → Prop
  | done (free pending) : History h free pending 0
  | step {free z} {pending : Fin h → ℕ}
      (next : History h free (fun j => pending j + 1) z) :
      History h (free+1) pending z
  | read {free z} {pending : Fin h → ℕ} (next : History h free (fun _ => 0) z) :
      History h free pending z
  | other {free pending} (n : ℕ) (p tail : Fin n → ℝ)
      (pos : ∀ i, 0 ≤ p i) (sum : ∑ i, p i = 1)
      (next : ∀ i, History h free pending (tail i)) :
      History h free pending (∑ i, p i * tail i)
  | close {free} {pending : Fin h → ℕ} {V E : Type} [Fintype E] {n : ℕ} {τ : ℝ}
      (j : Fin h) (B : Block V E n (2^j.val) h τ) (pos : 0 < τ)
      (full : pending j = 2^j.val) (tail : Fin n → ℝ)
      (next : ∀ i, History h free (Function.update pending j 0) (tail i)) :
      History h free pending (∑ i, B.p i * ((B.out i).length + tail i))

variable {h free : ℕ} {pending : Fin h → ℕ} {z : ℝ}

theorem pay (run : History h free pending z) (a : ℝ)
    (room : 128*(h:ℝ)*bank free pending ≤ a) : Ledger a z := by
  induction run generalizing a with
  | done => exact Ledger.stop _ (le_trans (by positivity) room)
  | step next ih => exact ih a (by rwa [advance])
  | read next ih =>
    apply ih a
    apply le_trans _ room
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    exact_mod_cast (show bank _ (fun _ : Fin h => 0) ≤ bank _ _ from
      Nat.add_le_add_left (sum_le_sum fun _ _ => Nat.zero_le _) _)
  | other n p tail pos total next ih =>
    have d := Ledger.draw a 0 n p (fun _ => 0) tail pos total (by simp)
      (fun i => ih i _ (by simpa using room))
    simpa using d
  | @close free pending V E inst n τ j B pos full tail next ih =>
    apply ledger B (by positivity) pos
    intro i
    apply ih i
    have e := consume free pending j
    rw [full] at e
    rw [← e,Nat.cast_add,mul_add] at room
    linarith only [room]

theorem run_all (run : History h free (fun _ => 0) z) :
    Ledger (128*(h:ℝ)^2*free) z := by
  apply pay run
  simp [bank]
  exact le_of_eq (by ring)

theorem expected (run : History h free (fun _ => 0) z) :
    z ≤ 128*(h:ℝ)^2*free := account (run_all run)

end Route1.WindowBudget
