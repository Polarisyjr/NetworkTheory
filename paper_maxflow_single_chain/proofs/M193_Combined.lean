import M192_StaticCalls
import M189_Stopping

namespace Route1.Combined
open Bank Attempt Stopping

theorem scale {S P : ℝ} {d : ℕ} (hp : 1 ≤ P) (width : 24*(1+2*P)^d ≤ S) :
    fee (1+2*P) d ≤ S := by
  obtain ⟨a,b⟩ := geometric (show 1 ≤ 1+2*P by linarith) d
  linarith [mul_le_mul_of_nonneg_right hp a]

-- The time cap pays both for undetected static faults and for stage
-- escapes. r may exceed the actual number of stages.
theorem rare {S P r : ℝ} {d : ℕ} (big : 16 ≤ S) (hp : 1 ≤ P)
    (width : 24*(1+2*P)^d ≤ S) (few : r ≤ S^2) :
    S^4*(S^4/(S^8)^8 + r*((S^4+1)*fee (1+2*P) d*(1/S^88))) ≤ 1 := by
  have one : 1 ≤ S := by linarith
  have sp : 0 < S := by linarith
  have poly (i : ℕ) : 1 ≤ S^i := one_le_pow₀ one
  have a : S^4*(S^4/(S^8)^8) ≤ 1/2 := by
    rw [← pow_mul,mul_div_assoc',div_le_iff₀ (by positivity)]
    have t := pow_le_pow_right₀ one (by decide : 9 ≤ 8*8)
    norm_num at t ⊢
    linarith only [t,poly 8,mul_le_mul_of_nonneg_right big (show 0 ≤ S^8 by positivity)]
  have b : S^4*(r*((S^4+1)*fee (1+2*P) d*(1/S^88))) ≤ 1/2 := by
    have ge := (geometric (show 1 ≤ 1+2*P by linarith) d).1
    calc
      _ ≤ S^4*(S^2*((2*S^4)*S*(1/S^88))) := by
        have f := scale hp width
        have c : S^4+1 ≤ 2*S^4 := by linarith [poly 4]
        gcongr
      _ ≤ 1/2 := by
        field_simp
        rw [div_le_iff₀ (by positivity)]
        have t := pow_le_pow_right₀ one (by decide : 12 ≤ 88)
        linarith only [t,poly 11,mul_le_mul_of_nonneg_right big (show 0 ≤ S^11 by positivity)]
  linarith

variable {E V : Type} [Fintype E] [Fintype V]
variable {n S m r t s K d k L a h : ℕ} {P fault : ℝ} {R : Rates}

-- H=S^4, N*=S^8, e=S^(-88). No coupling assumption between
-- isolation, stops, the input of a new static table, and the shifts.
theorem trial (z : Trial n) (big : 16 ≤ S) (hp : 1 ≤ P)
    (width : 24*(1+2*P)^d ≤ S) (few : r ≤ S^2)
    (parts : ∀ i, Stop R m r t s K d k L a E ((S:ℝ)^4) (z.stopped i)
      (z.timeout i) (z.work i) (z.broken i))
    (reports : WindowBudget.History h t (fun _ => 0) (mean z z.stopped))
    (samples : StaticCalls.History (S^8) (S^4) fault)
    (v : Fin r → ℝ) (stages : ∀ i, TrialBound.Mix V E P (1/(S:ℝ)^88) d (S^4) (v i))
    (cover : mean z z.broken ≤ fault + ∑ i, v i)
    (isolate : mean z z.tie ≤ 1/8)
    (sum : ∑ i, z.w i = 1)
    (room : 16*(fixed R m r t s K d k L a + R.hit*(128*(h:ℝ)^2*t)) ≤ (S:ℝ)^4) :
    mean z z.retry ≤ 1/4 ∧
    mean z z.work ≤ fixed R m r t s K d k L a + R.hit*(128*(h:ℝ)^2*t) + 1 := by
  have b : (16:ℝ) ≤ S := by exact_mod_cast big
  have one : 1 ≤ S := by omega
  have large : 16 ≤ S^8 :=
    big.trans (by simpa using Nat.pow_le_pow_right one (by decide : 1 ≤ 8))
  have clock : (16:ℝ) ≤ (S:ℝ)^4 := by
    exact b.trans (by simpa using pow_le_pow_right₀ (show (1:ℝ) ≤ S by linarith) (by decide : 1 ≤ 4))
  apply Stopping.once z (by positivity) (by linarith) (by positivity)
    parts reports (StaticCalls.ledger large samples) v stages cover _ clock isolate sum room
  push_cast
  exact rare b hp width (by exact_mod_cast few)

end Route1.Combined
