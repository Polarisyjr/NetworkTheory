import M139_Deadline
import M248_Cutoff
import M280_Packing

namespace VerifiedMaxFlow.Schedule

open Classical Finset
open Route1
open Route1.Deadline Route1.Cutoff Route1.SingleTrial Route1.OneTree
open Route1.Execution Route1.Isolation Route1.Fibers Route1.Accounts Route1.Experiment

noncomputable section

-- Link M248_Cutoff.group (3/8 failure rate) directly into M139_Deadline.power (<= S^{-16}).
theorem tier_high_prob {E : Type} [Fintype E] {r : ℕ}
    (Q : Params) (X : Set (E → ℝ)) (c : E → ℝ)
    (pos : 0 < r) (room : 8 * Fintype.card E ≤ r)
    (T : Seed E r → Tree)
    (paths : ∀ z, Valid (budget Q) (tie X c z) (start Q) (T z))
    {L : ℝ} (low : 0 < L) (high : L ≤ (Q.S : ℝ)^4)
    (fit : 4 * (ordinary Q + 1) ≤ L)
    {b : ℕ} (hS : (Q.S : ℝ) = (2 : ℝ)^b)
    (q : ℕ → ℝ) (q0 : q 0 ≤ 1)
    (qstep : ∀ j, q (j + 1) ≤ expected T (miss L) * q j)
    (qnn : ∀ j, 0 ≤ q j) :
    (Q.S : ℝ)^16 * q (b * 16) ≤ 1 := by
  have hmiss : expected T (miss L) ≤ 3 / 8 :=
    Cutoff.group Q X c pos room T paths low high fit
  have hhalf : ∀ j, 2 * q (j + 1) ≤ q j := by
    intro j
    have h1 := qstep j
    have h2 : expected T (miss L) * q j ≤ (3 / 8) * q j :=
      mul_le_mul_of_nonneg_right hmiss (qnn j)
    linarith [qnn j]
  exact Deadline.power hS q q0 hhalf

-- Combined doubling schedule + deterministic O(m^3) <= S^6 fallback gives
-- expected work <= 32 * b * L + 1 and high-probability (<= S^{-16} tail) work <= 32 * b * L.
theorem schedule_expected_and_hp {S L totalExp : ℝ} {b : ℕ}
    (hS : 1 ≤ S) (hS_pow : S = (2 : ℝ)^b)
    (q : ℕ → ℝ) (q0 : q 0 ≤ 1) (qnn : ∀ j, 0 ≤ q j)
    (qhalf : ∀ j, 2 * q (j + 1) ≤ q j)
    (hbill : totalExp ≤ 32 * (b : ℝ) * L + S^6 * q (b * 16)) :
    S^16 * q (b * 16) ≤ 1 ∧ totalExp ≤ 32 * (b : ℝ) * L + 1 := by
  have hp : S^16 * q (b * 16) ≤ 1 := Deadline.power hS_pow q q0 qhalf
  have h0 : 0 ≤ q (b * 16) := qnn (b * 16)
  exact ⟨hp, Deadline.tail hS h0 hp hbill⟩

-- Exact non-asymptotic sqrt(log S * log C) bound for r = min { u >= 1 : C^(u^2) >= S }:
-- If 1 < C, 1 <= S, and C^((r - 1)^2) <= S (which holds by minimality of r >= 1),
-- then C^(alpha * r) <= C^alpha * exp(alpha * sqrt(log S * log C)).
theorem subpoly_exponent_bound {C S alpha : ℝ} {r : ℕ}
    (hC : 1 < C) (hS : 1 ≤ S) (halpha : 0 ≤ alpha) (hr : 1 ≤ r)
    (hmin : C^((r - 1)^2) ≤ S) :
    C^(alpha * (r : ℝ)) ≤ C^alpha * Real.exp (alpha * Real.sqrt (Real.log S * Real.log C)) := by
  have hCpos : 0 < C := by linarith
  have hlogC : 0 < Real.log C := Real.log_pos hC
  have hlogS : 0 ≤ Real.log S := Real.log_nonneg hS
  have h1 : ((r - 1 : ℕ) : ℝ)^2 * Real.log C ≤ Real.log S := by
    have hlog := Real.log_le_log (pow_pos hCpos _) hmin
    rw [Real.log_pow] at hlog
    push_cast at hlog
    exact hlog
  have h2 : ((r - 1 : ℕ) : ℝ) * Real.log C ≤ Real.sqrt (Real.log S * Real.log C) := by
    have hmul : (((r - 1 : ℕ) : ℝ) * Real.log C)^2 ≤ Real.log S * Real.log C := by
      have := mul_le_mul_of_nonneg_right h1 hlogC.le
      linarith [show (((r - 1 : ℕ) : ℝ) * Real.log C)^2 =
        ((r - 1 : ℕ) : ℝ)^2 * Real.log C * Real.log C by ring]
    have hnn : 0 ≤ ((r - 1 : ℕ) : ℝ) * Real.log C := mul_nonneg (Nat.cast_nonneg _) hlogC.le
    calc
      ((r - 1 : ℕ) : ℝ) * Real.log C
          = Real.sqrt ((((r - 1 : ℕ) : ℝ) * Real.log C)^2) := (Real.sqrt_sq hnn).symm
      _ ≤ Real.sqrt (Real.log S * Real.log C) := Real.sqrt_le_sqrt hmul
  have hr_cast : (r : ℝ) = ((r - 1 : ℕ) : ℝ) + 1 := by
    have : r = (r - 1) + 1 := by omega
    conv_lhs => rw [this]
    push_cast
    ring
  rw [Real.rpow_def_of_pos hCpos, Real.rpow_def_of_pos hCpos, ← Real.exp_add]
  apply Real.exp_le_exp.mpr
  rw [hr_cast]
  have h3 := mul_le_mul_of_nonneg_left h2 halpha
  linarith [show Real.log C * (alpha * (((r - 1 : ℕ) : ℝ) + 1)) =
    Real.log C * alpha + alpha * (((r - 1 : ℕ) : ℝ) * Real.log C) by ring]

-- Depth-bound corollary for J = 24 * (1 + 2 * C^4)^d with d <= r and C >= 4:
-- 24 * (1 + 2 * C^4)^d <= C^(6 * r + 3), so J <= C^(6 * r + 3) = exp(O(sqrt(log S * log C))).
theorem J_subpoly_bound {C : ℝ} {d r : ℕ} (hC : 4 ≤ C) (hd : d ≤ r) :
    24 * (1 + 2 * C^4)^d ≤ C^(6 * r + 3) := by
  have hbase : 1 + 2 * C^4 ≤ C^6 := by
    have hC4 : (1 : ℝ) ≤ C^4 := one_le_pow₀ (by linarith)
    have hC2 : (16 : ℝ) ≤ C^2 := by nlinarith
    have : 3 * C^4 ≤ C^6 := by
      have := mul_le_mul_of_nonneg_right (show (3 : ℝ) ≤ C^2 by linarith) (by positivity : (0 : ℝ) ≤ C^4)
      linarith [show C^2 * C^4 = C^6 by ring]
    linarith
  have h24 : (24 : ℝ) ≤ C^3 := by
    have h1 : (64 : ℝ) ≤ C^3 := by
      have := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 4) hC 3
      linarith
    linarith
  have hpow1 : (1 + 2 * C^4)^d ≤ (C^6)^d :=
    pow_le_pow_left₀ (by positivity) hbase d
  have hpow2 : (C^6)^d ≤ (C^6)^r :=
    pow_le_pow_right₀ (one_le_pow₀ (by linarith)) hd
  have hpow3 : (1 + 2 * C^4)^d ≤ C^(6 * r) := by
    have h := hpow1.trans hpow2
    rwa [← pow_mul] at h
  have hmul := mul_le_mul h24 hpow3 (by positivity) (by positivity)
  linarith [show C^3 * C^(6 * r) = C^(6 * r + 3) by rw [← pow_add]; ring_nf]

end
end VerifiedMaxFlow.Schedule
