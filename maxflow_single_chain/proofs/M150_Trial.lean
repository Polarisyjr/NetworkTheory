import M137_Attempt
import M139_Deadline
import M147_Stage

namespace Route1.TrialBound

open Stage Bank Attempt

-- Mixtures include histories stopped before entering the stage.
-- Repeated states need not use identical continuations.
inductive Mix (V E : Type) [Fintype V] [Fintype E] (P e : ℝ) (d N : ℕ) : ℝ → Prop
  | skip : Mix V E P e d N 0
  | enter {s : Chain} {x} (len : s.length = d) (start : ∀ z ∈ s, z.p*z.h ≤ e)
      (path : History V E P e d N s x) : Mix V E P e d N x
  | branch (n : ℕ) (w x : Fin n → ℝ) (pos : ∀ i, 0 ≤ w i)
      (total : ∑ i, w i = 1) (next : ∀ i, Mix V E P e d N (x i)) :
      Mix V E P e d N (∑ i, w i*x i)

variable {V E : Type} [Fintype V] [Fintype E] {P e : ℝ} {d N : ℕ}

theorem mixture (hp : 0 ≤ P) (he : 0 ≤ e) {v} (h : Mix V E P e d N v) :
    v ≤ (N+1 : ℝ)*fee (1+2*P) d*e := by
  induction h with
  | skip =>
    have u := (geometric (R := 1+2*P) (by linarith) d).1
    positivity
  | enter len start path => subst d; exact leakage hp he start path
  | branch n w x pos total _ ih =>
    calc
      _ ≤ ∑ i, w i*((N+1 : ℝ)*fee (1+2*P) d*e) :=
        Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (ih i) (pos i)
      _ = _ := by rw [← Finset.sum_mul, total, one_mul]

-- Static hazards and report charges can be coupled arbitrarily with
-- all stage choices. Only the displayed coverage and ledger bounds are used.
theorem once {n r : ℕ} (t : Trial n) {cap ordinary reports unit static fault : ℝ}
    (pc : 0 < cap) (pu : 0 ≤ unit) (hp : 0 ≤ P) (he : 0 ≤ e)
    (ledger : Ledger reports (mean t t.stopped))
    (samples : Ledger static fault)
    (v : Fin r → ℝ) (stages : ∀ i, Mix V E P e d N (v i))
    (cover : mean t t.broken ≤ fault + ∑ i, v i)
    (rare : cap*(static + r*((N+1 : ℝ)*fee (1+2*P) d*e)) ≤ 1)
    (large : 16 ≤ cap)
    (isolate : mean t t.tie ≤ 1/8)
    (clock : ∀ i, cap * t.timeout i ≤ ordinary + unit * t.stopped i)
    (late : ∀ i, t.work i ≤ ordinary + unit * t.stopped i + cap * t.broken i)
    (sum : ∑ i, t.w i = 1)
    (room : 16 * (ordinary + unit * reports) ≤ cap) :
    mean t t.retry ≤ 1/4 ∧ mean t t.work ≤ ordinary + unit * reports + 1 := by
  have h := Finset.sum_le_sum (s := Finset.univ) (fun i _ => mixture hp he (stages i))
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at h
  have bad := (mul_le_mul_of_nonneg_left (cover.trans (add_le_add (account samples) h)) pc.le).trans rare
  apply Attempt.once t pc pu ledger bad _ isolate clock late sum room
  apply le_of_mul_le_mul_left _ pc
  linarith

theorem limit {n : ℕ} (t : Trial n) {A L late : ℝ}
    (result : mean t t.retry ≤ 1/4 ∧ mean t t.work ≤ A)
    (pos : 0 < L) (budget : 4*A ≤ L) (clock : L*late ≤ mean t t.work) :
    mean t t.retry + late ≤ 1/2 :=
  Deadline.trial pos budget (clock.trans result.2) result.1

end Route1.TrialBound
