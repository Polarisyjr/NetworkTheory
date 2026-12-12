import M275_Transmit
import M262_Normal

namespace Route1.NormalBill
open Classical CutBasis Demand Normal Transmit PrefixWork
open Accounts Experiment Execution SingleTrial Isolation Fibers
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}
variable {a b : E → V} {x : Seed E r} {w : E → ℝ} {p : V → ℤ} {o : V} {A : ℝ}
variable {Q : Params} {z : State Q.h} {out : Out} {timeout : ℝ}
variable {d P : ℕ} {ph : Physical E Q.m Q.r Q.t}
variable {u : Source ph Q.s Q.K Q.d Q.k Q.L d} (v : Bill u Q.R P)

def stop (size : Q.a = RowCost.factor d)
    (account : out.work ≤ v.startup+v.trees+v.tables+v.decisions+Q.R.hit*z.hits)
    (timer : (Q.S:ℝ)^4*timeout ≤ out.work) :
    Stopping.Stop Q.R Q.m Q.r Q.t Q.s Q.K Q.d Q.k Q.L Q.a E
      ((Q.S:ℝ)^4) z.hits timeout out.work 0 := by
  rw [size]
  exact { Transmit.charge u v with
    before := out.work
    charge := account
    timer := timer
    after := by simp }

theorem leaf (size : Q.a = RowCost.factor d)
    (account : out.work ≤ v.startup+v.trees+v.tables+v.decisions+Q.R.hit*z.hits)
    (timer : (Q.S:ℝ)^4*timeout ≤ out.work)
    (bal : balanced (raw p))
    (ints : ∀ j, ∃ v : ℤ, w j = v) (integerA : ∃ v : ℤ, A = v)
    (room : (Fintype.card E+1:ℝ)*r < A)
    (clock : 0 ≤ timeout)
    (reason : out.again = true → timeout < 1 → Nonempty (Exit Q.S a b o p w A x)) :
    Valid (budget Q) (tie (TransportTie.feasible a b (shift o p)) (fun i => A*w i) x)
      z (.leaf out) :=
  Normal.finish bal ints integerA room (stop v size account timer) clock reason

end
end Route1.NormalBill
