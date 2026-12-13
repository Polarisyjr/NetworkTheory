import M261_Endpoint
import M247_SingleTrial

namespace Route1.Normal
open Classical Finset Isolation Fibers Coarea Terminal CutBasis Scan Demand Decode Endpoint
open Accounts Experiment Execution SingleTrial
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}
variable {a b : E → V} {x : Seed E r} {w : E → ℝ} {p : V → ℤ} {o : V} {A : ℝ}
variable {Q : Params} {z : State Q.h} {out : Out} {timeout : ℝ}

-- For a retry before the deadline, the actual scan must have failed.
-- This is a deterministic check of the decoder, independent of isolation.
structure Exit (S : ℝ) (a b : E → V) (o : V) (p : V → ℤ) (w : E → ℝ)
    (A : ℝ) (x : Seed E r) where
  f : E → ℝ
  y : V → ℝ
  opt : optimal (TransportTie.feasible a b (shift o p)) (fun i => A*w i) x f
  last : Stage S a b (shift o p) (fun i => A*w i) x f y
  failed : ¬ success a b p w (readSet a b (fun i => A*w i) x y)

theorem finish (bal : balanced (raw p))
    (ints : ∀ j, ∃ z : ℤ, w j = z) (integerA : ∃ z : ℤ, A = z)
    (room : (Fintype.card E+1:ℝ)*r < A)
    (part : Stopping.Stop Q.R Q.m Q.r Q.t Q.s Q.K Q.d Q.k Q.L Q.a E
      ((Q.S:ℝ)^4) z.hits timeout out.work 0)
    (clock : 0 ≤ timeout)
    (reason : out.again = true → timeout < 1 → Nonempty (Exit Q.S a b o p w A x)) :
    Valid (budget Q) (tie (TransportTie.feasible a b (shift o p)) (fun i => A*w i) x)
      z (.leaf out) := by
  apply SingleTrial.finish Q part
  have pos : 0 ≤ tie (TransportTie.feasible a b (shift o p)) (fun i => A*w i) x := by
    unfold tie bit
    split <;> norm_num
  unfold retry
  split
  next h =>
    by_cases t : timeout < 1
    · obtain ⟨u⟩ := reason h t
      have cl : tie (TransportTie.feasible a b (shift o p)) (fun i => A*w i) x = 1 := by
        by_contra no
        exact u.failed (decode bal ints integerA room u.opt no
          (Endpoint.last u.last u.opt no (sep o p)))
      linarith
    linarith
  exact add_nonneg pos clock

end
end Route1.Normal
