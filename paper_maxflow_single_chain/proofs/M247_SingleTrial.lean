import M246_OneTree

namespace Route1.SingleTrial
open Accounts Experiment Execution Fibers Isolation OneTree Stopping
noncomputable section

structure Params where
  R : Rates
  m : ℕ
  r : ℕ
  t : ℕ
  s : ℕ
  K : ℕ
  d : ℕ
  k : ℕ
  L : ℕ
  a : ℕ
  h : ℕ
  S : ℕ
  P : ℝ
  big : 16 ≤ S
  hp : 1 ≤ P
  width : 24*(1+2*P)^d ≤ S

variable (Q : Params)
def base := fixed Q.R Q.m Q.r Q.t Q.s Q.K Q.d Q.k Q.L Q.a
def ordinary := base Q+Q.R.hit*(128*(Q.h:ℝ)^2*Q.t)
def budget : Budget where
  P := Q.P
  e := 1/(Q.S:ℝ)^88
  d := Q.d
  N := Q.S^8
  cap := (Q.S:ℝ)^4
  base := base Q
  hit := Q.R.hit
  hp := zero_le_one.trans Q.hp
  he := by positivity
  large := Q.big.trans (by simpa using Nat.pow_le_pow_right (show 1 ≤ Q.S from le_trans (by decide) Q.big) (by decide : 1 ≤ 8))
  clock := by have h : 0 < Q.S := lt_of_lt_of_le (by decide) Q.big; positivity
  ordinary := by
    have a := Q.R.b0
    have b := Q.R.f0
    have c := Q.R.g0
    have d := Q.R.t0
    unfold base fixed
    dsimp only
    positivity
  unit := Q.R.h0

def start := initial Q.h Q.t (2*(Q.S^4+1)) (Q.S^4)

theorem rare :
    (budget Q).cap * ((↑(2*(Q.S^4+1) : ℕ):ℝ)*toll (budget Q) +
      (↑(Q.S^4 : ℕ):ℝ)/((budget Q).N:ℝ)^8) ≤ 1 := by
  have big : (16:ℝ) ≤ Q.S := by exact_mod_cast Q.big
  have a := Combined.rare (r := 2) big Q.hp Q.width (by nlinarith)
  simp only [budget,toll,Credit.rate]
  push_cast
  exact le_trans (le_of_eq (by ring)) a

variable {E V : Type} [Fintype E] {r : ℕ}

theorem finish {x : State Q.h} {o : Out} {tie timeout : ℝ}
    (part : Stop Q.R Q.m Q.r Q.t Q.s Q.K Q.d Q.k Q.L Q.a E
      ((Q.S:ℝ)^4) x.hits timeout o.work 0)
    (cover : retry o ≤ tie+timeout) :
    Valid (budget Q) tie x (.leaf o) :=
  .stop (charged rfl rfl part cover)

theorem once (a b : E → V) (d : V → ℝ) (c : E → ℝ) (pos : 0 < r)
    (room : 8*Fintype.card E ≤ r) (T : Seed E r → Tree)
    (paths : ∀ x, Valid (budget Q) (tie (TransportTie.feasible a b d) c x) (start Q) (T x))
    (fit : 16*ordinary Q ≤ (Q.S:ℝ)^4) :
    expected T retry ≤ 1/4 ∧ expected T Out.work ≤ ordinary Q+1 := by
  have big : (16:ℝ) ≤ Q.S := by exact_mod_cast Q.big
  have clock : (16:ℝ) ≤ (Q.S:ℝ)^4 :=
    big.trans (by simpa using pow_le_pow_right₀ (show (1:ℝ) ≤ Q.S by linarith) (by decide : 1 ≤ 4))
  exact OneTree.trial (budget Q) _ _ pos room T _ _ _ paths (rare Q) clock fit

end
end Route1.SingleTrial
