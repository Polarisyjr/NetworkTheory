import M238_Phase
import M193_Combined

namespace Route1.Accounts
open Finset Bank Credit Phase
noncomputable section

structure Budget where
  P : ℝ
  e : ℝ
  d : ℕ
  N : ℕ
  cap : ℝ
  base : ℝ
  hit : ℝ
  hp : 0 ≤ P
  he : 0 ≤ e
  large : 16 ≤ N
  clock : 0 < cap
  ordinary : 0 ≤ base
  unit : 0 ≤ hit

structure State (h : ℕ) where
  mode : Mode
  events : ℕ
  calls : ℕ
  free : ℕ
  pending : Fin h → ℕ
  hits : ℕ

def initial (h t a b : ℕ) : State h := ⟨.idle,a,b,t,fun _ => 0,0⟩
variable {h : ℕ} (B : Budget) (x : State h)

def toll := fee (rate B.P) B.d*B.e
def risk := value B.P B.e x.mode + x.events*toll B + x.calls/(B.N:ℝ)^8
def reports (x : State h) := (x.hits:ℝ) + 128*h*WindowBudget.bank x.free x.pending
def score := B.base+B.hit*reports x+B.cap*risk B x

theorem cash : value B.P B.e x.mode ≤ risk B x := by
  have t : 0 ≤ toll B := mul_nonneg (geometric (ge B.hp) _).1 B.he
  unfold risk
  exact le_trans (le_add_of_nonneg_right (by positivity)) (le_add_of_nonneg_right (by positivity))

theorem baseline : B.base+B.hit*x.hits ≤ score B x := by
  have r := (Phase.nonneg B.hp B.he x.mode).trans (cash B x)
  exact le_trans (add_le_add le_rfl (mul_le_mul_of_nonneg_left
    (le_add_of_nonneg_right (by positivity)) B.unit))
    (le_add_of_nonneg_right (mul_nonneg B.clock.le r))

theorem damage (h : x.mode = .lost) : B.cap ≤ score B x := by
  have r := cash B x
  rw [h,value] at r
  have a := B.ordinary
  have b := B.unit
  unfold score reports
  exact le_trans (le_mul_of_one_le_right B.clock.le r)
    (le_add_of_nonneg_left (by positivity))

theorem open_score (h t a b : ℕ) :
    score B (initial h t a b) = B.base + B.hit*(128*(h:ℝ)^2*t) +
      B.cap*(a*toll B + b/(B.N:ℝ)^8) := by
  simp [score,initial,risk,value,reports,WindowBudget.bank]
  left
  ring

theorem shift {q t} (a : Shift B.P B.e B.d x.mode q t) (room : t ≤ x.events) :
    score B {x with mode := q, events := x.events-t} ≤ score B x := by
  apply add_le_add le_rfl
  apply mul_le_mul_of_nonneg_left _ B.clock.le
  have s := change B.hp B.he a
  simp only [risk,Nat.cast_sub room,toll]
  linarith

theorem step (k : ℕ) (eq : x.free = k+1) :
    score B {x with free := k, pending := fun j => x.pending j+1} = score B x := by
  simp only [score,reports,WindowBudget.advance,eq,risk]

theorem read :
    score B {x with pending := fun _ : Fin h => 0} ≤ score B x := by
  apply add_le_add _ le_rfl
  apply add_le_add le_rfl
  apply mul_le_mul_of_nonneg_left _ B.unit
  apply add_le_add le_rfl
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  exact_mod_cast (show WindowBudget.bank _ (fun _ : Fin h => 0) ≤ WindowBudget.bank _ _ from
    Nat.add_le_add_left (sum_le_sum fun _ _ => Nat.zero_le _) _)

end
end Route1.Accounts
