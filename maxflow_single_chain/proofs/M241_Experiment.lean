import M240_LocalDraw

namespace Route1.Experiment
open Finset Bank Accounts
noncomputable section

structure Out where
  work : ℝ
  again : Bool
  paid : 0 ≤ work

def retry (o : Out) : ℝ := if o.again then 1 else 0

-- Children are indexed by outcomes, without identifying repeated states.
inductive Tree where
  | leaf (o : Out)
  | toss (c : Cell) (self pass : Tree)
  | draw {n : ℕ} (p : Fin n → ℝ) (pos : ∀ i, 0 ≤ p i) (total : ∑ i, p i = 1)
      (child : Fin n → Tree)

def avg (f : Out → ℝ) : Tree → ℝ
  | .leaf o => f o
  | .toss c l r => (1-c.p)*avg f l+c.p*avg f r
  | .draw p _ _ child => ∑ i, p i*avg f (child i)

theorem mono {f g : Out → ℝ} (le : ∀ o, f o ≤ g o) (T : Tree) : avg f T ≤ avg g T := by
  induction T with
  | leaf o => exact le o
  | toss c l r a b =>
    exact add_le_add
      (mul_le_mul_of_nonneg_left a (sub_nonneg.mpr c.p1)) (mul_le_mul_of_nonneg_left b c.p0)
  | draw p pos _ _ ih => exact sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (ih i) (pos i)

theorem center (f : Out → ℝ) (a b : ℝ) (T : Tree) :
    avg (fun o => a*(f o-b)) T = a*(avg f T-b) := by
  induction T with
  | leaf => rfl
  | toss c l r left right => rw [avg,avg,left,right]; ring
  | draw p _ total child ih =>
    rw [avg,avg]
    simp_rw [ih,mul_left_comm (p _) a]
    rw [← mul_sum]
    simp_rw [mul_sub (p _)]
    rw [sum_sub_distrib,← sum_mul,total,one_mul]

def grade (B : Budget) (tie : ℝ) (o : Out) := max o.work (B.cap*(retry o-tie))

theorem recover {B : Budget} {tie u : ℝ} {T : Tree} (h : avg (grade B tie) T ≤ u) :
    avg Out.work T ≤ u ∧ B.cap*(avg retry T-tie) ≤ u := by
  rw [← center]
  exact ⟨(mono (fun _ => le_max_left _ _) T).trans h,(mono (fun _ => le_max_right _ _) T).trans h⟩

variable {h : ℕ} {B : Budget} {x : State h} {o : Out} {tie : ℝ}

-- This check is pathwise. A clean interrupted branch must pay for its
-- work through the stopping point, including any unfinished operation.
structure Ended (B : Budget) (x : State h) (o : Out) (tie : ℝ) : Prop where
  spent : o.work ≤ B.base+B.hit*x.hits
  failed : B.cap*(retry o-tie) ≤ B.base+B.hit*x.hits

theorem charged {E : Type} [Fintype E] {R : Stopping.Rates}
    {m r t s K d k L a : ℕ} {timeout : ℝ}
    (base : B.base = Stopping.fixed R m r t s K d k L a) (unit : B.hit = R.hit)
    (part : Stopping.Stop R m r t s K d k L a E B.cap x.hits timeout o.work 0)
    (cover : retry o ≤ tie+timeout) : Ended B x o tie := by
  have before := part.charge.trans (add_le_add (Stopping.bounded part.toCharges) le_rfl)
  rw [← base,← unit] at before
  have a := part.after
  have b := part.timer
  exact ⟨by linarith, (mul_le_mul_of_nonneg_left
    (show retry o-tie ≤ timeout by linarith) B.clock.le).trans (b.trans before)⟩

theorem good (path : Ended B x o tie) : grade B tie o ≤ score B x :=
  (max_le path.spent path.failed).trans (baseline B x)

theorem bad (broken : x.mode = .lost) (limit : o.work ≤ B.cap) (pos : 0 ≤ tie) :
    grade B tie o ≤ score B x := by
  refine le_trans (max_le limit ?_) (damage B x broken)
  apply mul_le_of_le_one_right B.clock.le
  unfold retry
  split <;> linarith

end
end Route1.Experiment
