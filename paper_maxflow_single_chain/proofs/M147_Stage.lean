import M146_Quiet

namespace Route1.Stage

open Bank Quiet Coarea

variable {V E : Type} [Fintype V] [Fintype E]

-- z records the post-request bank, with a unit payment on escape.
-- The graph can depend on the current history. Its displayed edges
-- are indexed separately from the original physical edges.
inductive Draw (I : Input V E) (P e : ℝ) : Chain → ℝ → Prop
  | exit : Draw I P e [] 1
  | coin {s p t} (anc : Prefix I s p t) (budget : t ≤ W I) (c : Cell)
      (self : Law Cell) (pass : Law (Option Chain × Cell))
      (double : ∀ i, (self.x i).p ≤ 2*c.p)
      (small : ∀ i, (pass.x i).2.p * (pass.x i).2.h ≤ e)
      (n : ℕ) (a b : Fin n → V) (w : Fin n → ℝ)
      (dom : ∀ S : Set V, tv a b w (ind S) ≤ 2*tv I.a I.b I.w (ind S ∘ p))
      (bill : Fin self.n → Fin n → ℝ)
      (prices : ∀ i, (self.x i).h ≤ tv a b (bill i) I.x)
      (rows : ∀ f, (∑ i, self.w i * bill i f) ≤ P/2*w f)
      (up : Draw I P e s (expect pass (fun z => pay (1+2*P) z.1))) :
      Draw I P e (c::s) ((1-c.p)*expect self (fun y => bank (1+2*P) (y::s)) +
        c.p*expect pass (fun x => pay (1+2*P) (restore x)))

theorem certify {I : Input V E} {s z P e} (hp : 0 ≤ P) (he : 0 ≤ e)
    (draw : Draw I P e s z) :
    Toss (1+2*P) (3*P) (W I) e s z := by
  induction draw with
  | exit => exact Toss.exit
  | coin anc budget c self pass double small n a b w dom bill prices rows _ ih =>
    exact from_laws (by linarith) he c _ self pass double
      (draw_moment I anc budget hp a b w dom self bill prices rows) small ih

-- N counts remaining events on the longest path. The final real index
-- measures escape probability BEFORE subtracting any event charges.
inductive History (V E : Type) [Fintype V] [Fintype E] (P e : ℝ) (d : ℕ) :
    ℕ → Chain → ℝ → Prop
  | stop (s) (N : ℕ) : History V E P e d N s 0
  | branch {s N} (n : ℕ) (wt v : Fin n → ℝ) (pos : ∀ i, 0 ≤ wt i)
      (total : ∑ i, wt i = 1) (next : ∀ i, History V E P e d N s (v i)) :
      History V E P e d N s (∑ i, wt i*v i)
  | reset {N v} (s t u : Chain) (len : s.length = t.length) (depth : t.length ≤ d)
      (small : ∀ z ∈ t, z.p*z.h ≤ e) (next : History V E P e d N (t++u) v) :
      History V E P e d (N+1) (s++u) v
  | failed {s p t N b err} (I : Input V E) (chain : Prefix I s p t)
      (test : EndTest I p) (change : t ≤ W I) (remote : Remote I b err)
      (hj : 24*(1+2*P)^s.length ≤ I.J) (depth : s.length ≤ d)
      (n : ℕ) (wt v : Fin n → ℝ) (after : Fin n → Chain) (pos : ∀ i, 0 ≤ wt i)
      (exit : ℝ) (probability : 0 ≤ exit ∧ exit + ∑ i, wt i = 1)
      (event : Draw I P e s (exit + ∑ i, wt i*bank (1+2*P) (after i)))
      (next : ∀ i, History V E P e d N (after i) (v i)) :
      History V E P e d (N+1) s (exit + ∑ i, wt i*v i)

theorem weighted (n : ℕ) (wt v z : Fin n → ℝ) (pos : ∀ i, 0 ≤ wt i)
    (total : ∑ i, wt i ≤ 1) {u : ℝ} (hu : 0 ≤ u) (row : ∀ i, v i-u ≤ z i) :
    (∑ i, wt i*v i) - u ≤ ∑ i, wt i*z i := by
  have h := Finset.sum_le_sum (s := Finset.univ)
    (fun i _ => mul_le_mul_of_nonneg_left (row i) (pos i))
  simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul] at h
  linarith [mul_le_mul_of_nonneg_right total hu]

theorem simulate {P e d N s v} (hp : 0 ≤ P) (he : 0 ≤ e)
    (path : History V E P e d N s v) :
    ∃ z, v-N*(fee (1+2*P) d*e) ≤ z ∧ Run (1+2*P) (3*P) e s z := by
  have hr : 1 ≤ 1+2*P := by linarith
  have fm : Monotone (fee (1+2*P)) := monotone_nat_of_le_succ (fun n => by
    rw [fee]; nlinarith [(geometric hr n).1])
  have cost (k : ℕ) : 0 ≤ (k : ℝ)*(fee (1+2*P) d*e) :=
    mul_nonneg (by positivity) (mul_nonneg (geometric hr d).1 he)
  induction path with
  | stop s N => exact ⟨0, by linarith [cost N], Run.stop s⟩
  | @branch s N n wt v pos total _ ih =>
    choose z hz game using ih
    exact ⟨_, weighted n wt v z pos total.le (cost N) hz,
      Run.branch s n wt z pos total game⟩
  | @reset N v s t u len depth small _ ih =>
    obtain ⟨z,hz,game⟩ := ih
    refine ⟨_, ?_, Run.ordinary s t u len small z game⟩
    rw [Nat.cast_succ]
    linarith [mul_le_mul_of_nonneg_right (fm depth) he]
  | @failed s p t N b err I chain test change remote hj depth n wt v after pos exit pr event _ ih =>
    choose z hz game using ih
    have term := dual p I.g I.a I.b I.w I.J 2 test I.x
    refine ⟨_, ?_, Run.failed (size I) (project I chain) change (far I remote)
      (by linarith [le_abs_self (I.J * dot I.g (I.x ∘ p))])
      ((threshold _ hp _).trans hj) n wt z after pos exit pr (certify hp he event) game⟩
    rw [Nat.cast_succ]
    linarith [mul_le_mul_of_nonneg_right (fm depth) he,
      weighted n wt v z pos (by linarith [pr.1,pr.2]) (cost N) hz]

theorem leakage {P e N s v} (hp : 0 ≤ P) (he : 0 ≤ e)
    (start : ∀ z ∈ s, z.p*z.h ≤ e)
    (path : History V E P e s.length N s v) :
    v ≤ (N+1 : ℝ)*fee (1+2*P) s.length*e := by
  obtain ⟨z,hz,game⟩ := simulate hp he path
  have h := escape (R := 1+2*P) (b := 3*P) (by linarith) he (by positivity)
    s z 0 start (by rwa [sub_zero])
  linarith

end Route1.Stage
