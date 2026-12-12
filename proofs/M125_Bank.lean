import Mathlib.Tactic

namespace Route1.Bank

-- The head is the deepest forest. h is its installation value, not rescaled.
structure Cell where
  p : ℝ
  h : ℝ
  p0 : 0 ≤ p
  p1 : p ≤ 1
  h0 : 0 ≤ h

abbrev Chain := List Cell

def prob : Chain → ℝ
  | [] => 1
  | c :: s => c.p * prob s

def mass : Chain → ℝ
  | [] => 0
  | c :: s => mass s + c.h

def bank (R : ℝ) : Chain → ℝ
  | [] => 0
  | c :: s => R * bank R s + c.p * prob s * c.h

def fee (R : ℝ) : ℕ → ℝ
  | 0 => 0
  | n+1 => R * fee R n + 1

def debit (R b W : ℝ) (s : Chain) :=
  R^s.length + 2*b*W*fee R s.length - mass s

variable {R b W e : ℝ}

theorem bounds (hr : 1 ≤ R) (s : Chain) :
    0 ≤ prob s ∧ prob s ≤ 1 ∧ 0 ≤ mass s ∧ 0 ≤ bank R s := by
  have hr' : 0 ≤ R := by linarith
  induction s with
  | nil => simp [prob, mass, bank]
  | cons c s ih =>
    obtain ⟨h,k,u,v⟩ := ih
    have hp := c.p0
    have hh := c.h0
    simp only [prob, mass, bank]
    exact ⟨by positivity, by nlinarith [c.p1], by positivity, by positivity⟩

theorem geometric (hr : 1 ≤ R) (n : ℕ) :
    0 ≤ fee R n ∧ (R-1)*fee R n = R^n-1 := by
  induction n with
  | zero => simp [fee]
  | succ n ih =>
    rw [fee, pow_succ]
    constructor
    · nlinarith [ih.1]
    · linarith [congrArg (fun x => R*x) ih.2]

-- t is total drift of surviving forest edges. D is accumulated score loss.
inductive Trace (W : ℝ) : Chain → ℝ → ℝ → ℝ → Prop
  | start (X : ℝ) (x : X ≤ 2*W) : Trace W [] X 0 0
  | step {s X D t} (prior : Trace W s X D t) (c : Cell) (U a Y L : ℝ)
      (drift : U ≤ c.h+a) (load : Y ≤ X+U) (test : L ≤ U) :
      Trace W (c :: s) Y (D+L) (t+a)

theorem trace {s X D t} (tr : Trace W s X D t) :
    X ≤ 2*W+mass s+t ∧ D ≤ mass s+t := by
  induction tr with
  | start => simp [mass]; assumption
  | step _ _ _ _ _ _ _ _ _ ih =>
    rw [mass]
    constructor <;> linarith [ih.1, ih.2]

theorem moment {s X D t u P : ℝ} (hp : 0 ≤ P) (w : t ≤ W)
    (x : X ≤ 2*W+s+t) (draw : u ≤ P*X) (loss : D = 1+2*P) :
    u ≤ 3*P*W+(D-1)/2*s := by
  rw [loss]
  linarith [mul_le_mul_of_nonneg_left x hp, mul_le_mul_of_nonneg_left w hp]

theorem expensive (hr : 1 ≤ R) (hw : 1 ≤ W) (hb : 0 ≤ b)
    {s X D t} (tr : Trace W s X D t) (drift : t ≤ W)
    {J G : ℝ} (far : W/2 ≤ G) (terminal : J*G ≤ D+2*X)
    (scale : 6*(3+R^s.length+2*b*fee R s.length) ≤ J) :
    debit R b W s ≤ 0 := by
  obtain ⟨x,d⟩ := trace tr
  have hf := (geometric hr s.length).1
  have hr' : 0 ≤ R := by linarith
  have hw' : 0 ≤ W/2 := by linarith
  have hj : 0 ≤ J := le_trans (by positivity) scale
  unfold debit
  linarith [mul_le_mul_of_nonneg_right scale hw', mul_le_mul_of_nonneg_left far hj,
    mul_le_mul_of_nonneg_left hw (show 0 ≤ R^s.length by positivity)]

theorem threshold (P : ℝ) (hp : 0 ≤ P) (d : ℕ) :
    6*(3+(1+2*P)^d+2*(3*P)*fee (1+2*P) d) ≤ 24*(1+2*P)^d := by
  linarith [(geometric (R := 1+2*P) (by linarith) d).2]

-- Expected post-request bank, plus one on escape. The expectation is
-- conditional at the actual history. Deeper reset coins can depend on that history.
inductive Toss (R b W e : ℝ) : Chain → ℝ → Prop
  | exit : Toss R b W e [] 1
  | coin (c : Cell) (s : Chain) (p : ℝ) (double : p ≤ 2*c.p) (pos : 0 ≤ p)
      (u : ℝ) (nonneg : 0 ≤ u) (mean : u ≤ b*W+(R-1)/2*mass s)
      (r : ℝ) (up : Toss R b W e s r)
      (z : ℝ) (bound : z ≤ (1-c.p)*(R*bank R s+p*prob s*u)+c.p*(R*r+e)) :
      Toss R b W e (c :: s) z

-- A finite distribution may list equal outcomes several times. Each entry can
-- remember a different history. In particular a reset can depend on the new tail.
structure Law (α : Type) where
  n : ℕ
  w : Fin n → ℝ
  x : Fin n → α
  pos : ∀ i, 0 ≤ w i
  total : ∑ i, w i = 1

def expect {α : Type} (L : Law α) (f : α → ℝ) : ℝ := ∑ i, L.w i*f (L.x i)

theorem expectation {α : Type} (L : Law α) (f g : α → ℝ) (a t : ℝ)
    (row : ∀ i, f (L.x i) ≤ a*g (L.x i)+t) :
    expect L f ≤ a*expect L g+t := by
  unfold expect
  calc
    _ ≤ ∑ i, L.w i*(a*g (L.x i)+t) :=
      Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (row i) (L.pos i)
    _ = _ := by
      simp only [mul_add, Finset.sum_add_distrib, ← Finset.sum_mul, L.total, one_mul]
      rw [Finset.mul_sum]
      congr 1
      apply Finset.sum_congr rfl
      intro i _
      ring

def pay (R : ℝ) : Option Chain → ℝ
  | none => 1
  | some s => bank R s

def restore (x : Option Chain × Cell) := x.1.map (fun s => x.2 :: s)

theorem from_laws (hr : 1 ≤ R) (he : 0 ≤ e) (c : Cell) (s : Chain)
    (self : Law Cell) (pass : Law (Option Chain × Cell))
    (double : ∀ i, (self.x i).p ≤ 2*c.p)
    (mean : expect self Cell.h ≤ b*W+(R-1)/2*mass s)
    (small : ∀ i, (pass.x i).2.p * (pass.x i).2.h ≤ e)
    (up : Toss R b W e s (expect pass (fun x => pay R x.1))) :
    Toss R b W e (c::s)
      ((1-c.p)*expect self (fun y => bank R (y::s)) +
        c.p*expect pass (fun x => pay R (restore x))) := by
  have hs := (bounds hr s).1
  have hp := c.p0
  have hu : 0 ≤ expect self Cell.h :=
    Finset.sum_nonneg fun i _ => mul_nonneg (self.pos i) (self.x i).h0
  apply Toss.coin c s (2*c.p) le_rfl (by positivity) _ hu mean _ up
  apply add_le_add
  · apply mul_le_mul_of_nonneg_left _ (by linarith [c.p1] : 0 ≤ 1-c.p)
    rw [add_comm (R*bank R s)]
    apply expectation self _ Cell.h
    intro i
    rw [bank, add_comm]
    exact add_le_add_right (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_right (double i) hs) (self.x i).h0) _
  · apply mul_le_mul_of_nonneg_left _ hp
    apply expectation pass _ (fun x => pay R x.1)
    intro i
    have hi := small i
    generalize pass.x i = z at hi ⊢
    rcases z with ⟨_|u, y⟩
    · simp [restore, pay]; linarith
    · have h := mul_le_mul_of_nonneg_right (bounds hr u).2.1 (mul_nonneg y.p0 y.h0)
      simp only [restore, Option.map, pay, bank] at hi ⊢
      linarith

theorem toss (hr : 1 ≤ R) (he : 0 ≤ e)
    {s z} (event : Toss R b W e s z) :
    z ≤ bank R s + prob s * debit R b W s + fee R s.length * e := by
  have hr' : 0 ≤ R := by linarith
  induction event with
  | exit => simp [bank, prob, debit, mass, fee]
  | coin c s p double pos u nonneg mean r up z bound ih =>
    have hc := c.p0
    have h1 : 0 ≤ 1-c.p := by linarith [c.p1]
    have hs := (bounds hr s).1
    have hf := (geometric hr s.length).1
    have self : (1-c.p)*(p*prob s*u) ≤
        2*c.p*prob s*(b*W+(R-1)/2*mass s) := by
      have h : (1-c.p)*p ≤ 2*c.p := by nlinarith
      rw [← mul_assoc, ← mul_assoc]
      gcongr
    have pass := mul_le_mul_of_nonneg_left ih (show 0 ≤ c.p*R by positivity)
    have cap := mul_le_mul_of_nonneg_left c.p1
      (show 0 ≤ (R*fee R s.length+1)*e by positivity)
    simp only [bank, prob, debit, mass, List.length_cons, fee, pow_succ] at pass ⊢
    linarith only [bound, self, pass, cap]

theorem reset (hr : 1 ≤ R) (s t u : Chain) (len : s.length = t.length)
    (small : ∀ z ∈ t, z.p*z.h ≤ e) :
    bank R (t++u) ≤ bank R (s++u) + fee R t.length*e := by
  have hr' : 0 ≤ R := by linarith
  induction t generalizing s with
  | nil => simp at len; simp [len, fee]
  | cons y t ih =>
    cases s with
    | nil => simp at len
    | cons x s =>
      have h := ih s (by simpa using len) (fun a ha => small a (by simp [ha]))
      have h₁ := mul_le_mul_of_nonneg_right (bounds hr (t++u)).2.1 (mul_nonneg y.p0 y.h0)
      have h₂ := mul_nonneg (mul_nonneg x.p0 (bounds hr (s++u)).1) x.h0
      change R*bank R (t++u)+y.p*prob (t++u)*y.h ≤
        R*bank R (s++u)+x.p*prob (s++u)*x.h + (R*fee R t.length+1)*e
      linarith [small y (by simp), mul_le_mul_of_nonneg_left h hr']

-- The net payoff is the escape indicator less actual event charges.
-- A decision can carry arbitrary other state, even if the chains coincide.
inductive Run (R b e : ℝ) : Chain → ℝ → Prop
  | stop (s) : Run R b e s 0
  | branch (s : Chain) (n : ℕ) (wt v : Fin n → ℝ)
      (pos : ∀ i, 0 ≤ wt i) (total : ∑ i, wt i = 1)
      (next : ∀ i, Run R b e s (v i)) :
      Run R b e s (∑ i, wt i*v i)
  | ordinary (s t u : Chain) (len : s.length = t.length)
      (small : ∀ z ∈ t, z.p*z.h ≤ e) (v : ℝ) (next : Run R b e (t++u) v) :
      Run R b e (s++u) (v-fee R t.length*e)
  | failed {s W X D t J G} (hw : 1 ≤ W) (tr : Trace W s X D t)
      (drift : t ≤ W) (far : W/2 ≤ G) (terminal : J*G ≤ D+2*X)
      (scale : 6*(3+R^s.length+2*b*fee R s.length) ≤ J)
      (n : ℕ) (wt v : Fin n → ℝ) (after : Fin n → Chain)
      (pos : ∀ i, 0 ≤ wt i) (exit : ℝ) (probability : 0 ≤ exit ∧ exit + ∑ i, wt i = 1)
      (event : Toss R b W e s (exit + ∑ i, wt i*bank R (after i)))
      (next : ∀ i, Run R b e (after i) (v i)) :
      Run R b e s (exit + ∑ i, wt i*v i - fee R s.length*e)

theorem adaptive (hr : 1 ≤ R) (he : 0 ≤ e) (hb : 0 ≤ b) {s z}
    (game : Run R b e s z) : z ≤ bank R s := by
  induction game with
  | stop s => exact (bounds hr s).2.2.2
  | branch s n wt v pos total next ih =>
    calc
      _ ≤ ∑ i, wt i * bank R s :=
        Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (ih i) (pos i)
      _ = _ := by rw [← Finset.sum_mul, total, one_mul]
  | ordinary s t u len small v next ih => linarith [reset hr s t u len small]
  | @failed s W X D t J G hw tr drift far terminal scale n wt v after pos exit probability event next ih =>
    have h := toss hr he event
    have hk := mul_nonpos_of_nonneg_of_nonpos (bounds hr s).1
      (expensive hr hw hb tr drift far terminal scale)
    have hsum : ∑ i, wt i*v i ≤ ∑ i, wt i*bank R (after i) :=
      Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (ih i) (pos i)
    linarith

theorem escape (hr : 1 ≤ R) (he : 0 ≤ e) (hb : 0 ≤ b) (s : Chain) (x cost : ℝ)
    (start : ∀ z ∈ s, z.p*z.h ≤ e)
    (game : Run R b e s (x-cost)) :
    x ≤ cost + fee R s.length*e := by
  have init (t : Chain) (low : ∀ z ∈ t, z.p*z.h ≤ e) :
      bank R t ≤ fee R t.length*e := by
    induction t with
    | nil => simp [bank, fee]
    | cons c t ih =>
      have h := mul_le_mul_of_nonneg_right (bounds hr t).2.1 (mul_nonneg c.p0 c.h0)
      rw [bank, List.length_cons, fee]
      linarith [low c (by simp), mul_le_mul_of_nonneg_left
        (ih (fun a ha => low a (by simp [ha]))) (show 0 ≤ R by linarith)]
  linarith [adaptive hr he hb game, init s start]

end Route1.Bank
