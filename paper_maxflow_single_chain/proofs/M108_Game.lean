import Mathlib.Tactic

namespace Route1.Game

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
  | c :: s => c.h + mass s

def bank : Chain → ℝ
  | [] => 0
  | c :: s => 3 * bank s + c.p * prob s * c.h

def fee : ℕ → ℝ
  | 0 => 0
  | n+1 => 3 * fee n + 1

theorem bounds (s : Chain) : 0 ≤ prob s ∧ prob s ≤ 1 ∧ 0 ≤ mass s ∧ 0 ≤ bank s := by
  induction s with
  | nil => simp [prob, mass, bank]
  | cons c s ih =>
    obtain ⟨h,h',k,l⟩ := ih
    have hp := c.p0
    have hh := c.h0
    simp only [prob, mass, bank]
    exact ⟨by positivity, by nlinarith [c.p1], by positivity, by positivity⟩

theorem fee_nonneg (n : ℕ) : 0 ≤ fee n := by
  induction n with
  | zero => simp [fee]
  | succ n ih => rw [fee]; linarith

structure Draw where
  n : ℕ
  wt : Fin n → ℝ
  val : Fin n → Cell
  pos : ∀ i, 0 ≤ wt i
  total : ∑ i, wt i = 1

def avg (D : Draw) (f : Cell → ℝ) := ∑ i, D.wt i * f (D.val i)

theorem average (D : Draw) (f : Cell → ℝ) (x a : ℝ)
    (h : ∀ i, f (D.val i) ≤ x + a*(D.val i).h) :
    avg D f ≤ x + a * avg D Cell.h := by
  calc
    avg D f ≤ ∑ i, D.wt i * (x + a*(D.val i).h) :=
      Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (h i) (D.pos i)
    _ = x + a * avg D Cell.h := by
      simp only [avg, mul_add, Finset.sum_add_distrib, ← Finset.sum_mul, D.total, one_mul]
      rw [Finset.mul_sum]
      congr 1
      apply Finset.sum_congr rfl
      intro i _
      ring

-- A request goes from the head (deepest) towards the tail (shallowest).
-- The final argument is expected payoff. Paying one at [] represents escape.
inductive Cascade (W e : ℝ) : Chain → (Chain → ℝ) → ℝ → Prop
  | exit (f) : Cascade W e [] f 1
  | toss (c : Cell) (s : Chain) (f : Chain → ℝ) (D : Draw)
      (reset : Chain → Draw) (r : ℝ)
      (double : ∀ i, (D.val i).p ≤ 2*c.p)
      (moment : avg D Cell.h ≤ W + mass s)
      (small : ∀ u i, ((reset u).val i).p * ((reset u).val i).h ≤ e)
      (pass : Cascade W e s (fun u => avg (reset u) (fun z => f (z :: u))) r) :
      Cascade W e (c :: s) f
        ((1-c.p) * avg D (fun z => f (z :: s)) + c.p*r)

theorem cascade_bound {W e : ℝ} (hw : 1 ≤ W) (he : 0 ≤ e)
    {s : Chain} {f : Chain → ℝ} {r : ℝ} (game : Cascade W e s f r)
    (a b : ℝ) (ha : 1 ≤ a) (hb : 0 ≤ b)
    (hf : ∀ u, f u ≤ a * bank u + b) :
    r ≤ a * (bank s + prob s * ((2*3^s.length-1)*W - mass s) + fee s.length * e) + b := by
  induction game generalizing a b with
  | exit f =>
    simp only [List.length_nil, bank, prob, mass, fee, pow_zero]
    nlinarith
  | toss c s f D reset r double moment small pass ih =>
    obtain ⟨hp,_,hm,_⟩ := bounds s
    have ha' : 0 ≤ a := by linarith
    have hc := c.p0
    have hc' : 0 ≤ 1-c.p := by linarith [c.p1]
    have H : ∀ u, avg (reset u) (fun z => f (z :: u)) ≤
        (3*a)*bank u + (b+a*e) := by
      intro u
      have aux (i : Fin (reset u).n) :
          f ((reset u).val i :: u) ≤ (3*a)*bank u + (b+a*e) + 0*((reset u).val i).h := by
        let z := (reset u).val i
        have hz : z.p*z.h ≤ e := small u i
        have ht := mul_le_mul_of_nonneg_right (bounds u).2.1
          (mul_nonneg z.p0 z.h0)
        have hu : z.p * prob u * z.h ≤ e := by linarith
        have hv := hf (z :: u)
        rw [bank] at hv
        change f (z :: u) ≤ _ + 0*z.h
        linarith [mul_le_mul_of_nonneg_left hu ha']
      simpa using average (reset u) (fun z => f (z :: u)) ((3*a)*bank u+(b+a*e)) 0 aux
    have hr := ih (3*a) (b+a*e) (by linarith) (by positivity) H
    have G (i : Fin D.n) :
        f (D.val i :: s) ≤ 3*a*bank s+b + (2*a*c.p*prob s)*(D.val i).h := by
      have ht := hf (D.val i :: s)
      rw [bank] at ht
      have hh := (D.val i).h0
      linarith [mul_le_mul_of_nonneg_right (double i)
        (show 0 ≤ a*prob s*(D.val i).h by positivity)]
    have hg := average D (fun z => f (z :: s)) (3*a*bank s+b) (2*a*c.p*prob s) G
    have hn : 0 ≤ (2*a*c.p*prob s)*(W+mass s) := by
      have : 0 ≤ W := by linarith
      positivity
    have hs : avg D (fun z => f (z :: s)) ≤
        3*a*bank s+b + (2*a*c.p*prob s)*(W+mass s) :=
      hg.trans (by gcongr)
    have hf' := fee_nonneg s.length
    have hx := mul_le_mul_of_nonneg_left hs hc'
    have hy := mul_le_mul_of_nonneg_left hr hc
    have hz := mul_le_mul_of_nonneg_left c.p1
      (show 0 ≤ a*(3*fee s.length+1)*e by positivity)
    simp only [bank, prob, mass, List.length_cons, pow_succ, fee]
    linarith only [hx,hy,hz,mul_nonneg hc hn]

theorem replace (e : ℝ) (s t u : Chain) (len : s.length = t.length)
    (small : ∀ z ∈ t, z.p*z.h ≤ e) :
    bank (t ++ u) ≤ bank (s ++ u) + fee t.length * e := by
  induction t generalizing s with
  | nil => simp at len; simp [len, fee]
  | cons z t ih =>
    cases s with
    | nil => simp at len
    | cons x s =>
      have h := ih s (by simpa using len) (fun a ha => small a (by simp [ha]))
      have h₁ := mul_le_mul_of_nonneg_right (bounds (t ++ u)).2.1
        (mul_nonneg z.p0 z.h0)
      have h₂ := mul_nonneg (mul_nonneg x.p0 (bounds (s ++ u)).1) x.h0
      change 3*bank (t ++ u)+z.p*prob (t ++ u)*z.h ≤
        3*bank (s ++ u)+x.p*prob (s ++ u)*x.h + (3*fee t.length+1)*e
      linarith [small z (by simp)]

-- Expected escape indicator less the actual reset fees along the path.
inductive Run (e : ℝ) : Chain → ℝ → Prop
  | stop (s) : Run e s 0
  | lower (s x y) (h : x ≤ y) (r : Run e s y) : Run e s x
  | mix (s x y p) (hp : 0 ≤ p) (hq : p ≤ 1)
      (l : Run e s x) (r : Run e s y) : Run e s (p*x+(1-p)*y)
  | refresh (s t u : Chain) (len : s.length = t.length)
      (small : ∀ z ∈ t, z.p*z.h ≤ e) (v : ℝ) (next : Run e (t ++ u) v) :
      Run e (s ++ u) (v - fee t.length * e)
  | fail (s W f r) (hw : 1 ≤ W) (far : 2*3^s.length*W ≤ mass s)
      (game : Cascade W e s f r) (next : ∀ u, Run e u (f u)) :
      Run e s (r - fee s.length * e)

theorem adaptive {e : ℝ} (he : 0 ≤ e) {s : Chain} {v : ℝ} (run : Run e s v) :
    v ≤ bank s := by
  induction run with
  | stop s => exact (bounds s).2.2.2
  | lower s x y h r ih => exact h.trans ih
  | mix s x y p hp hq l r il ir =>
    linarith [mul_le_mul_of_nonneg_left il hp,
      mul_le_mul_of_nonneg_left ir (show 0 ≤ 1-p by linarith)]
  | refresh s t u len small v next ih => linarith [replace e s t u len small]
  | fail s W f r hw far game next ih =>
    have h := cascade_bound hw he game 1 0 le_rfl le_rfl (by simpa using ih)
    have k : (2*3^s.length-1)*W-mass s ≤ 0 := by linarith
    linarith [mul_nonpos_of_nonneg_of_nonpos (bounds s).1 k]

theorem escape (e : ℝ) (he : 0 ≤ e) (s : Chain) (x cost budget : ℝ)
    (start : ∀ z ∈ s, z.p*z.h ≤ e)
    (run : Run e s (x - cost)) (cap : cost ≤ budget) :
    x ≤ budget + fee s.length * e := by
  have aux (u : Chain) (small : ∀ z ∈ u, z.p*z.h ≤ e) : bank u ≤ fee u.length * e := by
    induction u with
    | nil => simp [bank, fee]
    | cons z t ih =>
      have hz := mul_le_mul_of_nonneg_right (bounds t).2.1 (mul_nonneg z.p0 z.h0)
      have ht := ih (fun a ha => small a (by simp [ha]))
      rw [bank, List.length_cons, fee]
      linarith [small z (by simp)]
  linarith [adaptive he run, aux s start]

end Route1.Game
