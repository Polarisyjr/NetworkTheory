import M136_Frozen

namespace Route1.Flat

-- One record for each block lifetime, including partial lifetimes at
-- the end of a prefix. x,y,r are retirement counts in units of Delta.
structure Life (L : ℕ) where
  D : ℕ
  moved : ℕ
  x : ℝ
  y : ℝ
  r : ℝ
  b : ℝ
  δ : ℝ
  hb : 1 ≤ b
  hd : 0 < δ
  small : δ ≤ 1
  nonneg : 0 ≤ y
  budget : δ*x ≤ 2*D
  rare : 16*b*y ≤ r
  mass : 6*r ≤ 8*b*D + 8*b*(x+y)
  out : (moved : ℝ) ≤ r
  scale : 8*b ≤ δ*L

theorem release {L : ℕ} (c : Life L) : c.moved ≤ L*c.D := by
  have h := Frozen.absorb c.hb (Nat.cast_nonneg c.D) c.hd c.small c.nonneg
    c.budget c.rare c.mass
  have u : (c.moved : ℝ) ≤ (L : ℝ)*c.D := by
    apply le_of_mul_le_mul_left _ c.hd
    linarith [mul_le_mul_of_nonneg_left c.out c.hd.le,
      mul_le_mul_of_nonneg_right c.scale (Nat.cast_nonneg (α := ℝ) c.D)]
  exact_mod_cast u

theorem all_blocks {L D : ℕ} {ι : Type} [Fintype ι] (c : ι → Life L)
    (owner : ∑ i, (c i).D ≤ D) : ∑ i, (c i).moved ≤ L*D := by
  apply le_trans (Finset.sum_le_sum (s := Finset.univ) (fun i _ => release (c i)))
  rw [← Finset.mul_sum]
  exact Nat.mul_le_mul_left _ owner

-- B = capacity of the exact buffer. Indices are current occupancy,
-- cumulative arrivals, number of post-installation builds, output births.
-- A batch can skip old-block work and jump directly to a fresh table.
inductive Trace (B : ℕ) : ℕ → ℕ → ℕ → ℕ → Prop
  | start {z} (small : z ≤ B) : Trace B 0 0 0 z
  | keep {u g f z} (past : Trace B u g f z)
      (a v t : ℕ) (buffer : v ≤ u+a) (room : v ≤ B) (new : t ≤ a) :
      Trace B v (g+a) f (z+t)
  | rebuild {u g f z} (past : Trace B u g f z)
      (a t : ℕ) (full : B ≤ u+a) (small : t ≤ B) :
      Trace B 0 (g+a) (f+1) (z+t)

theorem balance_trace {B u g f z} (t : Trace B u g f z) :
    u ≤ B ∧ B*f+u ≤ g ∧ z ≤ B+g+B*f := by
  induction t with
  | start s => simp [s]
  | keep _ a v t buffer room new ih => omega
  | rebuild _ a t full small ih => rw [Nat.mul_succ]; omega

-- Each trace is for a single forest installation. Both initial and
-- later static tables can represent the full input volume n.
structure Install (n B L : ℕ) where
  u : ℕ
  g : ℕ
  f : ℕ
  z : ℕ
  edits : ℕ
  output : ℕ
  trace : Trace B u g f z
  lifeCount : ℕ
  lives : Fin lifeCount → Life L
  owner : ∑ i, (lives i).D ≤ edits
  arrivals : g ≤ edits + ∑ i, (lives i).moved
  -- An ID can be born and withdrawn at most once each.
  both : output ≤ 2*z

variable {n B L k : ℕ}

theorem local_cost (t : Install n B L) (scale : n ≤ 4*k*B) (space : B ≤ n) :
    t.output ≤ 2*n + 4*(L+1)*t.edits ∧
    n*(1+t.f) ≤ n + 4*k*(L+1)*t.edits := by
  obtain ⟨_,balance,births⟩ := balance_trace t.trace
  have hg : t.g ≤ (L+1)*t.edits := by
    rw [Nat.succ_mul]
    have h := all_blocks t.lives t.owner
    have a := t.arrivals
    omega
  constructor
  · rw [mul_assoc]
    have := t.both
    omega
  · rw [mul_add, mul_one, mul_assoc (4*k)]
    apply Nat.add_le_add_left
    apply le_trans (Nat.mul_le_mul_right _ scale)
    rw [mul_assoc]
    exact Nat.mul_le_mul_left _ (by omega)

-- Different installations and weight classes need no independence.
theorem layer {C : ℕ} (t : Fin C → Install n B L)
    (scale : n ≤ 4*k*B) (space : B ≤ n) :
    (∑ i, (t i).output) ≤ 2*(n*C) + 4*(L+1)*∑ i, (t i).edits ∧
    (∑ i, n*(1+(t i).f)) ≤ n*C + 4*k*(L+1)*∑ i, (t i).edits := by
  constructor
  · have h := Finset.sum_le_sum (s := Finset.univ)
      (fun i _ => (local_cost (t i) scale space).1)
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin, smul_eq_mul, mul_comm C, mul_assoc 2] at h
    rw [Finset.mul_sum]; exact h
  · have h := Finset.sum_le_sum (s := Finset.univ)
      (fun i _ => (local_cost (t i) scale space).2)
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin, smul_eq_mul, mul_comm C] at h
    rw [Finset.mul_sum]; exact h

end Route1.Flat
