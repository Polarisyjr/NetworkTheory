import M270_PortCounts

namespace Route1.BlockLog
open Classical Finset Departures Orders PortCounts HeightTrace
noncomputable section

-- Within one block the initial edge addresses are permanent.
-- R is external, J includes row drains, M is the set released alive.
structure Block (L : ℕ) where
  V : Type
  E : Type
  finite : Fintype E
  D : ℕ
  k : ℕ
  N : ℕ
  b : ℤ
  H : ℤ
  p : ℝ
  δ : ℝ
  x : E → Bool
  G : @Graph V E finite (D:ℝ)
  w : Fin k → V
  A : Finset (Fin k)
  S : Finset (Fin k)
  R : Finset E
  J : Finset E
  M : Finset E
  mass : ℤ
  cross : ℤ
  energy : ℤ
  scans : ℤ
  hb : 1 ≤ b
  hh : 0 ≤ H
  hd : 0 < δ
  small : δ ≤ 1
  pos : 0 < D
  scale : 8*(b:ℝ) ≤ δ*L
  room : k ≤ N
  inject : Function.Injective w
  disjoint : Disjoint A S
  good : letI := finite; Good (scheme G) N p δ b x
  budget : letI := finite; ∀ i ∈ A, δ*D < ((R ∩ inc G (w i)).card:ℝ)
  error : letI := finite; ∀ i ∈ S, δ*D < |∑ e, if touches G.u G.v (w i) e ∧
    ∀ j < i, ¬touches G.u G.v (w j) e then Coins.centered p (x e)/p else 0|
  erased : letI := finite; J ⊆ R ∪ rows G w (A ∪ S)
  left : letI := finite; M ⊆ rows G w univ
  trace : Trace b b H (2*(J.card:ℤ)) mass (2*(D:ℤ)*k) cross energy scans
  nonneg : 0 ≤ mass ∧ 0 ≤ cross ∧ cross ≤ 2*(D:ℤ)*k ∧ 0 ≤ energy

variable {L : ℕ} (t : Block L)
attribute [local instance] Block.finite

theorem rare : 16*(t.b:ℝ)*(t.D*(t.S.card:ℝ)) ≤ (t.D:ℝ)*t.k := by
  have h (i) (hi : i ∈ t.S) :
      t.δ*t.D < |Targets.discrepancy t.p ((scheme t.G).first t.k t.w) t.x i| := by
    rw [current]
    exact t.error i hi
  suffices ∀ (k : ℕ) (w : Fin k → t.V) (S : Finset (Fin k)), k ≤ t.N →
      (∀ i ∈ S, t.δ*t.D < |Targets.discrepancy t.p ((scheme t.G).first k w) t.x i|) →
      16*(t.b:ℝ)*(t.D*(S.card:ℝ)) ≤ (t.D:ℝ)*k from this t.k t.w t.S t.room h
  intro k w S r q
  cases k with
  | zero =>
    have z := card_le_univ S
    rw [Fintype.card_fin] at z
    simp [Nat.eq_zero_of_le_zero z]
  | succ j =>
    exact Departures.rare t.good (by omega) t.hd (by exact_mod_cast t.pos) w _ q

theorem erasedCount : t.J.card ≤ t.R.card+t.D*(t.A.card+t.S.card) :=
  actual t.G t.w t.A t.S t.R t.J t.erased

def account (moved : ℕ) (lim : moved ≤ t.D*t.k) : Flat.Life L where
  D := t.R.card
  moved := moved
  x := t.D*(t.A.card:ℝ)
  y := t.D*(t.S.card:ℝ)
  r := t.D*(t.k:ℝ)
  b := t.b
  δ := t.δ
  hb := by exact_mod_cast t.hb
  hd := t.hd
  small := t.small
  nonneg := by positivity
  budget := forced t.G t.w t.inject t.A t.R t.budget
  rare := rare t
  mass := by
    have h := BlockBill.mass t.trace (by have := t.hb; omega) le_rfl t.nonneg.1
      t.nonneg.2.1 (erasedCount t)
    push_cast at h
    linarith
  out := by exact_mod_cast lim
  scale := t.scale

def life := account t t.M.card (moved t.G t.w t.M t.left)

theorem rowsBill : t.D*t.k ≤ L*t.R.card :=
  Flat.release (account t (t.D*t.k) le_rfl)

theorem prune : t.J.card ≤ (1+L)*t.R.card := by
  have h : t.A.card+t.S.card ≤ t.k := by
    rw [← card_union_of_disjoint t.disjoint]
    simpa using card_le_univ (t.A ∪ t.S)
  rw [add_mul,one_mul]
  exact (erasedCount t).trans (Nat.add_le_add_left
    ((Nat.mul_le_mul_left _ h).trans (rowsBill t)) _)

theorem scansBill :
    t.scans ≤ 32*t.b*t.H*((1+2*t.b)*2*((1+L:ℤ)*t.R.card)) := by
  have b := t.hb
  have h := t.hh
  have z := HeightTrace.price t.trace (by omega) le_rfl t.hh t.nonneg.1
    t.nonneg.2.2.2 t.nonneg.2.1 t.nonneg.2.2.1
  refine z.2.trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
  have e : (t.J.card:ℤ) ≤ (1+L:ℤ)*t.R.card := by exact_mod_cast prune t
  linarith only [mul_le_mul_of_nonneg_left e (by positivity : 0 ≤ (1+2*t.b)*2)]

end
end Route1.BlockLog
