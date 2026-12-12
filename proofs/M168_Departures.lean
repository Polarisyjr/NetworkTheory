import M167_Orders
import M152_Flat

namespace Route1.Departures

open Finset Classical Targets Orders Coins
noncomputable section

variable {V E : Type} [Fintype E] {D δ p b : ℝ} {N r : ℕ}

def touches (u v : E → V) (x : V) (e : E) := u e = x ∨ v e = x

structure Graph (V E : Type) [Fintype E] (D : ℝ) where
  u : E → V
  v : E → V
  degree : ∀ x, (∑ e, if touches u v x e then (1:ℝ) else 0) ≤ D

variable (G : Graph V E D)

def visits (w : Fin r → V) (e : E) :=
  univ.filter (fun i => touches G.u G.v (w i) e)

def first (w : Fin r → V) (e : E) :=
  if h : (visits G w e).Nonempty then some ((visits G w e).min' h) else none

theorem active (w : Fin r → V) (i : Fin r) (e : E) :
    first G w e = some i ↔
      touches G.u G.v (w i) e ∧ ∀ j < i, ¬touches G.u G.v (w j) e := by
  have mem (j) : j ∈ visits G w e ↔ touches G.u G.v (w j) e := by simp [visits]
  unfold first
  split
  · rename_i h
    rw [Option.some.injEq]
    constructor
    · rintro rfl
      exact ⟨(mem _).mp (min'_mem _ h),fun j hj hit =>
        (not_le_of_gt hj) (min'_le _ _ ((mem _).mpr hit))⟩
    rintro ⟨a,old⟩
    exact le_antisymm (min'_le _ _ ((mem _).mpr a))
      (le_of_not_gt fun lt => old _ lt ((mem _).mp (min'_mem _ h)))
  rename_i h
  exact iff_of_false (by simp) (fun z => h ⟨i,(mem i).mpr z.1⟩)

def scheme : Scheme V E D where
  first := fun _ => first G
  degree := by
    intro n w i
    apply le_trans _ (G.degree (w i))
    apply sum_le_sum
    intro e _
    by_cases eq : first G w e = some i
    · simp [eq,((active G w i e).mp eq).1]
    rw [if_neg eq]
    split <;> norm_num

-- The error uses the initial graph and the live endpoint set. In
-- particular, deleting an edge externally does not change its error.
theorem current (w : Fin r → V) (x : E → Bool) (p : ℝ) (i : Fin r) :
    discrepancy p ((scheme G).first r w) x i =
    ∑ e, if touches G.u G.v (w i) e ∧ ∀ j < i, ¬touches G.u G.v (w j) e
      then centered p (x e)/p else 0 := by
  unfold discrepancy row
  rw [sum_div]
  apply sum_congr rfl
  intro e _
  simp only [scheme]
  by_cases h : first G w e = some i
  · simp only [if_pos h,if_pos ((active G w i e).mp h)]
  simp [h,mt (active G w i e).mpr h]

variable {A : Scheme V E D} {x : E → Bool}

-- S is chosen arbitrarily *after* the draw.
theorem selected (good : Good A N p δ b x) (room : r < N)
    (w : Fin (r+1) → V) (S : Finset (Fin (r+1)))
    (manyHits : (↑(r+1:ℕ):ℝ) ≤ 16*b*S.card) :
    ∑ i ∈ S, |discrepancy p (A.first (r+1) w) x i| ≤ δ*D*S.card/2 := by
  let z := discrepancy p (A.first (r+1) w) x
  let s : Fin (r+1) → Fin 3 := fun i => if i ∈ S then if 0 ≤ z i then 1 else 2 else 0
  have count : ∑ i, (trit (s i))^2 = (S.card:ℝ) := by
    have val (i) : (trit (s i))^2 = if i ∈ S then 1 else 0 := by
      unfold s
      split_ifs <;> norm_num [trit]
    simp_rw [val]
    simp
  have cost (i) : trit (s i)*z i = if i ∈ S then |z i| else 0 := by
    unfold s
    split_ifs with a h
    · norm_num [trit,abs_of_nonneg h]
    · norm_num [trit,abs_of_neg (lt_of_not_ge h)]
    norm_num [trit]
  have u := test good room w s (by rwa [count])
  rw [count] at u
  change (∑ i, trit (s i)*z i) ≤ _ at u
  simpa only [cost,← sum_filter,filter_mem_eq_inter,univ_inter] using u

theorem rare (good : Good A N p δ b x) (room : r < N)
    (hd : 0 < δ) (positive : 0 < D)
    (w : Fin (r+1) → V) (S : Finset (Fin (r+1)))
    (trigger : ∀ i ∈ S, δ*D < |discrepancy p (A.first (r+1) w) x i|) :
    16*b*(D*S.card) ≤ D*(↑(r+1:ℕ):ℝ) := by
  by_cases h : S.Nonempty
  · have a := sum_lt_sum_of_nonempty h trigger
    rw [sum_const,nsmul_eq_mul] at a
    have count : 16*b*S.card ≤ (↑(r+1:ℕ):ℝ) := by
      by_contra! q
      have u := selected good room w S q.le
      linarith only [a,u,show 0 ≤ δ*D*S.card by positivity]
    linarith only [mul_le_mul_of_nonneg_left count positive.le]
  rw [not_nonempty_iff_eq_empty.mp h]
  simp
  positivity

def lifetime (good : Good A N p δ b x) (room : r < N)
    (hd : 0 < δ) (small : δ ≤ 1) (hb : 1 ≤ b) (positive : 0 < D)
    (w : Fin (r+1) → V) (S : Finset (Fin (r+1)))
    (trigger : ∀ i ∈ S, δ*D < |discrepancy p (A.first (r+1) w) x i|)
    (L removed moved : ℕ) (forced : ℝ)
    (budget : δ*forced ≤ 2*removed)
    (mass : 6*(D*(↑(r+1:ℕ):ℝ)) ≤ 8*b*removed + 8*b*(forced+D*S.card))
    (out : (moved:ℝ) ≤ D*(↑(r+1:ℕ):ℝ)) (scale : 8*b ≤ δ*L) : Flat.Life L where
  D := removed
  moved := moved
  x := forced
  y := D*S.card
  r := D*(↑(r+1:ℕ):ℝ)
  b := b
  δ := δ
  hb := hb
  hd := hd
  small := small
  nonneg := by positivity
  budget := budget
  rare := rare good room hd positive w S trigger
  mass := mass
  out := out
  scale := scale

end
end Route1.Departures
