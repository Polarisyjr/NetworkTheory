import Mathlib.Tactic

namespace Route1.Deficit

/-- A connector that was clipped to capacity has a one-sided residual.
The absolute errors at the super-terminal pay the individual deficits. -/
theorem connector_sum {ι : Type*} [Fintype ι] (cap x : ι → ℝ)
    (h : ∀ i, x i ≤ cap i) :
    ∑ i, |cap i - x i| = |(∑ i, cap i) - ∑ i, x i| := by
  simp_rw [abs_of_nonneg (sub_nonneg.mpr (h _))]
  rw [Finset.sum_sub_distrib, abs_of_nonneg (sub_nonneg.mpr (Finset.sum_le_sum
    (s := Finset.univ) (fun i _ => h i)))]

/-- Rounding a scaled-up capacity down, and clipping a candidate down to
an integer, costs at most one extra unit beyond its original box error. -/
theorem clip_loss (x a u : ℝ) (ha : 0 ≤ a)
    (hfloor : min x u ≤ a + 1) (hceil : a ≤ max x 0) :
    |x - a| ≤ max (-x) 0 + max (x - u) 0 + 1 := by
  rcases le_total x 0 with h | h
  · rw [max_eq_right h] at hceil
    rw [abs_of_nonpos (by linarith : x - a ≤ 0)]
    linarith [le_max_left (-x) 0, le_max_right (x - u) 0]
  · rw [max_eq_left h] at hceil
    rw [abs_of_nonneg (by linarith : 0 ≤ x - a)]
    rcases le_total x u with h' | h'
    · rw [min_eq_left h'] at hfloor
      linarith [le_max_right (-x) 0, le_max_right (x - u) 0]
    · rw [min_eq_right h'] at hfloor
      linarith [le_max_right (-x) 0, le_max_left (x - u) 0]

/-- Half the total absolute divergence is 1-Lipschitz in edge L1. -/
theorem arc_lipschitz {V E : Type*} [Fintype V] [Fintype E]
    [DecidableEq V] (tail head : E → V) (x : E → ℝ) :
    (∑ v, |∑ e, ((if tail e = v then x e else 0) -
                      (if head e = v then x e else 0))|) ≤ 2 * ∑ e, |x e| := by
  calc
    _ ≤ ∑ v, ∑ e, (|(if tail e = v then x e else 0)| +
                     |(if head e = v then x e else 0)|) := by
      apply Finset.sum_le_sum
      intro v _
      exact (Finset.abs_sum_le_sum_abs _ _).trans
        (Finset.sum_le_sum fun e _ => abs_sub _ _)
    _ = _ := by
      rw [Finset.sum_comm, Finset.mul_sum]
      refine Finset.sum_congr rfl fun e _ => ?_
      simp [Finset.sum_add_distrib, apply_ite abs, two_mul]

/-- The two orientations of every odd Euler tour bracket the old
numerator. At a hub edge they do not straddle zero strictly. -/
theorem odd_abs (z : ℤ) (hz : z % 2 = 1) :
    |z - 1| + |z + 1| = 2 * |z| := by
  rcases le_or_gt z 0 with h | h
  · rw [abs_of_nonpos (by omega : z - 1 ≤ 0), abs_of_nonpos (by omega : z + 1 ≤ 0),
      abs_of_nonpos h]
    omega
  · rw [abs_of_nonneg (by omega : 0 ≤ z - 1), abs_of_nonneg (by omega : 0 ≤ z + 1),
      abs_of_nonneg (by omega : 0 ≤ z)]
    omega

theorem choose_orientation {ι : Type*} [Fintype ι] (a b z : ι → ℤ)
    (h : ∀ i, |a i| + |b i| = 2 * |z i|) :
    min (∑ i, |a i|) (∑ i, |b i|) ≤ ∑ i, |z i| := by
  have he : (∑ i, |a i|) + (∑ i, |b i|) = 2 * ∑ i, |z i| := by
    rw [← Finset.sum_add_distrib, Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => h i
  omega

/-- Once the graph inequalities and the rounding bound hold, the
contraction depends only on the promised improvement factor. -/
theorem deficit_step (B K M ρ P next : ℝ) (hB : 0 ≤ B)
    (hK : 0 < K) (hr : 1 ≤ ρ) (hsize : 4 * ρ * M ≤ K)
    (hscore : P ≤ K - K / ρ)
    (hbound : next ≤ B / (2 * K) * (K + P + M)) :
    next ≤ (1 - 3 / (8 * ρ)) * B := by
  have hp : 0 < ρ := by linarith
  have hm : M ≤ K / (4 * ρ) := by
    rw [le_div_iff₀ (by positivity : 0 < 4 * ρ)]
    nlinarith
  calc
    next ≤ B / (2 * K) * (K + (K - K / ρ) + K / (4 * ρ)) :=
      hbound.trans (mul_le_mul_of_nonneg_left (by linarith) (by positivity))
    _ = (1 - 3 / (8 * ρ)) * B := by field_simp; ring

/-- A common interior cut cannot support both orientations of the demand. -/
theorem opposite_cut (x K error₁ error₂ : ℝ)
    (hf : K - x ≤ error₁) (hb : K + x ≤ error₂) :
    K ≤ max error₁ error₂ := by
  linarith [le_max_left error₁ error₂, le_max_right error₁ error₂]

end Route1.Deficit
