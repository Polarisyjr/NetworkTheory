import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

open scoped BigOperators
open Real

namespace Route1.Snapshot

lemma abs_sum_mul_le_sqrt_mul_sqrt {m : ℕ} (a b : Fin m → ℝ) :
    ∑ e : Fin m, |a e| * |b e|
      ≤ √(∑ e : Fin m, (a e) ^ 2) * √(∑ e : Fin m, (b e) ^ 2) := by
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin m))
    (fun e => |a e|) (fun e => |b e|)
  have ha2 : ∑ e : Fin m, |a e| ^ 2 = ∑ e : Fin m, (a e) ^ 2 :=
    Finset.sum_congr rfl (fun e _ => sq_abs _)
  have hb2 : ∑ e : Fin m, |b e| ^ 2 = ∑ e : Fin m, (b e) ^ 2 :=
    Finset.sum_congr rfl (fun e _ => sq_abs _)
  rw [ha2, hb2] at hcs
  have hSa : 0 ≤ ∑ e : Fin m, (a e) ^ 2 := Finset.sum_nonneg (fun e _ => sq_nonneg _)
  have hSb : 0 ≤ ∑ e : Fin m, (b e) ^ 2 := Finset.sum_nonneg (fun e _ => sq_nonneg _)
  have hlhs_nonneg : 0 ≤ ∑ e : Fin m, |a e| * |b e| :=
    Finset.sum_nonneg (fun e _ => mul_nonneg (abs_nonneg _) (abs_nonneg _))
  have hrhs_sq : (√(∑ e : Fin m, (a e) ^ 2) * √(∑ e : Fin m, (b e) ^ 2)) ^ 2
      = (∑ e : Fin m, (a e) ^ 2) * (∑ e : Fin m, (b e) ^ 2) := by
    rw [mul_pow, sq_sqrt hSa, sq_sqrt hSb]
  have hrhs_nonneg : 0 ≤ √(∑ e : Fin m, (a e) ^ 2) * √(∑ e : Fin m, (b e) ^ 2) :=
    mul_nonneg (sqrt_nonneg _) (sqrt_nonneg _)
  nlinarith

lemma l2_triangle_ineq {m : ℕ} (a b : Fin m → ℝ) :
    √(∑ e : Fin m, (a e + b e) ^ 2)
      ≤ √(∑ e : Fin m, (a e) ^ 2) + √(∑ e : Fin m, (b e) ^ 2) := by
  have hSa : 0 ≤ ∑ e : Fin m, (a e) ^ 2 := Finset.sum_nonneg (fun e _ => sq_nonneg _)
  have hSb : 0 ≤ ∑ e : Fin m, (b e) ^ 2 := Finset.sum_nonneg (fun e _ => sq_nonneg _)
  have hSab : 0 ≤ ∑ e : Fin m, (a e + b e) ^ 2 := Finset.sum_nonneg (fun e _ => sq_nonneg _)
  have hcross : ∑ e : Fin m, a e * b e
      ≤ √(∑ e : Fin m, (a e) ^ 2) * √(∑ e : Fin m, (b e) ^ 2) := by
    calc ∑ e : Fin m, a e * b e
        ≤ ∑ e : Fin m, |a e * b e| := Finset.sum_le_sum (fun e _ => le_abs_self _)
      _ = ∑ e : Fin m, |a e| * |b e| := Finset.sum_congr rfl (fun e _ => abs_mul _ _)
      _ ≤ √(∑ e : Fin m, (a e) ^ 2) * √(∑ e : Fin m, (b e) ^ 2) :=
          abs_sum_mul_le_sqrt_mul_sqrt a b
  have hexp : ∑ e : Fin m, (a e + b e) ^ 2
      = (∑ e : Fin m, (a e) ^ 2) + 2 * (∑ e : Fin m, a e * b e) + (∑ e : Fin m, (b e) ^ 2) := by
    simp only [add_sq, Finset.sum_add_distrib, Finset.mul_sum]
    congr 1; congr 1
    apply Finset.sum_congr rfl; intro e _; ring
  have hsq : ∑ e : Fin m, (a e + b e) ^ 2
      ≤ (√(∑ e : Fin m, (a e) ^ 2) + √(∑ e : Fin m, (b e) ^ 2)) ^ 2 := by
    rw [add_sq, sq_sqrt hSa, sq_sqrt hSb, hexp]
    linarith
  have hrhs_nonneg : 0 ≤ √(∑ e : Fin m, (a e) ^ 2) + √(∑ e : Fin m, (b e) ^ 2) :=
    add_nonneg (sqrt_nonneg _) (sqrt_nonneg _)
  calc √(∑ e : Fin m, (a e + b e) ^ 2)
      ≤ √((√(∑ e : Fin m, (a e) ^ 2) + √(∑ e : Fin m, (b e) ^ 2)) ^ 2) := sqrt_le_sqrt hsq
    _ = √(∑ e : Fin m, (a e) ^ 2) + √(∑ e : Fin m, (b e) ^ 2) := sqrt_sq hrhs_nonneg

theorem l2_prob_tv_drift_bound {m : ℕ}
    (h_s h_t : Fin m → ℝ)
    (hs_pos : 0 < ∑ e : Fin m, (h_s e) ^ 2)
    (ht_pos : 0 < ∑ e : Fin m, (h_t e) ^ 2) :
    let ns := √(∑ e : Fin m, (h_s e) ^ 2)
    let p_s := fun e => (h_s e) ^ 2 / (∑ j : Fin m, (h_s j) ^ 2)
    let p_t := fun e => (h_t e) ^ 2 / (∑ j : Fin m, (h_t j) ^ 2)
    ∑ e : Fin m, |p_t e - p_s e|
      ≤ 4 * √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns := by
  intro ns p_s p_t
  set nt : ℝ := √(∑ e : Fin m, (h_t e) ^ 2)
  have hns_pos : 0 < ns := sqrt_pos.mpr hs_pos
  have hnt_pos : 0 < nt := sqrt_pos.mpr ht_pos
  set u : Fin m → ℝ := fun e => h_s e / ns
  set v : Fin m → ℝ := fun e => h_t e / nt
  have hu_norm : ∑ e : Fin m, (u e) ^ 2 = 1 := by
    have hsq : ns ^ 2 = ∑ e : Fin m, (h_s e) ^ 2 := sq_sqrt (le_of_lt hs_pos)
    calc ∑ e : Fin m, (h_s e / ns) ^ 2
        = ∑ e : Fin m, (h_s e) ^ 2 / ns ^ 2 := Finset.sum_congr rfl (fun e _ => div_pow _ _ _)
      _ = (∑ e : Fin m, (h_s e) ^ 2) / ns ^ 2 := (Finset.sum_div _ _ _).symm
      _ = 1 := by rw [hsq, div_self (ne_of_gt hs_pos)]
  have hv_norm : ∑ e : Fin m, (v e) ^ 2 = 1 := by
    have hsq : nt ^ 2 = ∑ e : Fin m, (h_t e) ^ 2 := sq_sqrt (le_of_lt ht_pos)
    calc ∑ e : Fin m, (h_t e / nt) ^ 2
        = ∑ e : Fin m, (h_t e) ^ 2 / nt ^ 2 := Finset.sum_congr rfl (fun e _ => div_pow _ _ _)
      _ = (∑ e : Fin m, (h_t e) ^ 2) / nt ^ 2 := (Finset.sum_div _ _ _).symm
      _ = 1 := by rw [hsq, div_self (ne_of_gt ht_pos)]

  have hstep1 : ∑ e : Fin m, |p_t e - p_s e| ≤ 2 * √(∑ e : Fin m, (v e - u e) ^ 2) := by
    have hrew : ∀ e : Fin m, |p_t e - p_s e| = |v e - u e| * |v e + u e| := by
      intro e
      have hps : p_s e = (u e) ^ 2 := by
        simp only [p_s, u, div_pow, ns, sq_sqrt (le_of_lt hs_pos)]
      have hpt : p_t e = (v e) ^ 2 := by
        simp only [p_t, v, div_pow, nt, sq_sqrt (le_of_lt ht_pos)]
      rw [hpt, hps, ← abs_mul]
      congr 1; ring
    have hvpu : √(∑ e : Fin m, (v e + u e) ^ 2) ≤ 2 := by
      have htri := l2_triangle_ineq v u
      rw [hv_norm, hu_norm, sqrt_one] at htri
      linarith
    calc ∑ e : Fin m, |p_t e - p_s e|
        = ∑ e : Fin m, |v e - u e| * |v e + u e| := Finset.sum_congr rfl (fun e _ => hrew e)
      _ ≤ √(∑ e : Fin m, (v e - u e) ^ 2) * √(∑ e : Fin m, (v e + u e) ^ 2) :=
          abs_sum_mul_le_sqrt_mul_sqrt (fun e => v e - u e) (fun e => v e + u e)
      _ ≤ √(∑ e : Fin m, (v e - u e) ^ 2) * 2 :=
          mul_le_mul_of_nonneg_left hvpu (sqrt_nonneg _)
      _ = 2 * √(∑ e : Fin m, (v e - u e) ^ 2) := mul_comm _ _

  have hstep2 : √(∑ e : Fin m, (v e - u e) ^ 2)
      ≤ 2 * √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns := by
    set d1 : Fin m → ℝ := fun e => (h_t e - h_s e) / ns
    set d2 : Fin m → ℝ := fun e => h_t e * (1 / nt - 1 / ns)
    have hdecomp : ∀ e : Fin m, v e - u e = d1 e + d2 e := by
      intro e
      simp only [u, v, d1, d2]
      field_simp [ne_of_gt hns_pos, ne_of_gt hnt_pos]
      ring
    have htri := l2_triangle_ineq d1 d2
    have heq_lhs : √(∑ e : Fin m, (v e - u e) ^ 2) = √(∑ e : Fin m, (d1 e + d2 e) ^ 2) := by
      congr 1; apply Finset.sum_congr rfl; intro e _; rw [hdecomp e]
    have hd1 : √(∑ e : Fin m, (d1 e) ^ 2) = √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns := by
      have h1 : ∑ e : Fin m, (d1 e) ^ 2 = (∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns ^ 2 := by
        calc ∑ e : Fin m, ((h_t e - h_s e) / ns) ^ 2
            = ∑ e : Fin m, (h_t e - h_s e) ^ 2 / ns ^ 2 :=
              Finset.sum_congr rfl (fun e _ => div_pow _ _ _)
          _ = (∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns ^ 2 := (Finset.sum_div _ _ _).symm
      rw [h1, sqrt_div (Finset.sum_nonneg (fun e _ => sq_nonneg _)), sqrt_sq (le_of_lt hns_pos)]
    have hd2 : √(∑ e : Fin m, (d2 e) ^ 2) = |ns - nt| / ns := by
      have h2 : ∑ e : Fin m, (d2 e) ^ 2 = (1 / nt - 1 / ns) ^ 2 * (∑ e : Fin m, (h_t e) ^ 2) := by
        calc ∑ e : Fin m, (h_t e * (1 / nt - 1 / ns)) ^ 2
            = ∑ e : Fin m, (1 / nt - 1 / ns) ^ 2 * (h_t e) ^ 2 := by
              apply Finset.sum_congr rfl; intro e _; ring
          _ = (1 / nt - 1 / ns) ^ 2 * (∑ e : Fin m, (h_t e) ^ 2) := (Finset.mul_sum _ _ _).symm
      rw [h2, sqrt_mul (sq_nonneg _), sqrt_sq_eq_abs]
      have hfactor : |1 / nt - 1 / ns| * nt = |ns - nt| / ns := by
        have hEq : 1 / nt - 1 / ns = (ns - nt) / (nt * ns) := by
          field_simp [ne_of_gt hns_pos, ne_of_gt hnt_pos]
        rw [hEq, abs_div, abs_of_pos (mul_pos hnt_pos hns_pos)]
        field_simp [ne_of_gt hns_pos, ne_of_gt hnt_pos]
        ring
      exact hfactor

    have hrev : |ns - nt| ≤ √(∑ e : Fin m, (h_t e - h_s e) ^ 2) := by
      have h1 : nt ≤ ns + √(∑ e : Fin m, (h_t e - h_s e) ^ 2) := by
        have htr := l2_triangle_ineq h_s (fun e => h_t e - h_s e)
        have hsum_eq : ∑ e : Fin m, (h_s e + (h_t e - h_s e)) ^ 2 = ∑ e : Fin m, (h_t e) ^ 2 :=
          Finset.sum_congr rfl (fun e _ => by ring)
        rw [hsum_eq] at htr
        exact htr
      have h2 : ns ≤ nt + √(∑ e : Fin m, (h_t e - h_s e) ^ 2) := by
        have htr := l2_triangle_ineq h_t (fun e => h_s e - h_t e)
        have hsum_eq1 : ∑ e : Fin m, (h_t e + (h_s e - h_t e)) ^ 2 = ∑ e : Fin m, (h_s e) ^ 2 :=
          Finset.sum_congr rfl (fun e _ => by ring)
        have hsum_eq2 : ∑ e : Fin m, (h_s e - h_t e) ^ 2 = ∑ e : Fin m, (h_t e - h_s e) ^ 2 :=
          Finset.sum_congr rfl (fun e _ => by ring)
        rw [hsum_eq1, hsum_eq2] at htr
        exact htr
      rw [abs_le]
      constructor <;> linarith
    have hd2_le : |ns - nt| / ns ≤ √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns :=
      div_le_div_of_nonneg_right hrev (le_of_lt hns_pos)
    rw [heq_lhs]
    calc √(∑ e : Fin m, (d1 e + d2 e) ^ 2)
        ≤ √(∑ e : Fin m, (d1 e) ^ 2) + √(∑ e : Fin m, (d2 e) ^ 2) := htri
      _ = √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns + |ns - nt| / ns := by rw [hd1, hd2]
      _ ≤ √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns + √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns :=
          add_le_add_left hd2_le _
      _ = 2 * √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns := by ring
  calc ∑ e : Fin m, |p_t e - p_s e|
      ≤ 2 * √(∑ e : Fin m, (v e - u e) ^ 2) := hstep1
    _ ≤ 2 * (2 * √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns) := by linarith
    _ = 4 * √(∑ e : Fin m, (h_t e - h_s e) ^ 2) / ns := by ring

theorem snapshot_mass_preservation {m : ℕ}
    (p_s p_t : Fin m → ℝ) (S : Finset (Fin m))
    (hs1 : ∑ e : Fin m, p_s e = 1)
    (ht1 : ∑ e : Fin m, p_t e = 1)
    (hl1 : ∑ e : Fin m, |p_t e - p_s e| ≤ 1 / 4)
    (hS : (1 / 2 : ℝ) ≤ ∑ e ∈ S, p_t e) :
    (3 / 8 : ℝ) ≤ ∑ e ∈ S, p_s e := by
  have hsplit_s : (∑ e ∈ S, p_s e) + (∑ e ∈ Sᶜ, p_s e) = 1 := by
    rw [Finset.sum_add_sum_compl, hs1]
  have hsplit_t : (∑ e ∈ S, p_t e) + (∑ e ∈ Sᶜ, p_t e) = 1 := by
    rw [Finset.sum_add_sum_compl, ht1]
  have hdiff_eq : (∑ e ∈ S, (p_t e - p_s e)) = -(∑ e ∈ Sᶜ, (p_t e - p_s e)) := by
    rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib]
    linarith
  have hle1 : ∑ e ∈ S, (p_t e - p_s e) ≤ ∑ e ∈ S, |p_t e - p_s e| :=
    Finset.sum_le_sum (fun e _ => le_abs_self _)
  have hle2 : -(∑ e ∈ Sᶜ, (p_t e - p_s e)) ≤ ∑ e ∈ Sᶜ, |p_t e - p_s e| := by
    calc -(∑ e ∈ Sᶜ, (p_t e - p_s e))
        = ∑ e ∈ Sᶜ, -(p_t e - p_s e) := (Finset.sum_neg_distrib).symm
      _ ≤ ∑ e ∈ Sᶜ, |p_t e - p_s e| := Finset.sum_le_sum (fun e _ => neg_le_abs _)
  have hsplit_abs :
      (∑ e ∈ S, |p_t e - p_s e|) + (∑ e ∈ Sᶜ, |p_t e - p_s e|)
        = ∑ e : Fin m, |p_t e - p_s e| :=
    Finset.sum_add_sum_compl S (fun e => |p_t e - p_s e|)
  have h2diff : 2 * (∑ e ∈ S, p_t e - ∑ e ∈ S, p_s e) ≤ ∑ e : Fin m, |p_t e - p_s e| := by
    have hle1' : ∑ e ∈ S, p_t e - ∑ e ∈ S, p_s e ≤ ∑ e ∈ S, |p_t e - p_s e| := by
      rw [← Finset.sum_sub_distrib]
      exact hle1
    have hle2' : ∑ e ∈ S, p_t e - ∑ e ∈ S, p_s e ≤ ∑ e ∈ Sᶜ, |p_t e - p_s e| := by
      rw [← Finset.sum_sub_distrib, hdiff_eq]
      exact hle2
    linarith
  linarith

theorem holder_l2_sq_le_linf_mul_l1 {m : ℕ}
    (x : Fin m → ℝ) (M : ℝ) (hM : ∀ e : Fin m, |x e| ≤ M) :
    ∑ e : Fin m, (x e) ^ 2 ≤ M * ∑ e : Fin m, |x e| := by
  calc ∑ e : Fin m, (x e) ^ 2
      = ∑ e : Fin m, |x e| * |x e| := Finset.sum_congr rfl (fun e _ => by rw [← sq, sq_abs])
    _ ≤ ∑ e : Fin m, M * |x e| := by
        apply Finset.sum_le_sum
        intro e _
        exact mul_le_mul_of_nonneg_right (hM e) (abs_nonneg _)
    _ = M * ∑ e : Fin m, |x e| := (Finset.mul_sum _ _ _).symm

theorem clamped_ipm_step_relative_gap_bound {m : ℕ} (hm : 0 < m)
    (c b Δ : Fin m → ℝ) (gap : ℝ) (hgap : 0 < gap)
    (hg : |∑ e : Fin m, ((20 * (m : ℝ) / gap) * c e + b e) * Δ e| ≤ 1)
    (hb : |∑ e : Fin m, b e * Δ e| ≤ 1) :
    |∑ e : Fin m, c e * Δ e| / gap ≤ 1 / (10 * (m : ℝ)) := by
  have hm_pos : (0 : ℝ) < (m : ℝ) := Nat.cast_pos.mpr hm
  have hsplit :
      ∑ e : Fin m, ((20 * (m : ℝ) / gap) * c e + b e) * Δ e
        = (20 * (m : ℝ) / gap) * (∑ e : Fin m, c e * Δ e) + ∑ e : Fin m, b e * Δ e := by
    simp only [add_mul, Finset.sum_add_distrib, Finset.mul_sum]
    congr 1; apply Finset.sum_congr rfl; intro e _; ring
  rw [hsplit] at hg
  have hcost_abs : |(20 * (m : ℝ) / gap) * (∑ e : Fin m, c e * Δ e)| ≤ 2 := by
    have h1 := abs_le.mp hg
    have h2 := abs_le.mp hb
    rw [abs_le]
    constructor <;> linarith
  have hfac_pos : 0 < 20 * (m : ℝ) / gap := by positivity
  rw [abs_mul, abs_of_pos hfac_pos] at hcost_abs
  have h10m : 0 < 10 * (m : ℝ) := by positivity
  rw [div_le_div_iff₀ hgap h10m]
  have hrew : (20 * (m : ℝ) / gap) * |∑ e : Fin m, c e * Δ e|
      = 20 * (m : ℝ) * |∑ e : Fin m, c e * Δ e| / gap := by ring
  rw [hrew, div_le_iff₀ hgap] at hcost_abs
  linarith

end Route1.Snapshot
