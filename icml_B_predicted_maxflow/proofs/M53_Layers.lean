import Mathlib.Tactic

namespace Route1.Layers

def cut (a b j : ℤ) : ℝ :=
  if a ≤ j ∧ j < b then 1 else if b ≤ j ∧ j < a then -1 else 0

def adjacent (a b j : ℤ) : ℝ :=
  if a = j ∧ b = j+1 then 1 else if b = j ∧ a = j+1 then -1 else 0

def fee (a b j : ℤ) (w : ℝ) := if b = j ∧ a = j+1 then w else 0

/-- Labels are clipped distances. The implications use a free forward
copy and unit lengths on the paid forward and both reverse copies. -/
theorem layer_arc (g f h u w : ℝ) (a b j : ℤ)
    (hg : 0 ≤ g) (hu : g ≤ u) (hf : f ≤ h+w)
    (free : a < b → h ≤ f) (full : a+1 < b → f = u)
    (back : b+1 < a → f = 0) :
    (g-f)*cut a b j ≤ (g-h)*adjacent a b j + fee a b j w := by
  unfold cut adjacent fee
  split_ifs <;> first
    | omega
    | linarith
    | linarith [free (by omega)]
    | linarith [full (by omega)]
    | linarith [back (by omega)]

/-- Charge only the paid mass of a single backward adjacent layer. -/
theorem sum_layer {E : Type*} [Fintype E] (g f h w : E → ℝ) (a b : E → ℤ)
    (j : ℤ) (K F : ℝ) (hf : 2*F ≤ K)
    (balance : ∑ e, (g e-f e)*cut (a e) (b e) j = 2*K-F)
    (cost : ∑ e, fee (a e) (b e) j (w e) ≤ K)
    (arc : ∀ e, (g e-f e)*cut (a e) (b e) j ≤
      (g e-h e)*adjacent (a e) (b e) j + fee (a e) (b e) j (w e)) :
    K/2 ≤ ∑ e, (g e-h e)*adjacent (a e) (b e) j := by
  have hs := Finset.sum_le_sum (s := Finset.univ) (fun e _ => arc e)
  rw [Finset.sum_add_distrib, balance] at hs
  linarith

theorem unique_fee (a b : ℤ) (s : Finset ℤ) (w : ℝ) (hw : 0 ≤ w) :
    ∑ j ∈ s, fee a b j w ≤ w := by
  by_cases ha : a = b+1
  · unfold fee
    have he : ∀ j : ℤ, (b = j ∧ a = j+1) ↔ b = j := fun j => by omega
    simp only [he, Finset.sum_ite_eq]
    split <;> linarith
  · have hh : ∀ j : ℤ, fee a b j w = 0 := by
      intro j
      simp [fee, show ¬(b = j ∧ a = j+1) by omega]
    simpa only [hh, Finset.sum_const_zero] using hw

theorem many_layers (s : Finset ℤ) (W : ℤ → ℝ) (K : ℝ) (hk : 0 < K)
    (hn : ∀ j, 0 ≤ W j)
    (hb : 2 * ∑ j ∈ s, W j ≤ (s.card : ℝ)*K) :
    s.card ≤ 2*(s.filter (fun j => W j ≤ K)).card := by
  have hh : (∑ j ∈ s, if W j ≤ K then (0 : ℝ) else K) ≤ ∑ j ∈ s, W j := by
    apply Finset.sum_le_sum
    intro j _
    split
    · exact hn j
    · linarith
  have he : (∑ j ∈ s, if W j ≤ K then (0 : ℝ) else K) =
      (s.card : ℝ)*K - ((s.filter (fun j => W j ≤ K)).card : ℝ)*K := by
    calc
      _ = ∑ j ∈ s, (K - if W j ≤ K then K else 0) := by
        apply Finset.sum_congr rfl
        intro j _
        split <;> ring
      _ = _ := by rw [Finset.sum_sub_distrib, ← Finset.sum_filter]; simp
  rw [he] at hh
  have hc : (s.card : ℝ) ≤ 2*((s.filter (fun j => W j ≤ K)).card : ℝ) := by
    apply le_of_mul_le_mul_right _ hk
    linarith
  exact_mod_cast hc

theorem parity_disjoint (i j v : ℤ) (h : i ≠ j) (hp : i%2 = j%2)
    (hi : i ≤ v ∧ v ≤ i+1) : ¬(j ≤ v ∧ v ≤ j+1) := by omega

end Route1.Layers
