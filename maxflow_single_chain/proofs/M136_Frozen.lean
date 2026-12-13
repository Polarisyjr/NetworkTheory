import Mathlib.Tactic

namespace Route1.Frozen
open Finset

-- Per-set additive cut errors give a bound between disjoint sets.
theorem between {a b c z x y : ℝ}
    (ha : |a| ≤ x) (hb : |b| ≤ y) (hc : |c| ≤ x+y)
    (split : 2*z = a+b-c) : |z| ≤ x+y := by
  have h := abs_sub (a+b) c
  rw [← split, abs_mul, abs_of_pos (by norm_num : (0:ℝ)<2)] at h
  linarith [abs_add_le a b]

theorem unsigned (B : Finset ℕ) (f : ℕ → ℝ) {x y : ℝ}
    (all : ∀ C ⊆ B, |∑ i ∈ C, f i| ≤ x+y) :
    ∑ i ∈ B, |f i| ≤ 2*(x+y) := by
  let P := B.filter (fun i => 0 ≤ f i)
  have hp := (abs_le.mp (all P (filter_subset _ _))).2
  have hn := (abs_le.mp (all (B \ P) sdiff_subset)).1
  have a : ∑ i ∈ P, |f i| = ∑ i ∈ P, f i := by
    apply sum_congr rfl
    intro i hi
    exact abs_of_nonneg (mem_filter.mp hi).2
  have b : ∑ i ∈ B \ P, |f i| = -(∑ i ∈ B \ P, f i) := by
    rw [← sum_neg_distrib]
    apply sum_congr rfl
    intro i hi
    have h := mem_sdiff.mp hi
    exact abs_of_neg (lt_of_not_ge (fun hh => h.2 (mem_filter.mpr ⟨h.1,hh⟩)))
  rw [← sum_sdiff (show P ⊆ B from filter_subset _ _), a, b]
  linarith

def lower (e : ℕ → ℕ → ℝ) (S : Finset ℕ) :=
  ∑ i ∈ S, |∑ j ∈ S.filter (· < i), e i j|

theorem join (e : ℕ → ℕ → ℝ) (A B : Finset ℕ)
    (sep : ∀ i ∈ A, ∀ j ∈ B, i < j) :
    lower e (A ∪ B) ≤ lower e A + lower e B + ∑ i ∈ B, |∑ j ∈ A, e i j| := by
  have hd : Disjoint A B := disjoint_left.mpr (fun {i} u v => (lt_irrefl i) (sep i u i v))
  unfold lower
  rw [sum_union hd, add_assoc, ← sum_add_distrib]
  apply add_le_add
  · apply sum_le_sum
    intro i hi
    have h : (A ∪ B).filter (· < i) = A.filter (· < i) := by
      ext j
      simp only [mem_filter, mem_union]
      exact ⟨fun ⟨h1,h2⟩ => ⟨h1.resolve_right (fun h3 => (not_lt_of_ge
        (sep i hi j h3).le) h2),h2⟩, fun ⟨h1,h2⟩ => ⟨Or.inl h1,h2⟩⟩
    rw [h]
  · apply sum_le_sum
    intro i hi
    have h : (A ∪ B).filter (· < i) = A ∪ B.filter (· < i) := by
      rw [filter_union, filter_true_of_mem (fun j hj => sep j hj i hi)]
    rw [h, sum_union (hd.mono_right (filter_subset _ _)), add_comm |∑ j ∈ B.filter (· < i), e i j|]
    exact abs_add_le _ _

-- Covers the withdrawal order chosen after seeing the entire static sample.
theorem ordered (e : ℕ → ℕ → ℝ) {z : ℝ} (hz : 0 ≤ z)
    (rect : ∀ A B : Finset ℕ, (∀ i ∈ A, ∀ j ∈ B, i < j) →
        |∑ i ∈ B, ∑ j ∈ A, e i j| ≤ z*A.card + z*B.card)
    (h l : ℕ) (S : Finset ℕ) (dom : ∀ i ∈ S, l ≤ i ∧ i < l + 2^h) :
    lower e S ≤ 2*h*z*S.card := by
  induction h generalizing l S with
  | zero =>
    have H : ∀ i ∈ S, S.filter (· < i) = ∅ := by
      intro i hi
      apply filter_eq_empty_iff.mpr
      intro j hj
      have a := dom i hi
      have b := dom j hj
      simp only [pow_zero] at a b
      omega
    unfold lower
    rw [sum_eq_zero (fun i hi => by rw [H i hi]; simp)]
    simp
  | succ h ih =>
    let A := S.filter (· < l + 2^h)
    let B := S.filter (fun i => ¬i < l + 2^h)
    have eq : A ∪ B = S := filter_union_filter_neg_eq _ _
    have sep : ∀ i ∈ A, ∀ j ∈ B, i < j := by
      intro i hi j hj
      exact lt_of_lt_of_le (mem_filter.mp hi).2 (le_of_not_gt (mem_filter.mp hj).2)
    have hd : Disjoint A B := disjoint_left.mpr
      (fun {i} u v => (lt_irrefl i) (sep i u i v))
    have ha := ih l A (fun i hi => ⟨(dom i (mem_filter.mp hi).1).1, (mem_filter.mp hi).2⟩)
    have hb := ih (l+2^h) B (by
      intro i hi
      have a := dom i (mem_filter.mp hi).1
      rw [pow_succ] at a
      exact ⟨le_of_not_gt (mem_filter.mp hi).2, by omega⟩)
    have hc := unsigned B (fun i => ∑ j ∈ A, e i j) (x := z*A.card) (y := z*B.card)
      (fun C sub => (rect A C (fun i hi j hj => sep i hi j (sub hj))).trans
        (add_le_add le_rfl (mul_le_mul_of_nonneg_left (by exact_mod_cast card_le_card sub) hz)))
    rw [← eq, card_union_of_disjoint hd]
    push_cast
    linarith [join e A B sep]

-- After draining a vertex, the original singleton expansion forces retirement.
theorem isolated {b φ D a q : ℝ} (hb : 0 ≤ b) (hd : 0 < D)
    (old : φ*(2*D) ≤ a) (choice : 4 ≤ b*φ)
    (value : q = b*a) (stable : q ≤ 2*D) : False := by
  nlinarith [mul_le_mul_of_nonneg_left old hb, mul_le_mul_of_nonneg_right choice hd.le]

theorem rare {x δ y z r : ℝ} (hd : 0 < δ) (hz : 0 ≤ z)
    (bound : δ*y ≤ x) (budget : z*x ≤ δ*r) :
    z*y ≤ r := by
  apply le_of_mul_le_mul_left _ hd
  nlinarith [mul_le_mul_of_nonneg_left bound hz]

-- x, y, r count threshold, discrepancy and all retirements in units of Delta.
theorem absorb {x y r D b δ : ℝ} (hb : 1 ≤ b) (hd : 0 ≤ D)
    (hδ : 0 < δ) (small : δ ≤ 1) (hy : 0 ≤ y)
    (drop : δ*x ≤ 2*D) (rare : 16*b*y ≤ r)
    (mass : 6*r ≤ 8*b*D+8*b*(x+y)) :
    δ*r ≤ 8*b*D := by
  have h : 5*r ≤ 8*b*D+8*b*x := by linarith [mul_nonneg (by linarith : 0 ≤ b) hy]
  have hh := mul_le_mul_of_nonneg_left h hδ.le
  have hh' := mul_le_mul_of_nonneg_left drop (by linarith : 0 ≤ b)
  nlinarith [mul_le_mul_of_nonneg_right small (mul_nonneg (by linarith : 0 ≤ b) hd)]

theorem cut {H G v r δ ε : ℝ}
    (degree : |H-v| ≤ 3*δ*r) (lost : 0 ≤ v-G ∧ v-G ≤ δ*r)
    (scale : 4*δ*r ≤ ε*G) : (1-ε)*G ≤ H ∧ H ≤ (1+ε)*G := by
  obtain ⟨a,b⟩ := abs_le.mp degree
  constructor <;> linarith [lost.1, lost.2]

end Route1.Frozen
