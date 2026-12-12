import M176_HeightCut

namespace Route1.Expansion
open HeightCut Finset

-- Keep the original real conductance when the reciprocal rounds up.
theorem same {b φ d a w : ℝ} (pos : 0 < b) (enough : 4 ≤ b*φ)
    (vol : 0 ≤ d) (base : φ*d ≤ w+a) (stable : b*a ≤ d+b*w) :
    3*φ*d/8 ≤ w := by
  apply le_of_mul_le_mul_left _ pos
  linarith [mul_le_mul_of_nonneg_left base pos.le,mul_le_mul_of_nonneg_right enough vol]

theorem live {V E : Type} [Fintype E]
    (G : Graph V E) (h : V → ℤ) (S : Finset V) (b : ℤ) (φ : ℝ) (pos : 0 < b)
    (enough : 4 ≤ (b:ℝ)*φ)
    (vol : 0 ≤ ∑ i ∈ S, G.d i)
    (base : φ*((∑ i ∈ S, G.d i):ℤ) ≤ ((∑ e, width G S e)+(∑ i ∈ S, G.lost i):ℤ))
    (quiet : ∀ i ∈ S, q G h b b i ≤ 16*G.d i) :
    3*φ*((∑ i ∈ S, G.d i):ℤ)/8 ≤ ((∑ e, width G S e):ℤ) := by
  have a := sum_le_sum quiet
  rw [cancel,← mul_sum] at a
  have d := sum_le_sum (s := univ) (fun e _ => upper G h b pos.le S e)
  rw [← mul_sum] at d
  have z : b*(∑ i ∈ S, G.lost i) ≤ (∑ i ∈ S, G.d i)+b*(∑ e, width G S e) := by
    linarith
  rw [Int.cast_add] at base
  apply same (b := (b:ℝ)) (a := ((∑ i ∈ S, G.lost i):ℤ)) (by positivity) enough
  · exact_mod_cast vol
  · simpa using base
  · exact_mod_cast z

end Route1.Expansion
