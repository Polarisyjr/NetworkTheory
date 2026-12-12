import M221_PartitionRow

namespace Route1.RootScale
open Classical Finset Star Routes Predecessors ParentCuts
noncomputable section
variable {V : Type} {p n b : ℕ}
variable (G : Input V p) (N : Node V)

-- A local certificate for the first Dijkstra run. pred requires a
-- real tight edge and an earlier vertex, not a radius bound.
structure Order (n : ℕ) where
  index : V → ℕ
  size : ∀ v ∈ N.U, index v ≤ n
  label : Labels G N
  pred : ∀ v ∈ N.U, v ≠ N.o → ∃ u ∈ N.U, index u < index v ∧
    ∃ e, joins (G.a e) (G.b e) u v ∧ N.dist v = N.dist u + length G.c G.w e

theorem radius (O : Order G N n) (M : ℝ) (hm : 0 ≤ M)
    (bound : ∀ e, length G.c G.w e ≤ M) : N.R ≤ n*M := by
  obtain ⟨v,hv,eq⟩ := O.label.far
  rw [← eq]
  suffices ∀ j : ℕ, ∀ x ∈ N.U, O.index x ≤ j → N.dist x ≤ j*M from
    this n v hv (O.size v hv)
  intro j
  induction j using Nat.strong_induction_on with
  | h j ih =>
    intro x hx le
    by_cases e : x = N.o
    · rw [e,O.label.zero]; positivity
    obtain ⟨y,hy,lt,f,_,h⟩ := O.pred x hx e
    have a := ih _ (lt.trans_le le) y hy le_rfl
    have size : (O.index y:ℝ)+1 ≤ j := by exact_mod_cast (show O.index y+1 ≤ j by omega)
    linarith [mul_le_mul_of_nonneg_right size hm,bound f]

theorem contract (b : ℕ) : (3/4:ℝ)^(4*b)*2^b ≤ 1 := by
  rw [pow_mul,← mul_pow]
  exact pow_le_one₀ (by positivity) (by norm_num)

theorem room (O : Order G N n) (lo hi : ℝ)
    (l : 0 < lo) (h : 0 < hi) (range : ∀ e, lo ≤ G.c e ∧ G.c e ≤ hi)
    (w : 0 < ∑ e, G.w e) (bits : (n:ℝ)*(p+1)*hi < 2^b*lo) (e : Fin p) :
    (3/4:ℝ)^(4*b)*N.R < length G.c G.w e := by
  let W := ∑ e, G.w e
  have wp : 0 < W := w
  have upper (f) : length G.c G.w f ≤ ((p:ℝ)+1)*W/lo := by
    have x : G.w f ≤ W := single_le_sum (fun i _ => G.hw i) (mem_univ f)
    refine le_trans ?_ (div_le_div_of_nonneg_left (by positivity) l (range f).1)
    unfold length
    apply div_le_div_of_nonneg_right _ (G.pos f).le
    change (p:ℝ)*G.w f+W ≤ _
    linarith [mul_le_mul_of_nonneg_left x (Nat.cast_nonneg (α := ℝ) p)]
  have lower : W/hi ≤ length G.c G.w e := by
    unfold length
    exact (div_le_div_of_nonneg_left wp.le (G.pos e) (range e).2).trans
      (div_le_div_of_nonneg_right (le_add_of_nonneg_left
        (mul_nonneg (by positivity) (G.hw e))) (G.pos e).le)
  apply lt_of_lt_of_le _ lower
  have rad := radius G N O _ (by positivity : 0 ≤ ((p:ℝ)+1)*W/lo) upper
  have lim : N.R < 2^b*(W/hi) := by
    apply lt_of_le_of_lt rad
    rw [← mul_div_assoc,← mul_div_assoc,div_lt_div_iff₀ l h]
    linarith [mul_lt_mul_of_pos_right bits wp]
  have small := mul_lt_mul_of_pos_left lim (show 0 < (3/4:ℝ)^(4*b) by positivity)
  rw [← mul_assoc] at small
  exact small.trans_le (mul_le_of_le_one_left (by positivity) (contract b))

end
end Route1.RootScale
