import Mathlib.Tactic

namespace Route1.Cohorts

-- Split tree on a fixed set of padded vertices. Only paid cuts release
-- edges. Arbitrary refinements (e.g. dynamic trims) do not reset the budget.
inductive Tree (d : ℝ) : ℕ → ℕ → ℝ → Prop
  | leaf (h n) : Tree d h n 0
  | free {h a b x y} (l : Tree d h a x) (r : Tree d h b y) :
      Tree d h (a+b) (x+y)
  | split {h a b x y w} (l : Tree d h a x) (r : Tree d (h+1) b y)
      (cut : w ≤ d*a) : Tree d (h+1) (a+b) (x+y+w)

theorem crossings {d w : ℝ} (pos : 0 ≤ d) {h n : ℕ} (t : Tree d h n w) :
    w ≤ d*h*n := by
  induction t with
  | leaf => positivity
  | free _ _ ih ik =>
    push_cast
    linarith
  | split _ _ cut ih ik =>
    push_cast at *
    linarith

-- G counts insertions entering dense groups. X and Y are the two types
-- of returns to the exact buffer. U includes the initial input.
theorem returned {G U X Y L : ℝ} (pos : 1 ≤ L)
    (u : 0 ≤ U)
    (budget : G ≤ U+X+Y) (split : 16*L*X ≤ G) (trim : 16*L*Y ≤ U) :
    G ≤ 2*U ∧ 16*L*(X+Y) ≤ 3*U := by
  have h := mul_le_mul_of_nonneg_left budget (show 0 ≤ L by linarith)
  have bound : G ≤ 2*U := by
    by_contra! q
    linarith [mul_nonneg (sub_nonneg.mpr pos) (sub_nonneg.mpr (show U ≤ G by linarith))]
  exact ⟨bound, by linarith⟩

-- Z is the total number of rows in initial and subsequent draws.
theorem redraws {G U D P Z I F R B δ b : ℝ}
    (p0 : 0 ≤ P) (vol : P ≤ 3*b*U) (g : G ≤ 2*U) (ext : D ≤ U)
    (init : 2*B*I ≤ 6*G+P) (flush : δ*B*F ≤ D+P) (retire : 2*B*R ≤ P)
    (nonneg : 0 ≤ B*(I+2*R)) (small : δ ≤ 1)
    (draw : Z ≤ I+2*(F+R)) (pos : 0 ≤ δ*B) :
    δ*B*Z ≤ (8+12*b)*U := by
  linarith [mul_le_mul_of_nonneg_left draw pos, mul_le_mul_of_nonneg_right small nonneg]

theorem samples {A L δ B Z H U b : ℝ} (a : 0 ≤ A) (pos : 0 < δ*B)
    (l : 0 ≤ L) (u : 0 ≤ U)
    (scale : 64*A*L*(8+12*b) ≤ δ*B)
    (paid : δ*B*Z ≤ (8+12*b)*U) (size : H ≤ 2*A*Z) :
    32*L*H ≤ U := by
  apply le_of_mul_le_mul_left _ pos
  have bound := mul_le_mul_of_nonneg_left paid (show 0 ≤ 64*A*L by positivity)
  have limit := mul_le_mul_of_nonneg_right scale u
  have aux := mul_le_mul_of_nonneg_left size (show 0 ≤ 32*L*(δ*B) from
    mul_nonneg (by positivity) pos.le)
  linarith

theorem extra {U L R H : ℝ} (u : 0 ≤ U)
    (released : 16*L*R ≤ 3*U) (drawn : 32*L*H ≤ U) :
    4*L*(R+H) ≤ U := by linarith

-- A new epoch's initial table is charged at its installed size.
theorem epochs {insert moves resets capacity output L n : ℝ}
    (r : 0 ≤ resets)
    (space : 4*L*capacity ≤ n) (full : n*resets ≤ insert+moves)
    (cost : 4*L*(output-insert-moves) ≤ insert+moves+n*(resets+1)+4*L*capacity*resets) :
    4*L*(output-insert-moves) ≤ n+3*(insert+moves) := by
  linarith [mul_le_mul_of_nonneg_right space r]

end Route1.Cohorts
