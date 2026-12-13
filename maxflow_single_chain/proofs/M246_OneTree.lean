import M245_TransportTie

namespace Route1.OneTree
open Classical Finset Accounts Experiment Execution Fibers Isolation
noncomputable section
variable {E : Type} [Fintype E] {r h : ℕ}

theorem integrate (pos : 0 < r) (f g : Seed E r → ℝ) {a z : ℝ}
    (row : ∀ x, a*(f x-g x) ≤ z) :
    a*(average f-average g) ≤ z := by
  haveI : Nonempty (Seed E r) := ⟨fun _ => ⟨0,pos⟩⟩
  have b := sum_le_sum (s := univ) fun i _ => row i
  rw [← mul_sum,sum_sub_distrib,sum_const,card_univ,nsmul_eq_mul,mul_comm _ z] at b
  unfold average
  rw [← sub_div,mul_div_assoc',div_le_iff₀ (by positivity)]
  exact b

theorem average_le (pos : 0 < r) (f : Seed E r → ℝ) {z : ℝ}
    (row : ∀ x, f x ≤ z) : average f ≤ z := by
  haveI : Nonempty (Seed E r) := ⟨fun _ => ⟨0,pos⟩⟩
  have b := sum_le_sum (s := univ) fun i _ => row i
  rw [sum_const,card_univ,nsmul_eq_mul,mul_comm _ z] at b
  exact (div_le_iff₀ (by positivity)).mpr b

def expected (T : Seed E r → Tree) (f : Out → ℝ) := average (fun x => avg f (T x))

-- No equality of expectations between separately constructed histories.
-- All continuations can depend on the full perturbation vector.
theorem solve (B : Budget) (X : Set (E → ℝ)) (c : E → ℝ)
    (pos : 0 < r) (room : 8*Fintype.card E ≤ r)
    (T : Seed E r → Tree) (start : State h)
    (paths : ∀ x, Valid B (tie X c x) start (T x)) :
    expected T Out.work ≤ score B start ∧
    B.cap*(expected T retry-1/8) ≤ score B start := by
  have localBound (x) := recover (coupled (bit_pos _) (paths x))
  refine ⟨average_le pos _ (fun x => (localBound x).1),?_⟩
  have q := integrate pos (fun x => avg retry (T x)) (tie X c)
    (fun x => (localBound x).2)
  exact le_trans (mul_le_mul_of_nonneg_left
    (sub_le_sub_left (Isolation.bound X c pos room) _) B.clock.le) q

theorem trial (B : Budget) (X : Set (E → ℝ)) (c : E → ℝ)
    (pos : 0 < r) (room : 8*Fintype.card E ≤ r)
    (T : Seed E r → Tree) (t a b : ℕ)
    (paths : ∀ x, Valid B (tie X c x) (initial h t a b) (T x))
    (rare : B.cap*(a*toll B + b/(B.N:ℝ)^8) ≤ 1)
    (big : 16 ≤ B.cap) (budget : 16*(B.base+B.hit*(128*(h:ℝ)^2*t)) ≤ B.cap) :
    expected T retry ≤ 1/4 ∧
    expected T Out.work ≤ B.base+B.hit*(128*(h:ℝ)^2*t)+1 := by
  obtain ⟨work,fail⟩ := solve B X c pos room T _ paths
  rw [open_score] at work fail
  constructor
  · apply le_of_mul_le_mul_left _ B.clock
    linarith
  exact work.trans (add_le_add le_rfl rare)

end
end Route1.OneTree
