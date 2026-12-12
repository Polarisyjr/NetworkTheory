import Mathlib.Tactic

namespace Route1.Witness

-- A nontrivial cut on an image pulls back to a nontrivial cut.
theorem pullback {V W : Type} (f : V → W) (S : Set V) (x : W → Bool)
    (split : ∃ i ∈ f '' S, ∃ j ∈ f '' S, x i ≠ x j) :
    ∃ a ∈ S, ∃ b ∈ S, (x ∘ f) a ≠ (x ∘ f) b := by
  obtain ⟨_, ⟨a,ha,rfl⟩, _, ⟨b,hb,rfl⟩, ne⟩ := split
  exact ⟨a,ha,b,hb,ne⟩

-- Weak edges from a binary decomposition, using r-1 rather than r.
theorem weak (a b x y z k : ℕ) (ha : 0 < a) (hb : 0 < b)
    (left : x ≤ k*(a-1)) (right : y ≤ k*(b-1)) (sep : z ≤ k) :
    x+y+z ≤ k*(a+b-1) := by
  calc
    _ ≤ k*(a-1)+k*(b-1)+k := by omega
    _ = k*((a-1)+(b-1)+1) := by ring
    _ = _ := by rw [show a-1+(b-1)+1 = a+b-1 by omega]

-- Error of all nontrivial local tests on a given global cut.
theorem compose {ι : Type} [Fintype ι] (err mass : ι → ℝ)
    (δ C h : ℝ) (hd : 0 ≤ δ) (tests : ∀ i, |err i| ≤ δ * mass i)
    (budget : ∑ i, mass i ≤ h*C) :
    |∑ i, err i| ≤ δ*h*C := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  calc
    _ ≤ ∑ i, δ * mass i := Finset.sum_le_sum (fun i _ => tests i)
    _ = δ * ∑ i, mass i := by rw [Finset.mul_sum]
    _ ≤ _ := by rw [mul_assoc δ h C]; exact mul_le_mul_of_nonneg_left budget hd

-- A fixed script never reuses a variable after a failed test.
theorem fresh {E : Type} (clock : ℕ → E → ℕ) (bad : ℕ → Set E)
    (mono : ∀ e, Monotone (fun i => clock i e))
    (reset : ∀ i e, e ∈ bad i → clock i e < clock (i+1) e)
    {i j : ℕ} (h : i < j) {e : E} (he : e ∈ bad i) :
    clock i e ≠ clock j e :=
  ne_of_lt ((reset i e he).trans_le (mono e (show i+1 ≤ j from h)))

-- Sum of the probabilities paid for all repair draws, one deterministic history.
theorem repair {ι : Type} [Fintype ι] (c p a : ι → ℝ) (K t : ℝ)
    (hk : 0 ≤ K) (row : ∀ i, p i * c i ≤ 2 * K * a i)
    (cap : ∑ i, a i ≤ t) : ∑ i, p i * c i ≤ 2 * K * t := by
  refine (Finset.sum_le_sum (s := Finset.univ) (fun i _ => row i)).trans ?_
  rw [← Finset.mul_sum]
  exact mul_le_mul_of_nonneg_left cap (by positivity)

end Route1.Witness
