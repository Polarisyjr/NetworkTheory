import Mathlib.Tactic

namespace Route1.Local

-- After the first switch, the component is small or its new root is
-- the centroid. In the second case a later departure avoids that vertex.
theorem pair (n a b : ℕ) (smallOrCenter : 2*a ≤ n ∨ 2*b ≤ a)
    (one : a ≤ n) (two : b ≤ a) : 2*b ≤ n := by omega

theorem switches (size : ℕ → ℕ) (d : ℕ)
    (pos : 1 ≤ size (2*d))
    (halves : ∀ i < d, 2*size (2*(i+1)) ≤ size (2*i)) :
    2^d ≤ size 0 := by
  have aux : ∀ i ≤ d, 2^i*size (2*i) ≤ size 0 := by
    intro i
    induction i with
    | zero => simp
    | succ i ih =>
      intro h
      rw [pow_succ, mul_assoc]
      exact le_trans (Nat.mul_le_mul_left _ (halves i h)) (ih (by omega))
  simpa using le_trans (Nat.mul_le_mul_left (2^d) pos) (aux d le_rfl)

-- F is the set of fresh points, A consists of requests to old points.
-- Old images of extra marks are already covered by old request images.
theorem transfer {V : Type} [DecidableEq V] (r : V → V)
    (A F E : Finset V)
    (locality : ∀ v ∈ E, ∃ a ∈ A, r v = r a)
    (newPoints : ∀ v ∈ F, r v = v)
    (extra : E.card ≤ 4*A.card) :
    (F ∪ E) ∪ (F ∪ E ∪ A).image r = (F ∪ E) ∪ A.image r ∧
    (A.image r).card ≤ A.card ∧ (F ∪ E).card ≤ F.card + 4*A.card := by
  refine ⟨?_, Finset.card_image_le, le_trans (Finset.card_union_le _ _) (by omega)⟩
  ext x
  simp only [Finset.mem_union, Finset.mem_image]
  constructor
  · rintro (h | ⟨y, ((hy | hy) | hy), rfl⟩)
    · exact Or.inl h
    · exact Or.inl (Or.inl (by rwa [newPoints y hy]))
    · obtain ⟨a, ha, he⟩ := locality y hy
      exact Or.inr ⟨a, ha, he.symm⟩
    · exact Or.inr ⟨y, hy, rfl⟩
  · rintro (h | ⟨y, hy, rfl⟩)
    · exact Or.inl h
    · exact Or.inr ⟨y, Or.inr hy, rfl⟩

theorem requests (a f : ℕ → ℕ) (t d : ℕ) (top : a 0 ≤ t) (fresh : f 0 = 0)
    (old : ∀ i < d, a (i+1) ≤ a i)
    (added : ∀ i < d, f (i+1) ≤ f i + 4*a i) :
    a d ≤ t ∧ f d ≤ 4*d*t := by
  induction d with
  | zero => simp [top, fresh]
  | succ d ih =>
    obtain ⟨ha, hf⟩ := ih (fun i h => old i (by omega)) (fun i h => added i (by omega))
    refine ⟨le_trans (old d (Nat.lt_succ_self d)) ha, ?_⟩
    apply le_trans (added d (Nat.lt_succ_self d))
    rw [show 4*(d+1)*t = 4*d*t + 4*t by ring]
    exact Nat.add_le_add hf (Nat.mul_le_mul_left _ ha)

def total (n c : ℕ → ℕ) (d : ℕ) := ∑ i ∈ Finset.range d, n i*c i

-- Keep one extra copy of the weighted prefix count for the next layer.
theorem installs (n c b : ℕ → ℕ) (K d : ℕ)
    (shrink : ∀ i < d, 2*(K+2)*n (i+1) ≤ n i)
    (count : ∀ i ≤ d, c i ≤ (K+1)*(b i + ∑ u ∈ Finset.range i, c u)) :
    total n c (d+1) + n d*(∑ u ∈ Finset.range (d+1), c u)
      ≤ 2*(K+1)*total n b (d+1) := by
  induction d with
  | zero =>
    have h := count 0 le_rfl
    simp only [Finset.range_zero, Finset.sum_empty, add_zero] at h
    simp only [total, zero_add, Finset.range_one, Finset.sum_singleton]
    rw [← two_mul]
    apply le_trans (Nat.mul_le_mul_left 2 (Nat.mul_le_mul_left (n 0) h))
    exact le_of_eq (by ring)
  | succ d ih =>
    specialize ih (fun i h => shrink i (by omega)) (fun i h => count i (by omega))
    have h := Nat.mul_le_mul_left (2*n (d+1)) (count (d+1) le_rfl)
    have g := Nat.mul_le_mul_right (∑ u ∈ Finset.range (d+1), c u) (shrink d (Nat.lt_succ_self d))
    unfold total at ih ⊢
    rw [Finset.sum_range_succ _ (d+1), Finset.sum_range_succ c (d+1),
        Finset.sum_range_succ (fun i => n i*b i) (d+1)]
    have w := Nat.zero_le (n (d+1) * ∑ u ∈ Finset.range (d+1), c u)
    linarith only [ih, h, g, w]

theorem windows (n c b j : ℕ → ℕ) (K d s T : ℕ)
    (shrink : ∀ i < d, 2*(K+2)*n (i+1) ≤ n i)
    (count : ∀ i ≤ d, c i ≤ (K+1)*(b i + ∑ u ∈ Finset.range i, c u))
    (room : ∀ i ≤ d, n i ≤ 2*s*j i)
    (tickets : ∀ i ≤ d, j i*b i ≤ (1+4*i)*T) :
    total n c (d+1) ≤ 4*(K+1)*s*(d+1)*(1+4*d)*T := by
  have h : total n b (d+1) ≤ (d+1)*(2*s*((1+4*d)*T)) := by
    unfold total
    calc
      _ ≤ ∑ _i ∈ Finset.range (d+1), 2*s*((1+4*d)*T) := by
        apply Finset.sum_le_sum
        intro i hi
        have le : i ≤ d := Nat.le_of_lt_succ (Finset.mem_range.mp hi)
        apply le_trans (Nat.mul_le_mul_right _ (room i le))
        rw [mul_assoc]
        exact Nat.mul_le_mul_left _ (le_trans (tickets i le)
          (Nat.mul_le_mul_right _ (by omega)))
      _ = _ := by simp
  have a := installs n c b K d shrink count
  have h' := Nat.mul_le_mul_left (2*(K+1)) h
  linarith only [a, h', Nat.zero_le (n d*(∑ u ∈ Finset.range (d+1), c u))]

end Route1.Local
