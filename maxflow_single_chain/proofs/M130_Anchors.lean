import Mathlib.Tactic

namespace Route1.Anchors

-- One Euler interval [a,b). Ranks within different copies may tie, but
-- their hulls do not overlap in the interior.
def hit (lo hi : ℕ → ℕ) (i t : ℕ) := lo i < t ∧ t ≤ hi i

theorem boundary {lo hi : ℕ → ℕ} {a b i x y : ℕ}
    (inside : a ≤ x ∧ x < b) (outside : ¬(a ≤ y ∧ y < b))
    (mem : lo i ≤ x ∧ x ≤ hi i ∧ lo i ≤ y ∧ y ≤ hi i) :
    hit lo hi i a ∨ hit lo hi i b := by
  unfold hit
  omega

theorem unique {lo hi : ℕ → ℕ}
    (order : ∀ i j, i < j → hi i ≤ lo j) {i j t : ℕ}
    (x : hit lo hi i t) (y : hit lo hi j t) : i = j := by
  unfold hit at x y
  rcases lt_trichotomy i j with h|h|h
  · have := order i j h
    omega
  · exact h
  · have := order j i h
    omega

theorem two (lo hi : ℕ → ℕ) (s : Finset ℕ) (a b : ℕ)
    (order : ∀ i j, i < j → hi i ≤ lo j)
    (mixed : ∀ i ∈ s, ∃ x y, (a ≤ x ∧ x < b) ∧ ¬(a ≤ y ∧ y < b) ∧
       lo i ≤ x ∧ x ≤ hi i ∧ lo i ≤ y ∧ y ≤ hi i) : s.card ≤ 2 := by
  classical
  have one (t : ℕ) : (s.filter (fun i => hit lo hi i t)).card ≤ 1 := by
    rw [Finset.card_le_one]
    intro i hi' j hj
    exact unique order (Finset.mem_filter.mp hi').2 (Finset.mem_filter.mp hj).2
  have sub : s ⊆ s.filter (fun i => hit lo hi i a) ∪ s.filter (fun i => hit lo hi i b) := by
    intro i u
    obtain ⟨x,y,hx,hy,h⟩ := mixed i u
    simp only [Finset.mem_union, Finset.mem_filter, u, true_and]
    exact boundary hx hy h
  exact le_trans (Finset.card_le_card sub) (le_trans (Finset.card_union_le _ _)
    (Nat.add_le_add (one a) (one b)))

-- A persistent pair of anchors can cease to be a loop only once.
theorem once {V : Type} (p : ℕ → V → V)
    (refine : ∀ i j, i ≤ j → ∀ u v, p j u = p j v → p i u = p i v)
    {u v : V} {i j : ℕ} (split : p i u ≠ p i v) (later : i ≤ j) :
    p j u ≠ p j v := fun same => split (refine i j later u v same)

-- A real port and its copy anchor agree before and after an intact move.
theorem substitute {V E : Type} [Fintype E] (p : V → V)
    (a b x y : E → V) (w : E → ℝ)
    (left : ∀ e, p (a e) = p (x e)) (right : ∀ e, p (b e) = p (y e))
    (price : V → V → ℝ) :
    ∑ e, w e * price (p (a e)) (p (b e)) =
    ∑ e, w e * price (p (x e)) (p (y e)) := by
  simp only [left, right]

-- A physical point that has left its original input name can only
-- receive fresh names, which stay fixed by this level's root map.
open Classical in
noncomputable def changes {V : Type} (p : ℕ → V) (n : ℕ) :=
  ∑ i ∈ Finset.range n, if p i = p (i+1) then (0 : ℕ) else 1

theorem compose {V : Type} (p : ℕ → V) (r : ℕ → V → V) (n : ℕ)
    (fresh : ∀ i ≤ n, p i ≠ p 0 → r i (p i) = p i) :
    changes (fun i => r i (p i)) n ≤ changes p n + changes (fun i => r i (p 0)) n := by
  classical
  unfold changes
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  have h := Finset.mem_range.mp hi
  by_cases move : p i = p (i+1)
  · by_cases first : p i = p 0
    · have eq := move.symm.trans first
      simp [first, eq]
    · have later : p (i+1) ≠ p 0 := by rwa [← move]
      have eq : r i (p i) = r (i+1) (p (i+1)) := (fresh i h.le first).trans (move.trans (fresh (i+1) h later).symm)
      simp only [eq, if_true]
      omega
  · simp only [move, if_false]
    split_ifs <;> omega

theorem prefix_bound {V : Type} (p : ℕ → ℕ → V) (r : ℕ → ℕ → V → V)
    (n k d : ℕ) (base : changes (p 0) n = 0)
    (step : ∀ i < d, p (i+1) = fun t => r i t (p i t))
    (fresh : ∀ i < d, ∀ t ≤ n, p i t ≠ p i 0 → r i t (p i t) = p i t)
    (localBound : ∀ i < d, changes (fun t => r i t (p i 0)) n ≤ k) :
    changes (p d) n ≤ d*k := by
  induction d with
  | zero => simp [base]
  | succ d ih =>
    specialize ih (fun i h => step i (by omega)) (fun i h => fresh i (by omega))
      (fun i h => localBound i (by omega))
    have h := Nat.lt_succ_self d
    rw [step d h, Nat.succ_mul]
    exact le_trans (compose (p d) (r d) n (fresh d h)) (Nat.add_le_add ih (localBound d h))

-- A cut sees only batches from its present epoch, even after many resets.
theorem evictions (cuts groups v Δ n : ℕ) (loss : ℕ → ℕ)
    (rootBound : cuts ≤ v) (cohorts : groups * (v*Δ) ≤ 4*n)
    (cost : ∀ i < cuts, loss i ≤ 2*groups*Δ) :
    (∑ i ∈ Finset.range cuts, loss i) ≤ 8*n := by
  calc
    _ ≤ ∑ _i ∈ Finset.range cuts, 2*groups*Δ :=
      Finset.sum_le_sum fun i h => cost i (Finset.mem_range.mp h)
    _ = cuts*(2*groups*Δ) := by simp
    _ ≤ v*(2*groups*Δ) := Nat.mul_le_mul_right _ rootBound
    _ = 2*(groups*(v*Δ)) := by ring
    _ ≤ _ := by omega

theorem level {L input ins output size : ℕ}
    (h : 1 ≤ L) (insert : ins ≤ input+9*size)
    (localBound : 4*L*output ≤ (4*L+3)*ins+size) :
    L*output ≤ (L+1)*input+16*L*size := by
  have u := Nat.mul_le_mul_left (4*L+3) insert
  have v := Nat.mul_le_mul_right size h
  linarith

theorem growth (E N : ℕ → ℕ) (L t : ℕ) (limit : 2*t ≤ L)
    (step : ∀ i < t, L*E (i+1) ≤ (L+1)*E i + 16*L*N i) :
    L*E t ≤ (L+2*t)*(E 0 + 16*∑ i ∈ Finset.range t, N i) := by
  induction t with
  | zero => simp
  | succ t ih =>
    specialize ih (by omega) (fun i h => step i (by omega))
    have le : E t ≤ 2*(E 0 + 16*∑ i ∈ Finset.range t, N i) := by
      apply Nat.le_of_mul_le_mul_left _ (show 0 < L by omega)
      have h := Nat.mul_le_mul_right (E 0 + 16*∑ i ∈ Finset.range t, N i)
        (show L+2*t ≤ 2*L by omega)
      linarith
    rw [Finset.sum_range_succ]
    have a := step t (Nat.lt_succ_self t)
    linarith [Nat.zero_le (N t), Nat.zero_le (t*N t)]

theorem all_levels (E N : ℕ → ℕ) (L d : ℕ) (pos : 0 < L) (limit : 2*d ≤ L)
    (step : ∀ i < d, L*E (i+1) ≤ (L+1)*E i + 16*L*N i) :
    (∑ i ∈ Finset.range (d+1), E i) ≤
      2*(d+1)*(E 0 + 16*∑ i ∈ Finset.range d, N i) := by
  have point (i : ℕ) (hi : i ≤ d) : E i ≤ 2*(E 0 + 16*∑ j ∈ Finset.range d, N j) := by
    have h := growth E N L i (by omega) (fun j hj => step j (by omega))
    have sub : (∑ j ∈ Finset.range i, N j) ≤ ∑ j ∈ Finset.range d, N j :=
      Finset.sum_le_sum_of_subset (Finset.range_mono hi)
    apply Nat.le_of_mul_le_mul_left _ pos
    apply le_trans h
    rw [← mul_assoc L 2]
    exact Nat.mul_le_mul (by omega) (by omega)
  calc
    _ ≤ ∑ _i ∈ Finset.range (d+1), 2*(E 0 + 16*∑ j ∈ Finset.range d, N j) :=
      Finset.sum_le_sum fun i h => point i (Nat.le_of_lt_succ (Finset.mem_range.mp h))
    _ = _ := by simp; ring

end Route1.Anchors
