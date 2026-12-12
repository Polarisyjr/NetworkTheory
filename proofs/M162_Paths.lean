import M149_Prices

namespace Route1.Paths

open Forest Coarea
open Classical

variable {V : Type} (T F : Layer V)

-- The current edge at child k may point against the installation tree.
-- f is the deleted minimum, or the static root (empty cut) off a path.
structure Pair (k e f : V) (s : ℝ) : Prop where
  live : F.par k ≠ k
  orient : (e = k ∧ T.par k = F.par k ∧ s = 1) ∨
    (e = F.par k ∧ T.par (F.par k) = k ∧ s = -1)
  kept : ∀ v, F.par v ≠ v →
    (T.par v = F.par v ∧ v ≠ f) ∨
    (T.par (F.par v) = v ∧ F.par v ≠ f)
  agree : ∀ v, F.par v = v → ind (side T e) v = ind (side T f) v

variable {T F} {k e f : V} {s : ℝ} (P : Pair T F k e f s)
include P

theorem sign : |s| = 1 := by
  rcases P.orient with h|h <;> simp [h.2.2]

theorem opposite {v : V} (kv : F.par k = v) (vk : F.par v = k) : False := by
  have u := F.descend k P.live
  have z := F.descend v (by rw [vk]; exact fun h => P.live (kv.trans h.symm))
  rw [kv] at u
  rw [vk] at z
  omega

theorem edge (v : V) (h : F.par v ≠ v) :
    ind (side T e) v - ind (side T e) (F.par v) = if k = v then s else 0 := by
  by_cases eq : k = v
  · subst v
    rw [if_pos rfl]
    rcases P.orient with ⟨rfl,t,rfl⟩|⟨rfl,t,rfl⟩
    · have a := split_side T e e (by rw [t]; exact P.live)
      rw [t,if_pos rfl] at a
      linarith
    · have a := split_side T (F.par k) (F.par k) (by rw [t]; exact Ne.symm P.live)
      rw [t,if_pos rfl] at a
      linarith
  rw [if_neg eq]
  rcases P.kept v h with ⟨t,_⟩|⟨t,_⟩
  · have ne : e ≠ v := by
      intro ev
      rcases P.orient with ⟨ek,_⟩|⟨ek,tk,_⟩
      · exact eq (ek.symm.trans ev)
      have a := ek.symm.trans ev
      rw [a,t] at tk
      exact opposite P a tk
    have a := split_side T e v (by rwa [t])
    rw [t,if_neg ne] at a
    linarith
  · have ne : e ≠ F.par v := by
      intro ev
      rcases P.orient with ⟨ek,tk,_⟩|⟨ek,tk,_⟩
      · have a := ek.symm.trans ev
        rw [← a,tk] at t
        exact opposite P t a.symm
      rw [← ev,ek,tk] at t
      exact eq t
    have a := split_side T e (F.par v) (by rw [t]; exact Ne.symm h)
    rw [t,if_neg ne] at a
    linarith

theorem retired (v : V) (h : F.par v ≠ v) :
    ind (side T f) v = ind (side T f) (F.par v) := by
  rcases P.kept v h with ⟨t,u⟩|⟨t,u⟩
  · have a := split_side T f v (by rwa [t])
    rwa [t,if_neg (Ne.symm u),zero_add] at a
  · have a := split_side T f (F.par v) (by rw [t]; exact Ne.symm h)
    rw [t,if_neg (Ne.symm u),zero_add] at a
    exact a.symm

theorem signed (v : V) :
    ind (side T e) v - ind (side T f) v = s * ind (side F k) v := by
  suffices ∀ n, ∀ x, F.level x ≤ n →
      ind (side T e) x - ind (side T f) x = s * ind (side F k) x from
    this _ v le_rfl
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro x hx
    by_cases q : F.par x = x
    · rw [P.agree x q]
      simp [ind,avoid F q]
    have u := ih _ (lt_of_lt_of_le (F.descend _ q) hx) (F.par x) le_rfl
    have z := edge P x q
    rw [retired P x q,split_side F k x q]
    by_cases b : k = x <;> simp only [b, if_true, if_false] at u z ⊢ <;> linarith

theorem absolute (v : V) :
    ind (side F k) v = |ind (side T e) v - ind (side T f) v| := by
  rw [signed P,abs_mul,sign P,one_mul,abs_of_nonneg]
  unfold ind
  split <;> norm_num

theorem score [Fintype V] (initial now : V → ℝ)
    (still : ∀ v, F.par v ≠ v → initial v = now v) :
    dot initial (ind (side T e)) - dot initial (ind (side T f)) =
      s * dot now (ind (side F k)) := by
  unfold dot
  rw [← Finset.sum_sub_distrib,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro v _
  rw [← mul_sub,signed P]
  by_cases h : F.par v = v
  · simp [ind,avoid F h]
  rw [still v h]
  ring

omit P in
theorem representation {A : Type} [Fintype A] (a b : A → V) (w : A → ℝ)
    (info : ∀ v, F.par v ≠ v → ∃ i j z, Pair T F v i j z ∧
      tv a b w (ind (side T j)) ≤ tv a b w (ind (side T i)) ∧
      2*tv a b w (ind (side T i)) = F.price v) (v : V) :
    ∃ X Y : Set V, (∀ x, ind (side F v) x = |ind X x - ind Y x|) ∧
      tv a b w (ind Y) ≤ tv a b w (ind X) ∧ 2*tv a b w (ind X) = F.price v := by
  by_cases h : F.par v = v
  · refine ⟨∅,∅,?_,le_rfl,?_⟩
    · intro x
      simp [ind,side,h]
    simp [tv,ind,F.free v h]
  obtain ⟨i,j,z,Q,small,cost⟩ := info v h
  exact ⟨_,_,absolute Q,small,cost⟩

end Route1.Paths
