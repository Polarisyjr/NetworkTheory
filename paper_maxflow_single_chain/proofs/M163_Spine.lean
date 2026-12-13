import M162_Paths

namespace Route1.Spine

open Forest Coarea

variable {V : Type} (T : Layer V)

-- H contains the vertices of all paths from marked roots R to the
-- static root. Non-marked vertices have at most one child in H.
structure Shape (H R : Set V) : Prop where
  roots : R ⊆ H
  fixed : ∀ v, T.par v = v → v ∈ R
  up : ∀ x ∈ H, T.par x ∈ H
  one : ∀ x ∈ H, ∀ y ∈ H, T.par x = T.par y → T.par x ∉ R → x = y

theorem start :
    Shape T {v | T.par v = v} {v | T.par v = v} where
  roots := Set.Subset.rfl
  fixed := fun _ e => e
  up := by
    intro x h
    change T.par x = x at h
    rwa [h]
  one := by
    intro x h _ _ _ outside
    change T.par x = x at h
    rw [h] at outside
    exact (outside h).elim

variable {T} {H R : Set V} (S : Shape T H R)
include S

-- A may be empty (x=w). The new branch first touches H at w.
theorem grow (x w : V) (A : Set V) (wx : w ∈ H) (init : x ∈ A ∨ x = w)
    (apart : ∀ a ∈ A, a ∉ H)
    (next : ∀ a ∈ A, T.par a ∈ A ∨ T.par a = w)
    (chain : ∀ a ∈ A, ∀ b ∈ A, T.par a = T.par b → a = b) :
    Shape T (H ∪ A) (insert x (insert w R)) where
  roots := by
    rintro v (rfl|rfl|h)
    · rcases init with a|a
      · exact Or.inr a
      · exact Or.inl (a.symm ▸ wx)
    · exact Or.inl wx
    exact Or.inl (S.roots h)
  fixed := fun v h => Or.inr (Or.inr (S.fixed v h))
  up := by
    rintro v (h|h)
    · exact Or.inl (S.up _ h)
    rcases next _ h with a|a
    · exact Or.inr a
    exact Or.inl (a.symm ▸ wx)
  one := by
    rintro i (a|a) j (b|b) eq unmarked
    · exact S.one _ a _ b eq (fun r => unmarked (Or.inr (Or.inr r)))
    · rcases next j b with u|u
      · exact (apart _ u (eq ▸ S.up i a)).elim
      exact (unmarked (Or.inr (Or.inl (eq.trans u)))).elim
    · rcases next i a with u|u
      · exact (apart _ u (eq.symm ▸ S.up j b)).elim
      exact (unmarked (Or.inr (Or.inl u))).elim
    exact chain _ a _ b eq

theorem ancestor {x : V} (h : x ∈ H) (n : ℕ) : T.par^[n] x ∈ H := by
  induction n with
  | zero => exact h
  | succ n ih =>
    rw [Function.iterate_succ_apply']
    exact S.up _ ih

theorem off_path {e r : V} (e0 : e ∉ H) (hr : r ∈ R) :
    ind (side T e) r = 0 := by
  have h : r ∉ side T e := by
    rintro ⟨_,i,rfl⟩
    exact e0 (ancestor S (S.roots hr) i)
  simp [ind,h]

-- The two consecutive edges are indexed by x and T.par x.
theorem consecutive {x r : V} (hx : x ∈ H) (inside : T.par x ∉ R)
    (hr : r ∈ R) : r ∈ side T x ↔ r ∈ side T (T.par x) := by
  have free := fun h => inside (S.fixed (T.par x) h)
  constructor
  · rintro ⟨_,n,e⟩
    exact ⟨free,n+1,by rw [Function.iterate_succ_apply',e]⟩
  rintro ⟨_,n,e⟩
  have live : T.par x ≠ x := by
    intro a
    exact inside (S.fixed _ (congrArg T.par a))
  refine ⟨live,?_⟩
  cases n with
  | zero =>
    change r = T.par x at e
    exact (inside (e ▸ hr)).elim
  | succ n =>
    rw [Function.iterate_succ_apply'] at e
    exact ⟨n,(S.one _ hx _ (ancestor S (S.roots hr) n) e.symm inside).symm⟩

-- Consecutive-edge relation, with reversal and concatenation allowed.
omit S in
def step (T : Layer V) (H R : Set V) (x y : V) :=
  x ∈ H ∧ T.par x ∉ R ∧ T.par x = y

theorem same {x y r : V} (hr : r ∈ R)
    (path : Relation.EqvGen (step T H R) x y) :
    ind (side T x) r = ind (side T y) r := by
  induction path with
  | rel i j h =>
    obtain ⟨hi,interior,rfl⟩ := h
    have eq := consecutive S hi interior hr
    by_cases h : r ∈ side T i
    · simp [ind,h,eq.mp h]
    simp [ind,h,mt eq.mpr h]
  | refl => rfl
  | symm _ _ _ ih => exact ih.symm
  | trans _ _ _ _ _ a b => exact a.trans b

theorem pair {F : Layer V} (roots : ∀ v, F.par v = v → v ∈ R)
    {k e f : V} {s : ℝ} (live : F.par k ≠ k)
    (orient : (e = k ∧ T.par k = F.par k ∧ s = 1) ∨
      (e = F.par k ∧ T.par (F.par k) = k ∧ s = -1))
    (kept : ∀ v, F.par v ≠ v → (T.par v = F.par v ∧ v ≠ f) ∨
      (T.par (F.par v) = v ∧ F.par v ≠ f))
    (choice : (e ∉ H ∧ T.par f = f) ∨ Relation.EqvGen (step T H R) e f) :
    Paths.Pair T F k e f s where
  live := live
  orient := orient
  kept := kept
  agree := by
    intro r h
    rcases choice with ⟨outside,empty⟩|path
    · rw [off_path S outside (roots r h)]
      simp [ind,side,empty]
    exact same S (roots r h) path

end Route1.Spine
