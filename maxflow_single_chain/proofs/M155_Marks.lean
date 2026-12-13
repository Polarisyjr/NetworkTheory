import M118_Lift

namespace Route1.Marks

open Lift

variable {V E : Type}

-- F is the surviving basis. s holds the as-yet unreported real edge IDs.
def graph (F : V → V → Prop) (a b : E → V) (s : Set E) (u v : V) :=
  F u v ∨ ∃ e ∈ s, a e = u ∧ b e = v

variable (F : V → V → Prop) (a b : E → V) (c : V → ℤ)

def covered (s : Set E) (q : List V) :=
  ∀ e ∈ s, c (a e) ≠ c (b e) → ∃ w ∈ q, Reach (graph F a b s) w (a e)

def uniform (s : Set E) (v : V) :=
  ∀ u, Reach (graph F a b s) v u → c v = c u

theorem begin_query (s : Set E) (q : List V)
    (reps : ∀ u, ∃ x ∈ q, Reach F x u) : covered F a b c s q := by
  intro e _ _
  obtain ⟨w,hw,h⟩ := reps (a e)
  exact ⟨w,hw,extend (fun _ _ e' => Or.inl e') h⟩

-- Marks reside only on representatives. Agreement there suffices.
theorem quiet (s : Set E) (v : V) (marked : Set V)
    (base : ∀ i j, F i j → c i = c j)
    (reps : ∀ i, ∃ j ∈ marked, Reach F i j)
    (same : ∀ i ∈ marked, ∀ j ∈ marked,
      Reach (graph F a b s) v i → Reach (graph F a b s) v j → c i = c j) :
    uniform F a b c s v := by
  intro u walk
  obtain ⟨i,hi,p⟩ := reps v
  obtain ⟨j,hj,q⟩ := reps u
  rw [constant c base p, constant c base q]
  exact same i hi j hj (extend (fun _ _ h => Or.inl h) p)
    (.trans _ _ _ walk (extend (fun _ _ h => Or.inl h) q))

-- The Euler subwalk between witnesses of different colors contains a
-- real crossing. A self-record is treated as a step with equal endpoints.
theorem witness (s : Set E) (v : V) (p : ℕ → V) (l r : ℕ)
    (steps : ∀ i, l ≤ i → i < r →
      c (p i) = c (p (i+1)) ∨
      ∃ e ∈ s, Reach (graph F a b s) v (a e) ∧
        (c (a e) = c (b e) → c (p i) = c (p (i+1))))
    (lt : l < r) (mix : c (p l) ≠ c (p r)) :
    ∃ i, l ≤ i ∧ i < r ∧ c (p i) ≠ c (p (i+1)) ∧
      ∃ e ∈ s, Reach (graph F a b s) v (a e) ∧ c (a e) ≠ c (b e) := by
  suffices ∃ i, l ≤ i ∧ i < r ∧ c (p i) ≠ c (p (i+1)) by
    obtain ⟨i,h,g,m⟩ := this
    obtain ⟨e,he,w,eq⟩ := (steps i h g).resolve_left m
    exact ⟨i,h,g,m,e,he,w,fun t => m (eq t)⟩
  by_contra! h
  apply mix
  have all (i : ℕ) (hi : l ≤ i) (hr : i ≤ r) : c (p l) = c (p i) := by
    induction i, hi using Nat.le_induction with
    | base => rfl
    | succ j hj ih => exact (ih (by omega)).trans (h j hj (by omega))
  exact all r lt.le le_rfl

-- A path destroyed by deleting k can only leave a vertex in a piece
-- touching one of k's endpoints. The old work queue may contain duplicates.
theorem split (s : Set E) (k : E) (q : List V)
    (left : a k ∈ q) (right : b k ∈ q) {x y : V}
    (path : Reach (graph F a b s) x y)
    (hx : ∃ w ∈ q, Reach (graph F a b (s \ {k})) w x) :
    ∃ w ∈ q, Reach (graph F a b (s \ {k})) w y := by
  let G := graph F a b (s \ {k})
  let P := fun v => ∃ w ∈ q, Reach G w v
  have flat (u v : V) (e : graph F a b s u v) : P u ↔ P v := by
    have keep_edge (edge : G u v) : P u ↔ P v := by
      constructor
      · rintro ⟨w,h,r⟩
        exact ⟨w,h,.trans _ _ _ r (.rel _ _ edge)⟩
      · rintro ⟨w,h,r⟩
        exact ⟨w,h,.trans _ _ _ r (.symm _ _ (.rel _ _ edge))⟩
    rcases e with h|⟨i,hi,rfl,rfl⟩
    · exact keep_edge (Or.inl h)
    by_cases eq : i = k
    · subst i
      exact iff_of_true ⟨_,left,.refl _⟩ ⟨_,right,.refl _⟩
    exact keep_edge (Or.inr ⟨i,⟨hi,eq⟩,rfl,rfl⟩)
  have h : P x ↔ P y := by
    clear hx
    induction path with
    | rel u v e => exact flat u v e
    | refl => rfl
    | symm _ _ _ ih => exact ih.symm
    | trans _ _ _ _ _ a' b' => exact a'.trans b'
  exact h.mp hx

theorem skip {s : Set E} {v : V} {q : List V}
    (ok : covered F a b c s (v::q)) (same : uniform F a b c s v) :
    covered F a b c s q := by
  intro e he mix
  obtain ⟨w,hw,h⟩ := ok e he mix
  rcases List.mem_cons.mp hw with eq|tail
  · subst w
    exact (mix ((same _ h).symm.trans (same _ (.trans _ _ _ h
      (.rel _ _ (Or.inr ⟨e,he,rfl,rfl⟩)))))).elim
  exact ⟨_,tail,h⟩

theorem push {s : Set E} {v : V} {q : List V}
    (ok : covered F a b c s (v::q)) (k : E) (found : Reach (graph F a b s) v (a k)) :
    covered F a b c (s \ {k}) (a k :: b k :: q) := by
  intro e he mix
  obtain ⟨w,hw,h⟩ := ok e he.1 mix
  rcases List.mem_cons.mp hw with eq|tail
  · subst w
    exact split F a b s k _ (by simp) (by simp)
      (.trans _ _ _ (.symm _ _ found) h) ⟨_,by simp,.refl _⟩
  exact split F a b s k _ (by simp) (by simp) h ⟨w,by simp [tail],.refl _⟩

-- A probe either certifies a component or removes one witnessed edge.
-- The two endpoints are actual vertices, not stale component handles.
inductive Sweep : Set E → List V → List E → ℕ → Prop
  | stop (s) : Sweep s [] [] 0
  | clear {s v q out steps} (same : uniform F a b c s v)
      (next : Sweep s q out steps) : Sweep s (v::q) out (steps+1)
  | hit {s v q out steps} (k : E) (live : k ∈ s) (cross : c (a k) ≠ c (b k))
      (here : Reach (graph F a b s) v (a k))
      (next : Sweep (s \ {k}) (a k :: b k :: q) out steps) :
      Sweep s (v::q) (k::out) (steps+1)

theorem exact_output {s : Set E} {q : List V} {out : List E} {steps : ℕ}
    (run : Sweep F a b c s q out steps) (ok : covered F a b c s q) :
    out.Nodup ∧ (∀ i, i ∈ out ↔ i ∈ s ∧ c (a i) ≠ c (b i)) ∧
      steps = q.length + 2*out.length := by
  induction run with
  | stop s =>
    refine ⟨List.nodup_nil, ?_, rfl⟩
    intro i
    refine ⟨fun h => False.elim (by simp at h), ?_⟩
    rintro ⟨live,cross⟩
    obtain ⟨w,m,_⟩ := ok i live cross
    simp at m
  | clear same _ ih =>
    obtain ⟨nodup,all,h⟩ := ih (skip F a b c ok same)
    refine ⟨nodup,all,?_⟩
    rw [List.length_cons]
    omega
  | hit k live cross here _ ih =>
    obtain ⟨nodup,all,h⟩ := ih (push F a b c ok k here)
    refine ⟨List.nodup_cons.mpr ⟨?_,nodup⟩,?_,?_⟩
    · simp [all]
    · intro i
      rw [List.mem_cons,all]
      by_cases eq : i = k
      · subst i
        simp [live,cross]
      simp [eq]
    · simp only [List.length_cons] at h ⊢
      omega

end Route1.Marks
