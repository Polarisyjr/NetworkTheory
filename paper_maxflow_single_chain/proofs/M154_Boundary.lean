import M118_Lift

namespace Route1.Boundary

open Lift

variable {V K : Type}

def gap (x : V → ℤ) (e : V × V) := x e.1 - x e.2

def stamp (x : V → ℤ) (e : Option (V × V)) :=
  e.map (fun uv => (uv, gap x uv))

-- A key may be absent at the left boundary. A later lifetime under
-- the same name must never overwrite its original first-cut record.
inductive Key (x y : V → ℤ) :
    Option (V × V) → Option (V × V) → Bool → Option ((V × V) × ℤ) → Prop
  | stable (e : V × V) (same : gap y e = gap x e) :
      Key x y (some e) (some e) false none
  | absent (s) : Key x y s none false (stamp x s)
  | linked (s e) : Key x y s (some e) true (stamp x s)

variable {x y z : V → ℤ} {s t : Option (V × V)} {b : Bool}
  {d : Option ((V × V) × ℤ)} {e : V × V}

theorem start (x : V → ℤ) (s : Option (V × V)) : Key x x s s false none := by
  cases s with
  | none => exact Key.absent none
  | some uv => exact Key.stable uv rfl

theorem cut (ok : Key x y s (some e) b d) :
    Key x y s none false (if b then d else some (e, gap y e)) := by
  cases ok with
  | stable uv same => rw [same]; exact Key.absent _
  | linked => exact Key.absent _

theorem link (ok : Key x y s none b d) (uv : V × V) :
    Key x y s (some uv) true d := by
  cases ok
  exact Key.linked _ _

theorem move (ok : Key x y s t b d) (constant : ∀ uv, t = some uv → gap z uv = gap y uv) :
    Key x z s t b d := by
  cases ok with
  | stable uv same => exact Key.stable _ ((constant uv rfl).trans same)
  | absent => exact Key.absent _
  | linked => exact Key.linked _ _

theorem recorded (ok : Key x y s t b d) {a c : V} {old : ℤ}
    (h : d = some ((a,c),old)) : old = x a-x c := by
  cases ok with
  | stable => contradiction
  | absent | linked =>
    cases s with
    | none => contradiction
    | some uv =>
      simp [stamp] at h
      obtain ⟨eq,he⟩ := h
      rw [← he,eq]
      rfl

def original (first : K → Option (V × V)) (u v : V) := ∃ k, first k = some (u,v)

def keep (now : K → Option (V × V)) (born : K → Bool) (u v : V) :=
  ∃ k, now k = some (u,v) ∧ born k = false

variable {first now : K → Option (V × V)} {born : K → Bool}
  {dead : K → Option ((V × V) × ℤ)}

theorem uniform (ok : ∀ k, Key x y (first k) (now k) (born k) (dead k))
    {u v} (path : Reach (keep now born) u v) : y u-x u = y v-x v := by
  apply Lift.constant (fun t => y t-x t) _ path
  rintro a c ⟨k,h,kb⟩
  have l := ok k
  rw [h,kb] at l
  generalize first k = q at l
  generalize dead k = u at l
  cases l with
  | stable _ same => simp only [gap] at same; dsimp only; omega

-- The contracted original tree remains connected. A recorded edge
-- contributes its two endpoint parts even if its old name was reused.
def bridges (r : V → V) (D : K → Option ((V × V) × ℤ)) (i j : V) :=
  ∃ k u v a, D k = some ((u,v),a) ∧ r u = i ∧ r v = j

theorem connected (ok : ∀ k, Key x y (first k) (now k) (born k) (dead k))
    (r : V → V) (part : ∀ u v, keep now born u v → r u = r v)
    {u v} (path : Reach (original first) u v) :
    Reach (bridges r dead) (r u) (r v) := by
  induction path with
  | rel a c h =>
    obtain ⟨k,hk⟩ := h
    have f := ok k
    rw [hk] at f
    generalize hn : now k = t at f
    generalize hb : born k = b at f
    generalize hd : dead k = d at f
    cases f with
    | stable =>
      rw [part a c ⟨k,hn,hb⟩]
      exact .refl _
    | absent => exact .rel _ _ ⟨k,a,c,_,hd,rfl,rfl⟩
    | linked => exact .rel _ _ ⟨k,a,c,_,hd,rfl,rfl⟩
  | refl => exact .refl _
  | symm _ _ _ ih => exact .symm _ _ ih
  | trans _ _ _ _ _ l h => exact .trans _ _ _ l h

-- A traversal using the recorded differences has one solution,
-- namely the exact increments. No old potential table is an input to it.
def fits (r : V → V) (D : K → Option ((V × V) × ℤ)) (p f : V → ℤ) :=
  ∀ k a c old, D k = some ((a,c),old) → f (r a)-f (r c) = p a-p c-old

theorem consistent (ok : ∀ k, Key x y (first k) (now k) (born k) (dead k))
    (r : V → V) (inside : ∀ v, Reach (keep now born) v (r v)) :
    fits r dead y (fun v => y v-x v) := by
  intro k a c old h
  have eq := recorded (ok k) h
  dsimp only
  rw [← uniform ok (inside a), ← uniform ok (inside c)]
  omega

theorem recover (ok : ∀ k, Key x y (first k) (now k) (born k) (dead k))
    (r : V → V) (part : ∀ u v, keep now born u v → r u = r v)
    (inside : ∀ v, Reach (keep now born) v (r v))
    (f : V → ℤ) (laws : fits r dead y f) (root : V)
    (anchor : f (r root) = y root-x root) (v : V)
    (path : Reach (original first) root v) : f (r v) = y v-x v := by
  have g := consistent ok r inside
  have h := connected ok r part path
  let err := fun u => f u-(y u-x u)
  have flat : ∀ i j, bridges r dead i j → err i = err j := by
    rintro _ _ ⟨k,a,c,old,p,rfl,rfl⟩
    unfold err
    have u := g k a c old p
    dsimp only at u
    linarith [laws k a c old p]
  have e' := Lift.constant err flat h
  unfold err at e'
  rw [← uniform ok (inside root), ← uniform ok (inside v)] at e'
  omega

end Route1.Boundary
