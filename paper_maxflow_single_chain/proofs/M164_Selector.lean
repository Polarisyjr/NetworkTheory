import M163_Spine

namespace Route1.Selector

open Paths Forest Coarea

noncomputable section

variable {V I : Type}

def value (b c : I → ℝ) (shift : ℝ) (i : I) := |b i-shift|-c i

-- Only two stored maxima per interval are needed besides the
-- address of its least-priced cut. b already includes the factor J.
structure Summary (L : Set I) (b c : I → ℝ) (p n : I) : Prop where
  left : p ∈ L
  right : n ∈ L
  hi : ∀ i ∈ L, b i-c i ≤ b p-c p
  lo : ∀ i ∈ L, -b i-c i ≤ -b n-c n

variable {L : Set I} {b c : I → ℝ} {p n : I}

def best (b c : I → ℝ) (p n : I) (z : ℝ) :=
  if -b n-c n+z ≤ b p-c p-z then p else n

theorem extremum (S : Summary L b c p n) (z : ℝ) :
    best b c p n z ∈ L ∧ ∀ i ∈ L, value b c z i ≤ value b c z (best b c p n z) := by
  constructor
  · unfold best
    split
    · exact S.left
    · exact S.right
  intro i h
  unfold best value
  have hi := S.hi i h
  have lo := S.lo i h
  split
  · rcases le_total z (b i) with u|u
    · rw [abs_of_nonneg (sub_nonneg.mpr u)]
      linarith [le_abs_self (b p-z)]
    rw [abs_of_nonpos (sub_nonpos.mpr u)]
    linarith [le_abs_self (b p-z)]
  rcases le_total z (b i) with u|u
  · rw [abs_of_nonneg (sub_nonneg.mpr u)]
    linarith [neg_le_abs (b n-z)]
  rw [abs_of_nonpos (sub_nonpos.mpr u)]
  linarith [neg_le_abs (b n-z)]

theorem search (S : Summary L b c p n) (f : I) (nonneg : 0 ≤ c f) :
    (∃ i ∈ L, i ≠ f ∧ 0 < value b c (b f) i) ↔
      0 < value b c (b f) (best b c p n (b f)) := by
  have h := extremum S (b f)
  constructor
  · rintro ⟨i,hi,_,pos⟩
    exact pos.trans_le (h.2 _ hi)
  intro pos
  refine ⟨_,h.1,?_,pos⟩
  intro eq
  rw [eq] at pos
  simp [value] at pos
  linarith

theorem margin [Fintype V] {T F : Layer V} {k e f : V} {s : ℝ}
    (P : Pair T F k e f s) (initial now : V → ℝ) (J : ℝ)
    (still : ∀ v, F.par v ≠ v → initial v = now v)
    (cost : V → ℝ) (price : cost e = F.price k) :
    let b := fun a => J*dot initial (ind (side T a))
    value b cost (b f) e = |J*dot now (ind (side F k))|-F.price k := by
  dsimp only [value]
  rw [← mul_sub, Paths.score P initial now still,mul_left_comm J s,abs_mul,
    Paths.sign P,one_mul,price]

-- No recomputation of a physical gradient is needed on an unaffected
-- vertex. This applies even when it receives new explicit sample edges.
theorem unchanged [Fintype V] (r s : V → V) (g h : V → ℝ) (R : Set V)
    (images : Snapshot.Protected r s R)
    (change : ∀ v, g v ≠ h v → s v ∈ R) (x : V) (hx : x ∉ R) :
    dot g (ind {x} ∘ r) = dot h (ind {x} ∘ s) := by
  unfold dot
  apply Finset.sum_congr rfl
  intro v _
  have iff : r v = x ↔ s v = x := by
    by_cases a : r v = s v
    · rw [a]
    exact iff_of_false (fun e => hx (e ▸ (images v a).1))
      (fun e => hx (e ▸ (images v a).2))
  by_cases a : s v = x
  · have eq : g v = h v := by
      by_contra ne
      exact hx (a ▸ change v ne)
    simp [Function.comp_apply,iff.mpr a,a,eq]
  simp [Function.comp_apply,ind,a,mt iff.mp a]

-- Before replacing any gradient, grouping new masses by their old
-- representatives recovers precisely the old totals.
def total [Fintype V] (r : V → V) (g : V → ℝ) (x : V) :=
  dot g (ind {x} ∘ r)

theorem detach [Fintype V] (r s : V → V) (g : V → ℝ)
    (refine : ∀ v, r (s v) = r v) (x : V) :
    total r g x = total r (total s g) x := by
  unfold total dot
  simp only [Function.comp_apply,Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro v _
  rw [Finset.sum_eq_single (s v)]
  · rw [refine v]
    simp [ind]
  · intro i _ ne
    simp [ind,Set.mem_singleton_iff,Ne.symm ne]
  · simp

end
end Route1.Selector
