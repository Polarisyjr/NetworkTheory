import M266_Epoch

namespace Route1.Channel
open Classical Finset Epoch TableLog
noncomputable section
variable {n B L d c n' B' c' : ℕ}

-- A receiving installation has its own lifetime names. A parent output
-- name is still the same name on both sides of a single batch.
structure View {E : Type} (a b : Finset E) (x y : Finset ℕ) where
  name : E → ℕ
  before : Set.InjOn name a
  after : Set.InjOn name b
  left : a.image name = x
  right : b.image name = y
  same : ∀ i ∈ a, ∀ j ∈ b, name i = name j → i = j

theorem view {E : Type} {a b : Finset E} {x y : Finset ℕ} (v : View a b x y) :
    EditSet.net a b ≤ EditSet.net x y := by
  obtain ⟨name,bef,aft,rfl,rfl,same⟩ := v
  unfold EditSet.net
  apply Nat.add_le_add
  · apply card_le_card_of_injOn name
    · intro i hi
      obtain ⟨h,k⟩ := mem_sdiff.mp hi
      refine (@mem_sdiff ℕ (fun a b => propDecidable (a = b)) _ _ _).mpr ⟨mem_image_of_mem _ h,?_⟩
      intro hy
      obtain ⟨j,hj,eq⟩ := mem_image.mp hy
      exact k ((same i h j hj eq.symm).symm ▸ hj)
    exact bef.mono (fun _ h => (mem_sdiff.mp h).1)
  apply card_le_card_of_injOn name
  · intro i hi
    obtain ⟨h,k⟩ := mem_sdiff.mp hi
    refine (@mem_sdiff ℕ (fun a b => propDecidable (a = b)) _ _ _).mpr ⟨mem_image_of_mem _ h,?_⟩
    intro hx
    obtain ⟨j,hj,eq⟩ := mem_image.mp hx
    exact k (same j hj i h eq ▸ hj)
  exact aft.mono (fun _ h => (mem_sdiff.mp h).1)

abbrev Row (n B L d c : ℕ) := Fin c → Snapshot n B L d
variable (s : Row n B L d c) (t : Row n' B' L d c')
abbrev Site := Σ i : Fin c, Fin (s i).run.len
def push (u : Site s) :=
  EditSet.net ((s u.1).run.table u.2.val) ((s u.1).run.table (u.2.val+1))
def pull (u : Site s) := intake (s u.1) u.2.val
def bill := ∑ i, output (s i).run
def inputs := ∑ i, volume (s i)

structure Wire where
  src : Site t → Site s
  once : Function.Injective src
  matchNames : ∀ u, View (alive (t u.1) u.2.val) (alive (t u.1) (u.2.val+1))
    ((s (src u).1).run.table (src u).2.val)
    ((s (src u).1).run.table ((src u).2.val+1))

theorem route (w : Wire s t) : inputs t ≤ bill s := by
  have a : inputs t = ∑ u : Site t, pull t u := by
    refine Eq.trans ?_ (Finset.sum_sigma univ (fun _ => univ) (pull t)).symm
    simp only [inputs,volume,pull,Fin.sum_univ_eq_sum_range]
  have b : ∑ v : Site s, push s v ≤ bill s := by
    refine le_trans (Finset.sum_sigma univ (fun _ => univ) (push s)).le ?_
    unfold bill
    apply sum_le_sum
    intro i _
    simp only [push,output,Fin.sum_univ_eq_sum_range]
    refine le_trans ?_ (Nat.le_add_left _ _)
    exact (Fin.sum_univ_eq_sum_range (fun j => EditSet.net ((s i).run.table j) ((s i).run.table (j+1))) _).le
  rw [a]
  refine le_trans (sum_le_sum fun u _ => show pull t u ≤ push s (w.src u) from
    view (w.matchNames u)) (le_trans ?_ b)
  rw [← sum_image w.once.injOn]
  exact sum_le_sum_of_subset (subset_univ _)

end
end Route1.Channel
