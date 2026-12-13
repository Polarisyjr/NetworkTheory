import M269_Stack

namespace Route1.TopFeed
open Classical Finset Channel Epoch PrefixWork
noncomputable section
variable {E : Type} [Fintype E] {m r t n B L d c : ℕ}

-- Each changed physical arc can end one old lifetime and start one
-- replacement lifetime. No name needs to persist through a reweight.
structure Feed (p : Physical E m r t) {I : Type} (a b : Finset I) (u : Fin p.ticks) where
  id : I → E
  old : Set.InjOn id a
  new : Set.InjOn id b
  erase : ∀ i ∈ a, i ∉ b → 1 ≤ p.edits u.val (id i)
  add : ∀ i ∈ b, i ∉ a → 1 ≤ p.edits u.val (id i)

variable (p : Physical E m r t)

theorem half {I : Type} (a b : Finset I) (u : Fin p.ticks)
    (id : I → E) (good : Set.InjOn id a)
    (paid : ∀ i ∈ a, i ∉ b → 1 ≤ p.edits u.val (id i)) :
    (a \ b).card ≤ ∑ e, p.edits u.val e := by
  have inj : Set.InjOn id (a \ b : Finset I) := good.mono fun _ h => (mem_sdiff.mp h).1
  rw [← card_image_of_injOn inj]
  refine le_trans (b := ∑ _e ∈ (a \ b).image id, 1) (by simp) ?_
  refine le_trans (sum_le_sum ?_) (sum_le_sum_of_subset (subset_univ _))
  intro e he
  obtain ⟨i,hi,rfl⟩ := mem_image.mp he
  exact paid _ (mem_sdiff.mp hi).1 (mem_sdiff.mp hi).2

theorem both {I : Type} {a b : Finset I} {u : Fin p.ticks} (f : Feed p a b u) :
    EditSet.net a b ≤ 2*∑ e, p.edits u.val e := by
  rw [two_mul]
  exact Nat.add_le_add (half p a b u f.id f.old f.erase) (half p b a u f.id f.new f.add)

variable (s : Row n B L d c)
structure Source where
  stamp : Site s → Fin p.ticks
  once : Function.Injective stamp
  feed : ∀ u, Feed p (alive (s u.1) u.2.val) (alive (s u.1) (u.2.val+1)) (stamp u)

theorem bound (a : Source p s) : inputs s ≤ funding p := by
  have h : inputs s = ∑ u : Site s, pull s u := by
    refine Eq.trans ?_ (Finset.sum_sigma univ (fun _ => univ) (pull s)).symm
    simp only [inputs,volume,pull,Fin.sum_univ_eq_sum_range]
  rw [h]
  unfold funding
  refine le_trans ?_ (Nat.le_add_left _ _)
  refine le_trans (sum_le_sum fun u _ => both p (a.feed u)) ?_
  rw [← mul_sum]
  apply Nat.mul_le_mul_left
  let cost (u : Fin p.ticks) := ∑ e, p.edits u.val e
  have f : ∑ i : Fin p.ticks, cost i = ∑ i ∈ range p.ticks, ∑ e, p.edits i e :=
    Fin.sum_univ_eq_sum_range (fun i => ∑ e, p.edits i e) _
  rw [← f]
  change (∑ u, cost (a.stamp u)) ≤ _
  rw [← sum_image a.once.injOn]
  exact sum_le_sum_of_subset (subset_univ _)

end
end Route1.TopFeed
