import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Card
import Mathlib.Logic.Relation
import Mathlib.Tactic

namespace Route1.Grafting

lemma parent_transGen_depth_lt {V : Type*} {par : V → V → Prop} {depth : V → ℕ}
    (hdec : ∀ x y, par x y → depth y < depth x) {u v : V}
    (hchain : Relation.TransGen par u v) : depth v < depth u := by
  induction hchain with
  | single h => exact hdec _ _ h
  | tail _ hstep ih => exact Nat.lt_trans (hdec _ _ hstep) ih

theorem no_ancestor_path_under_depth_guard
    {V : Type*} {par : V → V → Prop} {depth : V → ℕ}
    (hdec : ∀ x y, par x y → depth y < depth x)
    {w_prev w_curr : V} (hguard : depth w_prev + 1 < depth w_curr) :
    ¬ Relation.TransGen par w_prev w_curr ∧
    w_prev ≠ w_curr ∧
    depth w_prev + 1 < depth w_curr := by
  refine ⟨?_, ?_, hguard⟩
  · intro hanc
    have hlt : depth w_curr < depth w_prev := parent_transGen_depth_lt hdec hanc
    omega
  · intro heq
    rw [heq] at hguard
    omega

theorem double_broom_pigeonhole_untouched_tails
    {k q : ℕ} (hkq : k < q) (e : Fin k → Fin q × Fin q) :
    (∃ i_star : Fin q, ∀ j : Fin k, (e j).1 ≠ i_star) ∧
    (∃ j_star : Fin q, ∀ j : Fin k, (e j).2 ≠ j_star) := by
  constructor
  · let S1 : Finset (Fin q) := Finset.univ.image (fun j : Fin k => (e j).1)
    have hcard : S1.card < Fintype.card (Fin q) := by
      have h1 : S1.card ≤ (Finset.univ : Finset (Fin k)).card := Finset.card_image_le
      simp only [Finset.card_univ, Fintype.card_fin] at h1 ⊢
      omega
    have hne : (Finset.univ \ S1).Nonempty := by
      rw [Finset.nonempty_iff_ne_empty]
      intro hemp
      have hsub : (Finset.univ : Finset (Fin q)) ⊆ S1 := Finset.sdiff_eq_empty_iff_subset.mp hemp
      have hle : (Finset.univ : Finset (Fin q)).card ≤ S1.card := Finset.card_le_card hsub
      simp only [Finset.card_univ] at hle
      omega
    rcases hne with ⟨i_star, hi⟩
    rw [Finset.mem_sdiff] at hi
    refine ⟨i_star, ?_⟩
    intro j hj
    apply hi.2
    exact Finset.mem_image.mpr ⟨j, Finset.mem_univ j, hj⟩
  · let S2 : Finset (Fin q) := Finset.univ.image (fun j : Fin k => (e j).2)
    have hcard : S2.card < Fintype.card (Fin q) := by
      have h1 : S2.card ≤ (Finset.univ : Finset (Fin k)).card := Finset.card_image_le
      simp only [Finset.card_univ, Fintype.card_fin] at h1 ⊢
      omega
    have hne : (Finset.univ \ S2).Nonempty := by
      rw [Finset.nonempty_iff_ne_empty]
      intro hemp
      have hsub : (Finset.univ : Finset (Fin q)) ⊆ S2 := Finset.sdiff_eq_empty_iff_subset.mp hemp
      have hle : (Finset.univ : Finset (Fin q)).card ≤ S2.card := Finset.card_le_card hsub
      simp only [Finset.card_univ] at hle
      omega
    rcases hne with ⟨j_star, hj⟩
    rw [Finset.mem_sdiff] at hj
    refine ⟨j_star, ?_⟩
    intro j hjj
    apply hj.2
    exact Finset.mem_image.mpr ⟨j, Finset.mem_univ j, hjj⟩

end Route1.Grafting
