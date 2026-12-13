import Mathlib.Tactic

namespace Route1.Coarea

noncomputable section
open Classical

variable {V E : Type}

def ind (S : Set V) (v : V) : ℝ := if v ∈ S then 1 else 0

def tv [Fintype E] (a b : E → V) (w : E → ℝ) (x : V → ℝ) :=
  ∑ e, w e * |x (a e) - x (b e)|

def dot [Fintype V] (g x : V → ℝ) := ∑ v, g v * x v

-- Raise just the smallest level to the second smallest. Both signed
-- differences and their absolute values have exact decompositions.
theorem extend [Fintype V] (P : (V → ℝ) → Prop)
    (const : ∀ a : ℝ, P (fun _ => a))
    (cut : ∀ S : Set V, P (ind S))
    (step : ∀ x y : V → ℝ, ∀ S : Set V, ∀ t : ℝ, 0 ≤ t →
      (∀ v, x v = y v - t * ind S v) →
      (∀ u v, |x u - x v| = |y u - y v| + t * |ind S u - ind S v|) →
      P y → P (ind S) → P x) (x : V → ℝ) : P x := by
  suffices ∀ s : Finset ℝ, ∀ f : V → ℝ, (∀ v, f v ∈ s) → P f from
    this (Finset.univ.image x) x (fun v => Finset.mem_image_of_mem x (Finset.mem_univ v))
  intro s
  induction s using Finset.strongInductionOn with
  | _ s ih =>
    intro f hf
    by_cases ne : s.Nonempty
    · let a := s.min' ne
      have ha : a ∈ s := Finset.min'_mem _ _
      by_cases he : (s.erase a).Nonempty
      · let b := (s.erase a).min' he
        have hb : b ∈ s.erase a := Finset.min'_mem _ _
        have le : a ≤ b := Finset.min'_le _ _ (Finset.mem_of_mem_erase hb)
        let S := {v | f v = a}
        let y := fun v => if f v = a then b else f v
        have hy : ∀ v, y v ∈ s.erase a := by
          intro v
          unfold y
          split
          · exact hb
          · exact Finset.mem_erase.mpr ⟨by assumption, hf v⟩
        have high (v) (hv : f v ≠ a) : b ≤ f v :=
          Finset.min'_le _ _ (Finset.mem_erase.mpr ⟨hv,hf v⟩)
        refine step f y S (b-a) (sub_nonneg.mpr le) ?_ ?_
          (ih _ (Finset.erase_ssubset ha) y hy) (cut S)
        · intro v
          by_cases h : f v = a <;> simp [S,y,ind,h]
        · intro u v
          by_cases hu : f u = a
          · by_cases hv : f v = a
            · simp [S,y,ind,hu,hv]
            · have h := high v hv
              simp [S,y,ind,hu,hv,abs_of_nonpos (sub_nonpos.mpr (le.trans h)),
                abs_of_nonpos (sub_nonpos.mpr h)]
          · by_cases hv : f v = a
            · have h := high u hu
              simp [S,y,ind,hu,hv,abs_of_nonneg (sub_nonneg.mpr (le.trans h)),
                abs_of_nonneg (sub_nonneg.mpr h)]
            · simp [S,y,ind,hu,hv]
      · have eq : f = fun _ => a := by
          funext v
          by_contra h
          exact he ⟨f v, Finset.mem_erase.mpr ⟨h, hf v⟩⟩
        rw [eq]
        exact const a
    · have eq : f = fun _ => 0 := by
        funext v
        exact (ne ⟨_,hf v⟩).elim
      rw [eq]
      exact const 0

theorem split_tv [Fintype E] (a b : E → V) (w : E → ℝ)
    (x y z : V → ℝ) (t : ℝ)
    (h : ∀ u v, |x u - x v| = |y u - y v| + t * |z u - z v|) :
    tv a b w x = tv a b w y + t * tv a b w z := by
  unfold tv
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [h]
  ring

theorem dual [Fintype V] [Fintype E] (p : V → V) (g : V → ℝ)
    (a b : E → V) (w : E → ℝ) (J K : ℝ)
    (test : ∀ S : Set V, |J * dot g (ind S ∘ p)| ≤ K * tv a b w (ind S ∘ p))
    (x : V → ℝ) : |J * dot g (x ∘ p)| ≤ K * tv a b w (x ∘ p) := by
  refine extend (fun z => |J * dot g (z ∘ p)| ≤ K * tv a b w (z ∘ p)) ?_ test ?_ x
  · intro d
    have h := test Set.univ
    simp [ind,tv,dot,Function.comp_def] at h
    simp [tv,dot,Function.comp_def, ← Finset.sum_mul, ← mul_assoc,h]
  · intro x y S t ht hx hv hy hs
    have hd : J * dot g (x ∘ p) =
        J * dot g (y ∘ p) - t * (J * dot g (ind S ∘ p)) := by
      unfold dot
      simp only [Function.comp_apply, Finset.mul_sum, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl
      intro v _
      rw [hx]
      ring
    have he := split_tv a b w (x ∘ p) (y ∘ p) (ind S ∘ p) t
      (fun u v => hv (p u) (p v))
    rw [hd, he]
    apply le_trans (abs_sub _ _)
    rw [abs_mul t, abs_of_nonneg ht]
    linarith [mul_le_mul_of_nonneg_left hs ht]

theorem comparison [Fintype V] [Fintype E] {F : Type} [Fintype F]
    (a b : E → V) (w : E → ℝ) (c d : F → V) (u : F → ℝ) (K : ℝ)
    (test : ∀ S : Set V, tv a b w (ind S) ≤ K * tv c d u (ind S))
    (x : V → ℝ) : tv a b w x ≤ K * tv c d u x := by
  refine extend (fun z => tv a b w z ≤ K * tv c d u z) ?_ test ?_ x
  · intro l
    simp [tv]
  · intro x y S t ht _ hv hy hs
    rw [split_tv a b w x y (ind S) t hv, split_tv c d u x y (ind S) t hv]
    linarith [mul_le_mul_of_nonneg_left hs ht]

end
end Route1.Coarea
