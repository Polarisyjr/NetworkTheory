import M110_Closure
import M122_Snapshot
import M144_Coarea

namespace Route1.Forest

open Coarea
noncomputable section
open Classical

variable {V E : Type}

-- Extend the layer to all physical names by making absent names isolated.
structure Layer (V : Type) where
  par : V → V
  root : V → V
  level : V → ℕ
  price : V → ℝ
  descend : ∀ v, par v ≠ v → level (par v) < level v
  keep : ∀ v, root (par v) = root v
  fixed : ∀ v, par v = v → root v = v
  free : ∀ v, par v = v → price v = 0

def side (F : Layer V) (k : V) : Set V :=
  {v | F.par k ≠ k ∧ ∃ n : ℕ, F.par^[n] v = k}

theorem down (F : Layer V) (v : V) (n : ℕ) :
    F.level (F.par^[n] v) ≤ F.level v := by
  induction n with
  | zero => exact le_rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply']
    by_cases h : F.par (F.par^[n] v) = F.par^[n] v
    · rwa [h]
    exact (F.descend _ h).le.trans ih

theorem avoid (F : Layer V) {v : V} (h : F.par v = v) (k : V) :
    v ∉ side F k := by
  rintro ⟨ne,n,rfl⟩
  rw [Function.iterate_fixed h] at ne
  exact ne h

theorem split_side (F : Layer V) (k v : V) (hv : F.par v ≠ v) :
    ind (side F k) v = (if k = v then 1 else 0) + ind (side F k) (F.par v) := by
  by_cases eq : k = v
  · subst k
    have a : v ∈ side F v := ⟨hv,0,rfl⟩
    have b : F.par v ∉ side F v := by
      rintro ⟨_,n,h⟩
      have u := down F (F.par v) n
      rw [h] at u
      exact not_le_of_gt (F.descend v hv) u
    simp [ind,a,b]
  have h : v ∈ side F k ↔ F.par v ∈ side F k := by
    constructor
    · rintro ⟨ne,_|n,w⟩
      · exact (eq w.symm).elim
      · exact ⟨ne,n,by rwa [Function.iterate_succ_apply] at w⟩
    · rintro ⟨ne,n,w⟩
      exact ⟨ne,n+1,by rwa [Function.iterate_succ_apply]⟩
  simp [ind,h,eq]

theorem basis [Fintype V] (F : Layer V) (x : V → ℝ) (v : V) :
    x v - x (F.root v) =
      ∑ k, ind (side F k) v * (x k - x (F.par k)) := by
  suffices ∀ n : ℕ, ∀ u, F.level u ≤ n → x u - x (F.root u) =
      ∑ k, ind (side F k) u * (x k - x (F.par k)) from this (F.level v) v le_rfl
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro u hu
    by_cases h : F.par u = u
    · simp [F.fixed u h, ind, avoid F h]
    have prior := ih _ (lt_of_lt_of_le (F.descend u h) hu) (F.par u) le_rfl
    rw [F.keep] at prior
    simp_rw [fun k => split_side F k u h, add_mul, Finset.sum_add_distrib]
    rw [← prior]
    simp only [ite_mul, one_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_univ, if_true]
    ring

theorem cut_width [Fintype E] (p : V → V) (S : Set V)
    (a b : E → V) (w : E → ℝ) :
    tv a b w (ind S ∘ p) = Snapshot.width a b w p S := by
  unfold tv Snapshot.width
  apply Finset.sum_congr rfl
  intro e _
  by_cases ha : p (a e) ∈ S <;> by_cases hb : p (b e) ∈ S <;> simp [ind,ha,hb]

-- old is the projection on the installation date. No cap on the size of
-- a later intermediate sparsifier edit batch is needed for this inference.
structure Frozen [Fintype E] (F : Layer V) (a b : E → V) (w : E → ℝ)
    (p : V → V) where
  old : V → V
  init : E → ℝ
  R : Set V
  roots : ∀ v ∈ R, F.par v = v
  covered : Snapshot.Protected old p R
  edited : ∀ e, init e ≠ w e → p (a e) ∈ R ∧ p (b e) ∈ R
  cost : ∀ k, Snapshot.width a b init old (side F k) ≤ F.price k

variable [Fintype V] [Fintype E]

def loss (F : Layer V) (x : V → ℝ) :=
  tv id F.par F.price x

omit [Fintype V] in
theorem current (F : Layer V) (a b : E → V) (w : E → ℝ) (p : V → V)
    (f : Frozen F a b w p) (k : V) :
    tv a b w (ind (side F k) ∘ p) ≤ F.price k := by
  rw [cut_width, ← Snapshot.frozen f.old p f.R f.covered (side F k)
    (fun v hv => avoid F (f.roots v hv) k) a b f.init w f.edited]
  exact f.cost k

theorem load (F : Layer V) (a b : E → V) (w : E → ℝ) (p : V → V)
    (f : Frozen F a b w p) (hw : ∀ e, 0 ≤ w e) (x : V → ℝ) :
    tv a b w (x ∘ F.root ∘ p) ≤ tv a b w (x ∘ p) + loss F x :=
  Closure.quotient (x ∘ p) (x ∘ F.root ∘ p) (fun v k => ind (side F k) (p v))
    (fun k => x k - x (F.par k)) F.price a b w hw
    (fun v => basis F x (p v)) (current F a b w p f)

omit [Fintype E] in
theorem score (F : Layer V) (p : V → V) (g : V → ℝ) (J : ℝ)
    (test : ∀ k, |J * dot g (ind (side F k) ∘ p)| ≤ F.price k) (x : V → ℝ) :
    J * dot g (x ∘ p) - J * dot g (x ∘ F.root ∘ p) ≤ loss F x :=
  Closure.gain g (x ∘ p) (x ∘ F.root ∘ p) (fun v k => ind (side F k) (p v))
    (fun k => x k - x (F.par k)) F.price J (fun v => basis F x (p v)) test

end
end Route1.Forest
