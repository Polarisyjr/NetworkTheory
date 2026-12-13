import M248_Cutoff

namespace Route1.FlatLaw
open Classical Finset Bank
noncomputable section
variable {A B U : Type}

def list [Fintype U] (p : U → ℝ) (pos : ∀ i, 0 ≤ p i) (tot : ∑ i, p i = 1)
    (f : U → A) : Law A where
  n := Fintype.card U
  w i := p ((Fintype.equivFin U).symm i)
  x i := f ((Fintype.equivFin U).symm i)
  pos _ := pos _
  total := ((Fintype.equivFin U).symm.sum_comp p).trans tot

theorem sum [Fintype U] (p : U → ℝ) (pos : ∀ i, 0 ≤ p i) (tot : ∑ i, p i = 1)
    (f : U → A) (g : A → ℝ) :
    Bank.expect (list p pos tot f) g = ∑ i, p i*g (f i) :=
  (Fintype.equivFin U).symm.sum_comp (fun i => p i*g (f i))

def pure (x : A) : Law A :=
  list (fun _ : Unit => 1) (by simp) (by simp) (fun _ => x)

theorem point (x : A) (g : A → ℝ) : Bank.expect (pure x) g = g x := by
  simp [pure,sum]

variable (L : Law A) (K : A → Law B)
abbrev Pair := (i : Fin L.n) × Fin (K (L.x i)).n

def joint (x : Pair L K) := L.w x.1 * (K (L.x x.1)).w x.2

theorem mass : ∑ x, joint L K x = 1 := by
  refine (Finset.sum_sigma univ (fun _ => univ) (joint L K)).trans ?_
  simp only [joint,← mul_sum,Law.total,mul_one]

def bind : Law B :=
  list (joint L K) (fun _ => mul_nonneg (L.pos _) ((K _).pos _)) (mass L K)
    (fun x => (K (L.x x.1)).x x.2)

theorem nested (g : B → ℝ) :
    Bank.expect (bind L K) g = Bank.expect L (fun x => Bank.expect (K x) g) := by
  rw [bind,sum]
  refine (Finset.sum_sigma univ (fun _ => univ) (fun i : Pair L K => joint L K i * g ((K (L.x i.1)).x i.2))).trans ?_
  simp only [joint,Bank.expect,mul_sum,mul_assoc]

end
end Route1.FlatLaw
