import M245_TransportTie

namespace Route1.SpanCut
open Classical Finset Isolation Fibers Coarea Terminal
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}
variable (a b : E → V)

def diff (y : V → ℝ) (j : E) := y (a j)-y (b j)
def pair (f w : E → ℝ) := ∑ j, f j*w j
def pay (c : E → ℝ) (x : Seed E r) (j : E) := c j + ((x j).val:ℝ) + 1

theorem extNet (f : E → ℝ) (d : V → ℝ)
    (test : ∀ y, pair f (diff a b y) = dot d y) : net a b f = d := by
  funext v
  have t := test (ind {v})
  change (∑ j, f j*(ind {v} (a j)-ind {v} (b j))) = _ at t
  rw [← adjoint] at t
  simpa [dot,ind] using t

variable {a b} {f : E → ℝ} {d : V → ℝ} {c : E → ℝ} {x : Seed E r}

theorem rigid (opt : optimal (TransportTie.feasible a b d) c x f)
    (no : tie (TransportTie.feasible a b d) c x ≠ 1)
    (q : E → ℝ) (zero : ∀ y, pair q (diff a b y) = 0)
    (supp : ∀ j, q j ≠ 0 → 0 < f j) (e : E) : q e = 0 := by
  by_contra hn
  let S := univ.filter fun j => q j ≠ 0
  let rate := fun j => f j/|q j|
  obtain ⟨i,hi,small⟩ := exists_min_image S rate
    (show S.Nonempty from ⟨e,mem_filter.mpr ⟨mem_univ _,hn⟩⟩)
  have nz := (mem_filter.mp hi).2
  let t := rate i
  have pos : 0 < t := div_pos (supp _ nz) (abs_pos.mpr nz)
  have bound (j) : |t*q j| ≤ f j := by
    rw [abs_mul,abs_of_pos pos]
    by_cases h : q j = 0
    · simpa [h] using opt.1.1 j
    exact (le_div_iff₀ (abs_pos.mpr h)).mp (small j (mem_filter.mpr ⟨mem_univ _,h⟩))
  let g (u : ℝ) (j) := f j+u*q j
  have line (u : ℝ) (w) : pair (g u) w = pair f w + u*pair q w := by
    simp [pair,g,add_mul,mul_assoc,sum_add_distrib,mul_sum]
  have ok (u : ℝ) (h : u = t ∨ u = -t) : g u ∈ TransportTie.feasible a b d := by
    constructor
    · intro j
      have z := abs_le.mp (bound j)
      unfold g
      rcases h with rfl|rfl <;> linarith
    apply extNet
    intro y
    rw [line,zero,mul_zero,add_zero,← opt.1.2,adjoint]
    rfl
  have bill (u) : cost c x (g u) = cost c x f+u*pair q (pay c x) := by
    simpa only [cost,pair,pay,mul_comm (g u _),mul_comm (f _)] using line u (pay c x)
  have plus := ok t (.inl rfl)
  have lo := opt.2 _ (ok (-t) (.inr rfl))
  rw [bill] at lo
  have win : optimal (TransportTie.feasible a b d) c x (g t) :=
    ⟨plus,fun z hz => by rw [bill]; linarith only [lo,opt.2 z hz]⟩
  have eq := congrFun (TransportTie.unique a b d c x no opt win) e
  unfold g at eq
  exact (mul_ne_zero pos.ne' hn) (by linarith)

variable (a b)
def reach (f : E → ℝ) (e : E) (v : V) :=
  ∃ q : E → ℝ, (∀ j, q j ≠ 0 → 0 < f j ∧ j ≠ e) ∧
    ∀ y, pair q (diff a b y) = y (a e)-y v

omit [Fintype V] in
theorem step {e j : E} (hf : 0 < f j) (ne : j ≠ e) :
    reach a b f e (a j) ↔ reach a b f e (b j) := by
  have go (u v : V) (s : ℝ) (eq : ∀ y, s*diff a b y j = y u-y v)
      (h : reach a b f e u) : reach a b f e v := by
    obtain ⟨q,supp,test⟩ := h
    refine ⟨fun k => q k + if k=j then s else 0,?_,?_⟩
    · intro k nz
      by_cases l : k=j
      · subst k; exact ⟨hf,ne⟩
      exact supp k (by simpa [l] using nz)
    intro y
    simp only [pair,add_mul,sum_add_distrib,ite_mul,zero_mul]
    rw [sum_ite_eq' _ j,if_pos (mem_univ j),eq]
    change pair q _ + _ = _
    rw [test]
    ring
  exact ⟨go _ _ 1 (by simp [diff]),go _ _ (-1) (by simp [diff])⟩

theorem cut (opt : optimal (TransportTie.feasible a b d) c x f)
    (no : tie (TransportTie.feasible a b d) c x ≠ 1)
    {e : E} (he : 0 < f e) {j : E} (hj : 0 < f j) :
    diff a b (ind (reach a b f e)) j = if j=e then 1 else 0 := by
  by_cases h : j=e
  · subst j
    have l : reach a b f e (a e) := ⟨fun _ => 0,by simp,by simp [pair]⟩
    have r : ¬ reach a b f e (b e) := by
      rintro ⟨q,supp,test⟩
      have z : q e = 0 := by by_contra u; exact (supp e u).2 rfl
      have bad := rigid opt no (fun k => q k - if k=e then 1 else 0) (by
        intro y
        simp only [pair,sub_mul,sum_sub_distrib,ite_mul,zero_mul,one_mul]
        rw [sum_ite_eq' _ e,if_pos (mem_univ e)]
        exact sub_eq_zero.mpr (test y)) (by
          intro k hk
          by_cases w : k=e
          · exact w.symm ▸ he
          exact (supp k (by simpa [w] using hk)).1) e
      simp [z] at bad
    simp [diff,ind,Set.mem_def,l,r]
  simp [diff,ind,Set.mem_def,step a b hj h,h]

end
end Route1.SpanCut
