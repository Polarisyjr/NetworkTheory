import M254_SpanCut

namespace Route1.CutBasis
open Classical Finset Isolation Fibers Coarea Terminal SpanCut
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}
variable {a b : E → V} {f : E → ℝ} {d : V → ℝ} {c : E → ℝ} {x : Seed E r}

def balanced (d : V → ℝ) := ∑ v, d v = 0
def separate (d : V → ℝ) := ∀ (S : Set V) (u v : V), u ∈ S → v ∉ S → dot d (ind S) ≠ 0

structure Basis (a b : E → V) (T : Finset E) where
  side : E → Set V
  slot : ∀ j ∈ T, ∀ e ∈ T, diff a b (ind (side j)) e = if e=j then 1 else 0
  connected : ∀ y, (∀ e ∈ T, diff a b y e = 0) → ∀ u v, y u = y v

def support (f : E → ℝ) := univ.filter fun e => 0 < f e

theorem restrictSum (w : E → ℝ) (pos : ∀ j, 0 ≤ f j) :
    pair f w = ∑ j ∈ support f, f j*w j := by
  symm
  refine sum_subset (subset_univ _) ?_
  intro i _ h
  simp [support] at h
  rw [le_antisymm h (pos i),zero_mul]

def derive (opt : optimal (TransportTie.feasible a b d) c x f)
    (no : tie (TransportTie.feasible a b d) c x ≠ 1)
    (sep : separate d) : Basis a b (support f) where
  side := reach a b f
  slot := fun _ hj _ he => cut a b opt no (mem_filter.mp hj).2 (mem_filter.mp he).2
  connected := by
    intro y hy u v
    by_contra ne
    let S := {w | y w = y u}
    apply sep S u v rfl (Ne.symm ne)
    rw [← opt.1.2,adjoint]
    change pair f (diff a b (ind S)) = 0
    rw [restrictSum _ opt.1.1]
    apply sum_eq_zero
    intro j hj
    have eq := sub_eq_zero.mp (hy j hj)
    simp [diff,ind,S,eq]

variable {T : Finset E} (B : Basis a b T)

def lift (w : E → ℝ) (v) := ∑ j ∈ T, w j*ind (B.side j) v
def coord (d : V → ℝ) (j) := if j ∈ T then dot d (ind (B.side j)) else 0
def price (w : E → ℝ) (e) := w e-diff a b (lift B w) e

omit [Fintype V] [Fintype E] in
theorem tight (w : E → ℝ) (e) (he : e ∈ T) : diff a b (lift B w) e = w e := by
  unfold diff lift
  rw [← sum_sub_distrib]
  simp_rw [← mul_sub]
  change (∑ j ∈ T, w j*diff a b (ind (B.side j)) e) = _
  rw [sum_congr rfl (g := fun j => w j*(if e=j then 1 else 0))
    (fun j h => by rw [B.slot j h e he])]
  simp [mul_ite,he]

omit [Fintype V] [Fintype E] in
theorem integrate (y : V → ℝ) (u v) :
    lift B (diff a b y) u-lift B (diff a b y) v = y u-y v := by
  have t := B.connected (fun j => lift B (diff a b y) j-y j) (by
    intro j hj
    have z := tight B (diff a b y) j hj
    simp only [diff] at z ⊢
    linarith only [z]) u v
  linarith only [t]

theorem flow (h : balanced d) : net a b (coord B d) = d := by
  apply extNet
  intro y
  have eq : pair (coord B d) (diff a b y) = dot d (lift B (diff a b y)) := by
    unfold pair coord dot lift
    simp only [ite_mul,zero_mul,← sum_filter,mul_sum]
    rw [sum_comm]
    simp [mul_sum,sum_mul,mul_assoc,mul_left_comm,mul_comm]
  rw [eq]
  apply sub_eq_zero.mp
  unfold dot
  rw [← sum_sub_distrib]
  by_cases hv : Nonempty V
  · obtain ⟨v⟩ := hv
    let t := lift B (diff a b y) v-y v
    have same (u) : lift B (diff a b y) u-y u = t := by
      unfold t
      linarith only [integrate B y u v]
    simp_rw [← mul_sub,same,← sum_mul,show ∑ v, d v = 0 from h,zero_mul]
  haveI := not_nonempty_iff.mp hv
  simp

theorem recover (B : Basis a b (support f)) (nf : ∀ j, 0 ≤ f j) (nd : net a b f = d) :
    coord B d = f := by
  funext j
  unfold coord
  split
  next hj =>
    rw [← nd,adjoint]
    change pair f (diff a b (ind (B.side j))) = _
    rw [restrictSum _ nf,sum_eq_single_of_mem j hj]
    · rw [B.slot j hj j hj,if_pos rfl,mul_one]
    exact fun i hi ne => by rw [B.slot j hj i hi,if_neg ne,mul_zero]
  next hj =>
    simp [support] at hj
    exact le_antisymm (nf j) hj

end
end Route1.CutBasis
