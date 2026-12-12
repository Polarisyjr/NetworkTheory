import M232_Drift
import M164_Selector

namespace Route1.StableLayer
open Classical Coarea ParentCuts Forest Quiet Bank Selector Terminal Drift
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {p : ℕ} {a b : Fin p → V}

variable (T U : Parent a b) (c : Fin p → ℝ)
def price (f : Fin p) := 2*Routes.load a b (indicator T) c f
def width (v : V) := tv a b c (ind (side T.F v))
def score (g : V → ℝ) (J : ℝ) (v : V) := J*dot g (ind (side T.F v))

-- L may be a singleton off the spine. f can be the static root.
def QuietAt (g : V → ℝ) (J : ℝ) (k : V) :=
  ∃ e f s, Paths.Pair T.F U.F k e f s ∧
    T.id e = U.id k ∧ width T c f ≤ width T c e ∧
    ∃ L : Set V, ∃ i j, e ∈ L ∧
      Summary L (score T g J) (fun v => 2*width T c v) i j ∧
      value (score T g J) (fun v => 2*width T c v) (score T g J f)
        (best (score T g J) (fun v => 2*width T c v) i j (score T g J f)) ≤ 0

theorem local_test (tag : Priced (price T c) U) (g now : V → ℝ) (J : ℝ)
    (still : ∀ v, U.F.par v ≠ v → g v = now v)
    (k : V) (h : U.F.par k ≠ k) (q : QuietAt T U c g J k) :
    (∃ e f s, Paths.Pair T.F U.F k e f s ∧
      width T c f ≤ width T c e ∧ 2*width T c e = U.F.price k) ∧
    |J*dot now (ind (side U.F k))| ≤ U.F.price k := by
  obtain ⟨e,f,s,pair,same,le,L,i,j,mem,info,no⟩ := q
  have live : T.F.par e ≠ e := by
    rcases pair.orient with ⟨rfl,u,_⟩|⟨rfl,u,_⟩
    · rwa [u]
    rw [u]
    exact Ne.symm h
  have eq : 2*width T c e = U.F.price k := by
    rw [tag k h,← same,price,Routes.load,slot T e live]
    rfl
  refine ⟨⟨e,f,s,pair,le,eq⟩,?_⟩
  have low := ((extremum info (score T g J f)).2 e mem).trans no
  have z := margin pair g now J still (fun v => 2*width T c v) eq
  apply sub_nonpos.mp
  rw [← z]
  exact low

theorem prefix_step (I : Input V E) {s π y} (anc : Prefix I s π y)
    (A : Parent a b) (x : V → ℝ) (u : ℝ) (cell : Cell)
    (init : loss A.F x = cell.h) (path : Trail (price T c) A x U I.x u)
    (pos : ∀ f, 0 ≤ c f)
    (old : V → V) (w : E → ℝ) (R : Set V)
    (roots : ∀ v ∈ R, U.F.par v = v) (covered : Snapshot.Protected old π R)
    (edited : ∀ i, w i ≠ I.w i → π (I.a i) ∈ R ∧ π (I.b i) ∈ R)
    (dom : ∀ S : Set V, tv I.a I.b w (ind S ∘ old) ≤ tv a b c (ind S))
    (g : V → ℝ) (still : ∀ v, U.F.par v ≠ v → g v = collect π I.g 1 v)
    (q : ∀ v, U.F.par v ≠ v → QuietAt T U c g I.J v) :
    Prefix I (cell::s) (U.F.root ∘ π) (y+u) := by
  have nonneg (f) : 0 ≤ price T c f :=
    mul_nonneg (by norm_num) (Finset.sum_nonneg fun j _ =>
      mul_nonneg (pos j) (abs_nonneg _))
  obtain ⟨tag,h⟩ := bound _ _ _ nonneg path
  rw [init] at h
  have info := fun v hv => local_test T U c tag g (collect π I.g 1) I.J still v hv (q v hv)
  have frozen := Prices.freeze U.F I.a I.b I.w π old w R roots covered edited
    a b c pos dom (Paths.representation (T := T.F) a b c (fun k hk => (info k hk).1))
  apply Prefix.step anc U.F frozen cell u h
  intro k
  by_cases fixed : U.F.par k = k
  · simp [dot,side,ind,fixed,U.F.free k fixed]
  have t := (info k fixed).2
  rwa [projected,one_mul] at t

-- With no installed edges, later new names remain isolated roots.
theorem isolated (I : Input V E) {s π y} (anc : Prefix I s π y)
    (F : Layer V) (fixed : ∀ v, F.par v = v) (cell : Cell) :
    Prefix I (cell::s) (F.root ∘ π) y := by
  have frozen : Frozen F I.a I.b I.w π :=
    ⟨π,I.w,Set.univ,fun v _ => fixed v,fun _ _ => ⟨trivial,trivial⟩,
      fun _ _ => ⟨trivial,trivial⟩,fun k => by
        simp [Snapshot.width,side,fixed,F.free k (fixed k)]⟩
  rw [← add_zero y]
  apply Prefix.step anc F frozen cell 0
  · simpa [loss,tv,fixed] using cell.h0
  intro k
  simp [dot,ind,side,fixed,F.free k (fixed k)]

end
end Route1.StableLayer
