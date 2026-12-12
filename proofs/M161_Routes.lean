import M148_Weights
import M160_Ranked

namespace Route1.Routes

open Weights Finset

noncomputable section

variable {V : Type} {p : ℕ}

-- s f is the indicator of the fundamental cut for f, zero off-tree.
-- An upper bound by *any* supplied tree walk suffices. We never need
-- the converse statement or uniqueness of the path.
def metric (s : Fin p → V → ℝ) (len : Fin p → ℝ) (x y : V) :=
  ∑ f, len f * |s f x - s f y|

theorem triangle (s : Fin p → V → ℝ) (len : Fin p → ℝ)
    (pos : ∀ f, 0 ≤ len f) (x y z : V) :
    metric s len x z ≤ metric s len x y + metric s len y z := by
  unfold metric
  rw [← sum_add_distrib]
  apply sum_le_sum
  intro f _
  rw [← mul_add]
  exact mul_le_mul_of_nonneg_left (abs_sub_le _ _ _) (pos f)

variable (a b : Fin p → V) (tree : Set (Fin p)) (len : Fin p → ℝ)

inductive Walk : V → V → ℝ → Prop
  | stay (v) : Walk v v 0
  | edge (f) (ok : f ∈ tree) : Walk (a f) (b f) (len f)
  | rev {x y t} (path : Walk x y t) : Walk y x t
  | join {x y z t u} (one : Walk x y t) (two : Walk y z u) : Walk x z (t+u)

theorem route (s : Fin p → V → ℝ) (pos : ∀ f, 0 ≤ len f)
    (cut : ∀ f ∈ tree, ∀ j, |s j (a f)-s j (b f)| ≤ if j=f then 1 else 0)
    {x y t} (path : Walk a b tree len x y t) : metric s len x y ≤ t := by
  induction path with
  | stay => simp [metric]
  | edge f ok =>
    have e := sum_le_sum (s := univ) (fun j _ => mul_le_mul_of_nonneg_left
      (cut f ok j) (pos j))
    simpa [metric,mul_ite] using e
  | rev _ ih => simpa only [metric,abs_sub_comm] using ih
  | join _ _ one two => exact (triangle _ _ pos _ _ _).trans (add_le_add one two)

variable (s : Fin p → V → ℝ) (c w : Fin p → ℝ)

def load (j : Fin p) := ∑ f, c f*|s j (a f)-s j (b f)|

def length (j : Fin p) := ((p:ℝ)*w j + ∑ f, w f)/c j

def ratio (j : Fin p) := load a b s c j / c j

theorem swap :
    ∑ j, ((p:ℝ)*w j + ∑ f, w f)*ratio a b s c j =
      ∑ f, c f * metric s (length c w) (a f) (b f) := by
  unfold metric ratio load length
  simp_rw [sum_div,mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro f _
  apply sum_congr rfl
  intro j _
  ring

theorem invoice (d : Fin p → ℝ) (hc : ∀ f, 0 < c f) (hw : ∀ f, 0 ≤ w f)
    (cut : ∀ f ∈ tree, ∀ j, |s j (a f)-s j (b f)| ≤ if j=f then 1 else 0)
    (path : ∀ f, Walk a b tree (length c w) (a f) (b f) (d f)) :
    ∑ j, ((p:ℝ)*w j + ∑ f, w f)*ratio a b s c j ≤ ∑ f, c f*d f := by
  rw [swap]
  have pos (j) : 0 ≤ length c w j :=
    div_nonneg (add_nonneg (mul_nonneg (by positivity) (hw j))
      (sum_nonneg fun i _ => hw i)) (hc j).le
  exact sum_le_sum fun f _ => mul_le_mul_of_nonneg_left
    (route a b tree _ s pos cut (path f)) (hc f).le

-- A row using arbitrary routes, including the walks through a common
-- center assembled by the cone recursion.
structure Row (V : Type) (p : ℕ) (c w : Fin p → ℝ) (A : ℝ) where
  a : Fin p → V
  b : Fin p → V
  tree : Set (Fin p)
  s : Fin p → V → ℝ
  d : Fin p → ℝ
  hc : ∀ f, 0 < c f
  hw : ∀ f, 0 ≤ w f
  cut : ∀ f ∈ tree, ∀ j, |s j (a f)-s j (b f)| ≤ if j=f then 1 else 0
  path : ∀ f, Walk a b tree (length c w) (a f) (b f) (d f)
  bound : ∑ f, c f*d f ≤ A*p*∑ f, w f

variable {A T : ℝ} {c w : Fin p → ℝ} (R : Row V p c w A)

def raw (f : Fin p) := ratio R.a R.b R.s c f

theorem positive (f) : 0 ≤ raw R f := by
  apply div_nonneg _ (R.hc f).le
  exact sum_nonneg fun i _ => mul_nonneg (R.hc i).le (abs_nonneg _)

def truncated (T : ℝ) (f : Fin p) := if T < raw R f then 0 else raw R f

theorem full : ∑ f, ((p:ℝ)*w f + ∑ i, w i)*raw R f ≤ A*p*∑ f, w f :=
  (invoice R.a R.b R.tree R.s c w R.d R.hc R.hw R.cut R.path).trans R.bound

theorem row_bound (hp : 0 < p) (T : ℝ) :
    ∑ f, w f * truncated R T f ≤ A * ∑ f, w f := by
  apply le_of_mul_le_mul_left _ (show 0 < (p:ℝ) by exact_mod_cast hp)
  rw [mul_sum,← mul_assoc,mul_comm (p:ℝ) A]
  apply le_trans _ (full R)
  apply sum_le_sum
  intro f _
  rw [← mul_assoc]
  apply mul_le_mul _ _ _ _
  · exact le_add_of_nonneg_right (sum_nonneg fun i _ => R.hw i)
  · unfold truncated
    split
    · exact positive R f
    · exact le_rfl
  · unfold truncated
    split
    · exact le_rfl
    · exact positive R f
  · exact add_nonneg (mul_nonneg (by positivity) (R.hw f)) (sum_nonneg fun i _ => R.hw i)

theorem exceptions (j : ℕ) (ht : 0 < T) (total : 0 < ∑ f, w f)
    (large : (p:ℝ)*A ≤ j*T) :
    ((univ.filter (fun f => T < raw R f)).card : ℝ) ≤ j := by
  apply Balls.excess _ _ _ _ _ _ total _ large ht
  let E := univ.filter (fun f => T < raw R f)
  have low : ∑ _ ∈ E, T*(∑ i, w i) ≤
      ∑ f, ((p:ℝ)*w f + ∑ i, w i)*raw R f := by
    have nn (f : Fin p) : 0 ≤ (p:ℝ)*w f := mul_nonneg (by positivity) (R.hw f)
    apply le_trans _ (sum_le_sum_of_subset_of_nonneg (subset_univ E)
      (fun f _ _ => mul_nonneg (add_nonneg (nn f) total.le) (positive R f)))
    apply sum_le_sum
    intro f hf
    rw [mul_comm]
    exact mul_le_mul (le_add_of_nonneg_left (nn f)) (mem_filter.mp hf).2.le ht.le
      (add_nonneg (nn f) total.le)
  rw [sum_const,nsmul_eq_mul,← mul_assoc] at low
  rw [mul_comm (p:ℝ) A]
  exact low.trans (full R)

def rounds {k : ℕ} (W : ℕ → Fin p → ℝ) (rows : ∀ i : Fin k, Row V p c (W i.val) A)
    (hp : 0 < p) (hk : 0 < k) (ht : 0 < T) (start : ∀ f, W 0 f = T)
    (lo : ∀ i : Fin k, ∀ f,
      W i.val f + W i.val f*truncated (rows i) T f/T ≤ W (i.val+1) f)
    (hi : ∀ i : Fin k, ∀ f,
      W (i.val+1) f ≤ W i.val f + W i.val f*truncated (rows i) T f/T + 1)
    (long : T*Real.log p ≤ (k:ℝ)*A) : Rounds p k T A where
  w := W
  z := fun i => truncated (rows i) T
  positive := ht
  count := hk
  start := start
  row := fun i => row_bound (rows i) hp T
  range := by
    intro i f
    simp only [truncated]
    split
    · exact ⟨le_rfl,ht.le⟩
    · exact ⟨positive _ _,le_of_not_gt (by assumption)⟩
  lo := lo
  hi := hi
  long := long

theorem priced (D H r : ℝ) (a b : Fin p → V) (s : Fin p → V → ℝ)
    (tree : Set (Fin p)) (d : Fin p → ℝ) (hc : ∀ f, 0 < c f) (hw : ∀ f, 0 ≤ w f)
    (cut : ∀ f ∈ tree, ∀ j, |s j (a f)-s j (b f)| ≤ if j=f then 1 else 0)
    (path : ∀ f, Walk a b tree (length c w) (a f) (b f) (d f))
    (bound : ∑ f, c f*d f ≤ Ranked.price D H D r (4*p*∑ f, w f)) :
    ∑ j, ((p:ℝ)*w j + ∑ f, w f)*ratio a b s c j ≤
      (48*D+256*D*H*(D+r))*p*∑ f, w f := by
  rw [Ranked.root] at bound
  exact (invoice a b tree s c w d hc hw cut path).trans bound

end
end Route1.Routes
