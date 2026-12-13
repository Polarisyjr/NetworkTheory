import M258_Prior
import M101_Tight

namespace Route1.Demand
open Classical Finset Coarea SpanCut CutBasis Terminal
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E]
variable {a b : E → V} {f : E → ℝ} {d : V → ℝ}
variable (o : V) (p : V → ℤ)

def raw (p : V → ℤ) (v) := (p v:ℝ)
def shift (v : V) := (Fintype.card V:ℝ)*raw p v + 1 - if v=o then (Fintype.card V:ℝ) else 0

theorem subset (S : Set V) (u v : V) (hu : u ∈ S) (hv : v ∉ S) :
    ∃ z t : ℤ, dot (raw p) (ind S) = z ∧
      dot (shift o p) (ind S) = ((Fintype.card V:ℤ)*z+t:ℤ) ∧
      |t| < (Fintype.card V:ℤ) ∧ t ≠ 0 := by
  let U := univ.filter fun i => i ∈ S
  have pos : 0 < U.card := card_pos.mpr ⟨u,mem_filter.mpr ⟨mem_univ _,hu⟩⟩
  have lt : U.card < Fintype.card V := by
    rw [← card_univ]
    exact card_lt_card ⟨subset_univ _,fun h => hv (mem_filter.mp (h (mem_univ v))).2⟩
  refine ⟨∑ i ∈ U, p i,(U.card:ℤ)-(if o ∈ S then (Fintype.card V:ℤ) else 0),?_,?_,?_⟩
  · simp [dot,raw,ind,mul_ite,← sum_filter,U]
  · unfold dot shift raw ind
    simp only [mul_ite,mul_one,mul_zero,← sum_filter]
    change ∑ i ∈ U, _ = _
    rw [sum_sub_distrib,sum_add_distrib,← mul_sum,sum_ite_eq']
    simp [U,add_sub_assoc]
  rw [abs_lt]
  split <;> omega

theorem sep : separate (shift o p) := by
  intro S u v hu hv
  obtain ⟨z,t,_,eq,lt,ne⟩ := subset o p S u v hu hv
  rw [abs_lt] at lt
  rw [eq]
  have hn : 0 < (Fintype.card V:ℤ) := by omega
  have h : (Fintype.card V:ℤ)*z+t ≠ 0 := by
    by_cases ht : 0 < t
    · exact Tight.balance _ _ _ hn ht (by omega)
    have k := Tight.balance _ (-z) (-t) hn (by omega) (by omega)
    intro w
    apply k
    linarith
  exact_mod_cast h

theorem unshift (B : Basis a b (support f)) (nf : ∀ j, 0 ≤ f j)
    (nd : net a b f = shift o p) :
    (∀ j ∈ support f, 1 ≤ f j) ∧
    (∀ j, 0 ≤ coord B (raw p) j ∧ ∃ z : ℤ, coord B (raw p) j = z) := by
  have both (j) (hj : j ∈ support f) :
      1 ≤ f j ∧ 0 ≤ coord B (raw p) j ∧ ∃ z : ℤ, coord B (raw p) j = z := by
    have bridge := B.slot j hj j hj
    rw [if_pos rfl] at bridge
    have ends : a j ∈ B.side j ∧ b j ∉ B.side j := by
      unfold diff ind at bridge
      split_ifs at bridge <;> norm_num at bridge; tauto
    obtain ⟨z,t,old,new,lt,_⟩ := subset o p _ _ _ ends.1 ends.2
    rw [abs_lt] at lt
    have eq := congrFun (recover B nf nd) j
    simp only [coord,if_pos hj,new] at eq
    have pos := (mem_filter.mp hj).2
    rw [← eq] at pos
    have hz : (0:ℤ) < Fintype.card V*z+t := by exact_mod_cast pos
    rw [← eq,coord,if_pos hj,old]
    refine ⟨?_,?_,z,rfl⟩
    · exact_mod_cast (show (1:ℤ) ≤ Fintype.card V*z+t by omega)
    exact_mod_cast Tight.restore (Fintype.card V) z t (by omega) (by omega) hz.le
  refine ⟨fun j h => (both j h).1,?_⟩
  intro j
  by_cases hj : j ∈ support f
  · exact (both j hj).2
  simp only [coord,if_neg hj]
  exact ⟨le_rfl,0,by simp⟩

end
end Route1.Demand
