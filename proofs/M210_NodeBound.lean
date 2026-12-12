import M209_NodeLaw

namespace Route1.NodeBound
open Finset Classical Evolve AdaptiveRound NodeLaw DiffusionRisk
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {D : ℤ}
variable (G : Lazy.Graph I E (D:ℝ)) (p : ℝ) (probe : Schedule I)

theorem cover (hd : 0 < D) (hp : 0 < p) (n t j : ℕ) (L : List (Finset I))
    (R : Finset I) (time : L.length ≤ t) :
    ∃ v, 0 ≤ v ∧ risk G p probe n t j L R ≤ v ∧
      Run (p^2) n (phi (state G L R)) j v ∧ (phi (state G L R) ≤ 1/16 → v = 0) := by
  have d : 0 < (D:ℝ) := by exact_mod_cast hd
  have nn (l : List (Finset I)) (r : Finset I) : 0 ≤ phi (state G l r) :=
    sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  induction n generalizing t j L R with
  | zero =>
    rw [NodeLaw.risk]
    by_cases low : phi (state G L R) ≤ 1/16
    · refine ⟨0,le_rfl,?_,Run.safe _ _ _ (nn _ _),fun _ => rfl⟩
      simp [finish,safe G hd L R t time low]
    refine ⟨1,zero_le_one,?_,Run.last _ _ (lt_of_not_ge low),fun x => (low x).elim⟩
    unfold finish bad
    split_ifs <;> norm_num
  | succ n ih =>
    rw [NodeLaw.risk]
    split
    · exact ⟨0,le_rfl,le_rfl,Run.safe _ _ _ (nn _ _),fun _ => rfl⟩
    let k := if probe t R then j+1 else j
    let q := if probe t R then Checkpoints.accept (state G L R) (12*j) else 0
    let z := fun g => risk G p probe n (t+1) k (history G p L R g) (active G p L R g)
    have branch (g : I → Bool) : ∃ v, 0 ≤ v ∧ z g ≤ v ∧
        Run (p^2) n (phi (Evolve.next G p L R g)) k v ∧
        (phi (Evolve.next G p L R g) ≤ 1/16 → v = 0) :=
      ih (t+1) k _ _ ((Evolve.length G p L R g).trans (Nat.succ_le_succ time))
    choose v pos upper run vanish using branch
    let b := ∑ g, Probe.p I*v g
    have b0 : 0 ≤ b := sum_nonneg fun g _ => mul_nonneg (Probe.unit I) (pos g)
    have zle : ∑ g, Probe.p I*z g ≤ b :=
      sum_le_sum fun g _ => mul_le_mul_of_nonneg_left (upper g) (Probe.unit I)
    have range : 0 ≤ q ∧ q ≤ 1 := by
      unfold q
      split
      · exact prob _ _
      · norm_num
    have bound : q*bad G t R+(1-q)*(∑ g, Probe.p I*z g) ≤ q*bad G t R+b := by
      apply add_le_add le_rfl
      exact (mul_le_mul_of_nonneg_left zle (sub_nonneg.mpr range.2)).trans
        (mul_le_of_le_one_left b0 (by linarith [range.1]))
    by_cases low : phi (state G L R) ≤ 1/16
    · have zero (g) : v g = 0 := vanish g ((down G p L R d hp g).trans low)
      refine ⟨0,le_rfl,bound.trans ?_,Run.safe _ _ _ (nn _ _),fun _ => rfl⟩
      simp [safe G hd L R t time low,b,zero]
    have next : Run (p^2) (n+1) (phi (state G L R)) k b :=
      Run.advance _ (lt_of_not_ge low) (record G p L R d hp) v run
    have cap : bad G t R ≤ 1 := by unfold bad; split <;> norm_num
    refine ⟨q+b,add_nonneg range.1 b0,bound.trans (add_le_add
      (mul_le_of_le_one_right range.1 cap) le_rfl),?_,fun x => (low x).elim⟩
    by_cases test : probe t R = true
    · simp only [k,q,if_pos test] at next ⊢
      exact Run.probe _ (lt_of_not_ge low) next
    simp only [k,q,if_neg test,zero_add] at next ⊢
    exact next

theorem charge {N h n : ℕ} (hd : 0 < D) (hp : 0 < p) (small : p^2 ≤ 1)
    (room : Fintype.card I ≤ N) (bits : (N:ℝ) ≤ Real.exp h) (binary : N ≤ 2^h)
    (cap : 11*(h:ℝ) ≤ n*(p^2/49152)) :
    ∃ v, risk G p probe n 0 (10*h+1) [] univ ≤ v ∧ StaticCalls.Item N v := by
  obtain ⟨v,_,bound,path,_⟩ := cover G p probe hd hp n 0 (10*h+1) [] univ le_rfl
  exact ⟨v,bound,.diffusion bits binary (by positivity : 0 < p^2) small cap (seed G N room) path⟩

theorem node {N h n : ℕ} (hd : 0 < D) (hp : 0 < p) (small : p^2 ≤ 1)
    (big : 16 ≤ N) (room : Fintype.card I ≤ N) (bits : (N:ℝ) ≤ Real.exp h)
    (binary : N ≤ 2^h) (cap : 11*(h:ℝ) ≤ n*(p^2/49152)) :
    risk G p probe n 0 (10*h+1) [] univ ≤ 1/(N:ℝ)^8 := by
  obtain ⟨v,bound,item⟩ := charge G p probe hd hp small room bits binary cap
  exact bound.trans (StaticCalls.item big item)

end
end Route1.NodeBound
