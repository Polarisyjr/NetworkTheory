import M259_Demand

namespace Route1.Decode
open Classical Finset Isolation Fibers Coarea Terminal SpanCut CutBasis Exchange Scan Demand
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {r : ℕ}
variable {a b : E → V} {T : Finset E} {w : E → ℝ} {A : ℝ}
variable {o : V} {p : V → ℤ} {f : E → ℝ} {x : Seed E r} {y : V → ℝ}

def success (a b : E → V) (p : V → ℤ) (w : E → ℝ) (T : Finset E) :=
  Nonempty (Basis a b T) ∧ ∃ g : E → ℝ,
    g ∈ TransportTie.feasible a b (raw p) ∧
    (∀ j ∉ T, g j = 0) ∧ (∀ j, ∃ z : ℤ, g j = z) ∧
    (∀ h ∈ TransportTie.feasible a b (raw p), pair g w ≤ pair h w) ∧
    ∀ h, net a b h = raw p → (∀ j ∉ T, h j = 0) → h = g

theorem determined (B : Basis a b T) {d : V → ℝ} {h : E → ℝ}
    (nd : net a b h = d) (zero : ∀ j ∉ T, h j = 0) : h = coord B d := by
  funext j
  by_cases hj : j ∈ T
  · rw [coord,if_pos hj,← nd,adjoint]
    change h j = ∑ i, h i*diff a b (ind (B.side j)) i
    rw [sum_eq_single j,B.slot j hj j hj,if_pos rfl,mul_one]
    · intro i _ ne
      by_cases hi : i ∈ T
      · rw [B.slot j hj i hi,if_neg ne,mul_zero]
      rw [zero i hi,zero_mul]
    simp
  simp [coord,hj,zero j hj]

theorem lexSize {N m D : ℕ} (n : 4 ≤ N) (arcs : m+4 ≤ 4*(N-1))
    (mass : N-1 ≤ D) (r : ℕ) :
    (m+1:ℝ)*r < 1+(r:ℝ)*(N-1)*D := by
  have n' : (4:ℝ) ≤ N := by exact_mod_cast n
  have mass' : (N:ℝ) ≤ D+1 := by exact_mod_cast (show N ≤ D+1 by omega)
  have arcs' : (m:ℝ)+8 ≤ 4*N := by exact_mod_cast (show m+8 ≤ 4*N by omega)
  have u : (m+1:ℝ) ≤ (N-1:ℝ)*D := by
    nlinarith only [arcs',mul_le_mul_of_nonneg_left mass' (show (0:ℝ) ≤ N-1 by linarith),
      mul_nonneg (sub_nonneg.mpr n') (show (0:ℝ) ≤ N-2 by linarith)]
  linarith only [mul_le_mul_of_nonneg_right u (Nat.cast_nonneg (α := ℝ) r)]

theorem decode (bal : balanced (raw p))
    (ints : ∀ j, ∃ z : ℤ, w j = z) (integerA : ∃ z : ℤ, A = z)
    (room : (Fintype.card E+1:ℝ)*r < A)
    (opt : optimal (TransportTie.feasible a b (shift o p)) (fun i => A*w i) x f)
    (no : tie (TransportTie.feasible a b (shift o p)) (fun i => A*w i) x ≠ 1)
    (last : Last a b (shift o p) (fun i => A*w i) x f y) :
    success a b p w (readSet a b (fun i => A*w i) x y) := by
  have ip (j) : ∃ z : ℤ, pay (fun i => A*w i) x j = z := by
    obtain ⟨u,hu⟩ := ints j
    obtain ⟨v,hv⟩ := integerA
    exact ⟨v*u+(x j).val+1,by simp [pay,hu,hv]⟩
  let B := derive opt no (sep o p)
  obtain ⟨unit,ig⟩ := unshift o p B opt.1.1 opt.1.2
  rw [exactSet opt no (sep o p) ip unit last]
  let g := coord B (raw p)
  have feas : g ∈ TransportTie.feasible a b (raw p) :=
    ⟨fun j => (ig j).1,flow B bal⟩
  have zero (j) (off : j ∉ CutBasis.support f) : g j = 0 := by simp [g,coord,off]
  refine ⟨⟨B⟩,g,feas,zero,fun j => (ig j).2,Prior.best B ?_ zero feas,
    fun _ nd h => determined B nd h⟩
  intro e
  by_cases he : e ∈ CutBasis.support f
  · simp [price,tight B w e he]
  exact Prior.remove B ints room e (zero_le_one.trans (gap B opt no ip unit e he))

end
end Route1.Decode
