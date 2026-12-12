import M168_Departures
import M136_Frozen

namespace Route1.Interior

open Finset Classical Targets Orders Coins Departures Real
noncomputable section

variable {V E : Type} [Fintype E] {D δ p b : ℝ} {N r : ℕ} {x : E → Bool}
variable (G : Graph V E D)

def incident (X : Finset V) (e : E) := G.u e ∈ X ∨ G.v e ∈ X

def gross (X : Finset V) (p : ℝ) (x : E → Bool) :=
  ∑ e, if incident G X e then centered p (x e)/p else 0

theorem once (w : Fin r → V) (p : ℝ) (x : E → Bool) :
    ∑ i, discrepancy p ((scheme G).first r w) x i =
    gross G (univ.image w) p x := by
  unfold discrepancy gross
  rw [← sum_div]
  have eq := assign (first G w) (fun _ => 1) (fun e => centered p (x e))
  simp only [one_mul] at eq
  change (∑ i, row (first G w) _ i) / p = _
  rw [← eq,sum_div]
  apply sum_congr rfl
  intro e _
  have hit : incident G (univ.image w) e ↔ (visits G w e).Nonempty := by
    simp [incident,visits,Finset.Nonempty,touches,eq_comm,exists_or]
  unfold first
  split <;> rename_i h
  · simp [coef,hit.mp h]
  simp [coef,mt hit.mpr h]

theorem amount (good : Good (scheme G) N p δ b x)
    (hb : 1 ≤ b) (room : r < N) (w : Fin (r+1) → V) :
    |gross G (univ.image w) p x| ≤ δ*D*(↑(r+1:ℕ):ℝ)/2 := by
  rw [← once]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  have count : (↑(r+1:ℕ):ℝ) ≤ 16*b*(↑(r+1:ℕ):ℝ) := by
    exact le_mul_of_one_le_left (by positivity) (by linarith)
  simpa only [card_univ,Fintype.card_fin] using
    selected good room w univ (by simpa only [card_univ,Fintype.card_fin] using count)

def inside (X : Finset V) (p : ℝ) (x : E → Bool) :=
  ∑ e, if G.u e ∈ X ∧ G.v e ∈ X then centered p (x e)/p else 0

theorem twice (simple : ∀ e, G.u e ≠ G.v e) (X : Finset V) (p : ℝ) (x : E → Bool) :
    (∑ v ∈ X, gross G {v} p x) - gross G X p x = inside G X p x := by
  unfold gross inside
  rw [sum_comm,← sum_sub_distrib]
  apply sum_congr rfl
  intro e _
  let t := centered p (x e)/p
  have eq (v : V) : (if incident G {v} e then t else 0) =
      (if G.u e = v then t else 0) + (if G.v e = v then t else 0) := by
    by_cases a : G.u e = v
    · have c : G.v e ≠ v := by rw [← a]; exact (simple e).symm
      simp [incident,a,c]
    simp [incident,a]
  simp_rw [eq]
  rw [sum_add_distrib]
  by_cases a : G.u e ∈ X <;> by_cases c : G.v e ∈ X <;>
    simp [incident,a,c,t]

theorem bound (good : Good (scheme G) N p δ b x) (hb : 1 ≤ b)
    (simple : ∀ e, G.u e ≠ G.v e) (room : r < N)
    (w : Fin (r+1) → V) (inj : Function.Injective w) :
    |inside G (univ.image w) p x| ≤ δ*D*(↑(r+1:ℕ):ℝ) := by
  have one (v : V) : |gross G {v} p x| ≤ δ*D/2 := by
    simpa using amount G good hb (show 0 < N by omega) (fun _ => v)
  rw [← twice G simple, sum_image inj.injOn]
  refine (abs_sub _ _).trans ?_
  have u := (abs_sum_le_sum_abs _ _).trans
    (sum_le_sum (s := univ) (fun i _ => one (w i)))
  rw [sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul] at u
  linarith [amount G good hb room w]

theorem stable (good : Good (scheme G) N p δ b x) (hb : 1 ≤ b)
    (simple : ∀ e, G.u e ≠ G.v e) (room : r < N)
    (w : Fin (r+1) → V) (inj : Function.Injective w)
    (z : Fin (r+1) → ℝ) (quiet : ∀ i, |z i| ≤ δ*D)
    (H F old ε : ℝ)
    (eq : H-old = ∑ i, z i - 2*inside G (univ.image w) p x)
    (lost : 0 ≤ old-F ∧ old-F ≤ δ*(D*(↑(r+1:ℕ):ℝ)))
    (scale : 4*δ*(D*(↑(r+1:ℕ):ℝ)) ≤ ε*F) :
    (1-ε)*F ≤ H ∧ H ≤ (1+ε)*F := by
  apply Frozen.cut _ lost scale
  have a := (abs_sum_le_sum_abs z univ).trans
    (sum_le_sum (s := univ) (fun i _ => quiet i))
  rw [sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul] at a
  rw [eq]
  refine (abs_sub _ _).trans ?_
  rw [abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 2)]
  linarith [bound G good hb simple room w inj]

theorem budget {h : ℝ} (hh : 0 ≤ h) (hn : (N:ℝ) ≤ exp h) :
    exp (-(253*h)) * (N:ℝ)^100 ≤ 1 := by
  apply (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hn 100)
    (exp_pos _).le).trans
  rw [← exp_nat_mul,← exp_add,exp_le_one_iff]
  norm_num
  linarith

end
end Route1.Interior
