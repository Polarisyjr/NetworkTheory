import M224_Intervals

namespace Route1.RankedStop
open Finset Classical Intervals
noncomputable section
variable {E : Type} [Fintype E] {n H : ℕ}

abbrev Slot (H : ℕ) := (j : Fin H) × Fin (2^j.val)

def ticks (f : Fin n → Slot H) (s : Slot H) := univ.filter fun i => f i = s
def width (w : ℝ) (f : Fin n → Slot H) (j : Fin H) (a : Fin (2^j.val)) :=
  ∑ _ ∈ ticks f ⟨j,a⟩, w

theorem cover (w : ℝ) (f : Fin n → Slot H) :
    (∑ j, ∑ a, width w f j a) = (n:ℝ)*w := by
  have one (i : Fin n) :
      (∑ j : Fin H, ∑ a : Fin (2^j.val), if f i = ⟨j,a⟩ then w else 0) = w := by
    generalize f i = t
    obtain ⟨j,a⟩ := t
    rw [sum_eq_single j]
    · simp
    · intro k _ ne
      apply sum_eq_zero
      intro b _
      exact if_neg fun h => ne (congrArg Sigma.fst h).symm
    simp
  have swap (j : Fin H) :
      (∑ a : Fin (2^j.val), width w f j a) =
      ∑ i, ∑ a : Fin (2^j.val), if f i = ⟨j,a⟩ then w else 0 := by
    simp only [width,ticks,sum_filter]
    rw [sum_comm]
  simp_rw [swap]
  rw [sum_comm]
  simp [one]
variable (S : Scan E n)

theorem center (w R : ℝ) (hw : 0 < w) (hn : 0 < n) (span : 6*(n*w) = R)
    (bound : narrow S w 1) :
    ∃ i, R*cut S i ≤ 6*∑ e, S.mass e := by
  by_contra! bad
  haveI : NeZero n := ⟨hn.ne'⟩
  have a := sum_lt_sum_of_nonempty (s := univ) univ_nonempty (fun i _ => bad i)
  rw [sum_const,← mul_sum,nsmul_eq_mul,card_univ,Fintype.card_fin,← span] at a
  linarith [mul_le_mul_of_nonneg_left (Intervals.center S w hw bound) (Nat.cast_nonneg (α := ℝ) n)]

theorem cone (w D R : ℝ) (hw : 0 < w) (hd : 0 < D) (hr : 0 < R) (hh : 0 < H)
    (span : 4*D*(n*w) = R) (bound : narrow S w 2)
    (f : Fin n → Slot H) (L : Slot H → ℝ) (V : Fin n → ℝ)
    (paid : ∀ i, volume S i ≤ V i)
    (rank : ∀ i, 0 < L (f i) ∧ L (f i) ≤ V i ∧ V i < 2*L (f i)) :
    ∃ i, R*cut S i ≤ 16*D*H*2^(f i).1.val*V i := by
  obtain ⟨j,a,large⟩ := Ranked.sweep H D R (width w f) hh (by rwa [cover])
  let s : Slot H := ⟨j,a⟩
  let U := ticks f s
  have ne : U.Nonempty := by
    by_contra h
    have e : ticks f ⟨j,a⟩ = ∅ := not_nonempty_iff_eq_empty.mp h
    simp [width,e] at large
    linarith
  let u := U.max' ne
  have eq (i) (hi : i ∈ U) : f i = s := (mem_filter.mp hi).2
  have high := rank u
  rw [eq u (max'_mem _ _)] at high
  have ar := bucket S w hw bound U ne
  change _ ≤ 2*volume S u at ar
  have area : w*(∑ i ∈ U, cut S i) < 4*L s := by linarith [paid u,high.2.2]
  by_contra! fail
  have fail' (i) (hi : i ∈ U) : 16*D*H*2^j.val*L s < R*cut S i := by
    have g := rank i
    have z := fail i
    rw [eq i hi] at g z
    exact (mul_le_mul_of_nonneg_left g.2.1 (by positivity : 0 ≤ 16*D*H*2^j.val)).trans_lt z
  have b := sum_lt_sum_of_nonempty ne fail'
  rw [sum_const,← mul_sum,nsmul_eq_mul] at b
  change R ≤ 4*D*H*2^j.val*(∑ _ ∈ U, w) at large
  rw [sum_const,nsmul_eq_mul] at large
  have g := mul_le_mul_of_nonneg_right large high.1.le
  linarith only [g,mul_lt_mul_of_pos_left b hw,mul_lt_mul_of_pos_left area hr]

end
end Route1.RankedStop
