import M175_Bands

namespace Route1.HeightCut
open Heights Finset Classical
noncomputable section

variable {V E : Type} [Fintype E]

-- E is the set of surviving edge IDs. Either orientation may be
-- chosen for each live edge. Padding is included in d only.
structure Graph (V E : Type) [Fintype E] where
  u : E → V
  v : E → V
  d : V → ℤ
  lost : V → ℤ
  nonneg : ∀ v, 0 ≤ lost v
  degree : ∀ i, (∑ e, ((if u e = i then (1:ℤ) else 0) +
                       (if v e = i then (1:ℤ) else 0))) ≤ d i

variable (G : Graph V E) (h : V → ℤ) (b c : ℤ)

def signed (e : E) := clip (16*c) (h (G.u e)-h (G.v e))

def q (i : V) := 16*b*G.lost i -
  ∑ e, ((if G.u e = i then signed G h c e else 0) -
        (if G.v e = i then signed G h c e else 0))

def net (S : Finset V) (e : E) :=
  (if G.u e ∈ S then signed G h c e else 0) -
  (if G.v e ∈ S then signed G h c e else 0)

def width (S : Finset V) (e : E) : ℤ :=
  if G.u e ∈ S then (if G.v e ∈ S then 0 else 1) else (if G.v e ∈ S then 1 else 0)

theorem cancel (S : Finset V) :
    ∑ i ∈ S, q G h b c i = 16*b*(∑ i ∈ S, G.lost i) - ∑ e, net G h c S e := by
  unfold q net
  rw [sum_sub_distrib,← mul_sum,sum_comm (s := S)]
  simp [sum_sub_distrib]

theorem mass [Fintype V] (hb : 0 ≤ b) :
    0 ≤ ∑ i, q G h b c i := by
  rw [cancel]
  simp only [net,mem_univ,if_true,sub_self,sum_const_zero,sub_zero]
  exact mul_nonneg (by omega) (sum_nonneg fun i _ => G.nonneg i)

theorem ports (B : Finset V) :
    ∑ e, ((if G.u e ∈ B then (1:ℤ) else 0)+(if G.v e ∈ B then (1:ℤ) else 0))
      ≤ ∑ i ∈ B, G.d i := by
  have a := sum_le_sum (s := B) (fun i _ => G.degree i)
  rw [sum_comm] at a
  simpa [sum_add_distrib] using a

theorem upper (hc : 0 ≤ c) (S : Finset V) (e : E) :
    net G h c S e ≤ 16*c*width G S e := by
  have a := Heights.range (k := 16*c) (by omega) (h (G.u e)-h (G.v e))
  unfold net width signed
  split_ifs <;> omega

theorem stable (S : Finset V) (hc : 0 ≤ c)
    (quiet : ∀ i ∈ S, q G h b c i ≤ 16*G.d i)
    (base : 4*(∑ i ∈ S, G.d i) ≤ b*((∑ e, width G S e)+(∑ i ∈ S, G.lost i))) :
    3*(∑ i ∈ S, G.d i) ≤ (b+c)*∑ e, width G S e := by
  have a := sum_le_sum quiet
  rw [cancel,← mul_sum] at a
  have d := sum_le_sum (s := univ) (fun e _ => upper G h c hc S e)
  rw [← mul_sum] at d
  linarith

variable (S : Finset V) (t : ℤ)

def band := S.filter (fun i => h i < t+16*c)

theorem edge (hc : 0 ≤ c) (cut : ∀ i, i ∈ S ↔ t ≤ h i) (e : E) :
    16*c*width G S e - net G h c S e ≤ 16*c*
      ((if G.u e ∈ band h c S t then 1 else 0)+(if G.v e ∈ band h c S t then 1 else 0)) := by
  have hk : 0 ≤ 16*c := by omega
  by_cases a : G.u e ∈ S <;> by_cases d : G.v e ∈ S
  · simp only [width,net,band,mem_filter,a,d,if_true]
    split_ifs <;> omega
  · have u := Bands.hole _ _ _ _ hk ((cut _).mp a) (lt_of_not_ge (mt (cut _).mpr d))
    simp only [width,net,band,mem_filter,a,d,if_true,if_false,signed,true_and,false_and]
    split_ifs <;> split_ifs at u <;> omega
  · have u := Bands.hole _ _ _ _ hk ((cut _).mp d) (lt_of_not_ge (mt (cut _).mpr a))
    rw [← neg_sub (h (G.u e)),Heights.sign hk] at u
    simp only [width,net,band,mem_filter,a,d,if_true,if_false,signed,true_and,false_and]
    split_ifs <;> split_ifs at u <;> omega
  simp [width,net,band,a,d]

theorem loss (hc : 0 ≤ c) (cut : ∀ i, i ∈ S ↔ t ≤ h i)
    (thin : 16*c*(∑ i ∈ band h c S t, G.d i) ≤ ∑ i ∈ S, G.d i) :
    16*c*(∑ e, width G S e) - (∑ e, net G h c S e) ≤ ∑ i ∈ S, G.d i := by
  have a := sum_le_sum (s := univ) (fun e _ => edge G h c S t hc cut e)
  rw [sum_sub_distrib,← mul_sum,← mul_sum] at a
  exact a.trans ((mul_le_mul_of_nonneg_left (ports G _) (by omega)).trans thin)

theorem trim (hc : 0 ≤ c) (cut : ∀ i, i ∈ S ↔ t ≤ h i)
    (thin : 16*c*(∑ i ∈ band h c S t, G.d i) ≤ ∑ i ∈ S, G.d i)
    (high : ∀ i ∈ S, 14*G.d i ≤ q G h b c i) :
    13*(∑ i ∈ S, G.d i) + 16*c*(∑ e, width G S e) ≤ 16*b*(∑ i ∈ S, G.lost i) := by
  have a := sum_le_sum high
  rw [← mul_sum,cancel] at a
  linarith [loss G h c S t hc cut thin]

end
end Route1.HeightCut
