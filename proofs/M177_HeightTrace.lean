import M176_HeightCut

namespace Route1.HeightTrace

open Heights HeightCut

-- External lost ports, mass, trimmed volume, boundary, energy and
-- incidence scans. An initially missing outside port costs only once.
inductive Trace (b c H : ℤ) : ℤ → ℤ → ℤ → ℤ → ℤ → ℤ → Prop
  | start (l : ℤ) : Trace b c H l (16*b*l) 0 0 (32*b*H*l) 0
  | erase {l m p w e z} (past : Trace b c H l m p w e z)
      (e' : ℤ) (inc : e' ≤ e+64*b*H) :
      Trace b c H (l+2) (m+32*b) p w e' z
  | tick {l m p w e z} (past : Trace b c H l m p w e z)
      (d e' : ℤ) (dec : e'+d ≤ e) : Trace b c H l m p w e' (z+d)
  | trim {l m p w e z} (past : Trace b c H l m p w e z)
      (d a r e' : ℤ) (cost : 13*d+16*c*r ≤ 16*b*a)
      (inc : e' ≤ e+32*b*H*r) :
      Trace b c H l (m+16*b*(r-a)) (p+d) (w+r) e' z

variable {b c H l m p w e z : ℤ}

theorem bills (t : Trace b c H l m p w e z) :
    m+13*p+16*(c-b)*w ≤ 16*b*l ∧ z+e ≤ 32*b*H*(l+w) := by
  induction t with
  | start => constructor <;> linarith
  | erase _ _ inc ih => constructor <;> linarith [ih.1,ih.2]
  | tick _ _ _ dec ih => constructor <;> linarith [ih.1,ih.2]
  | trim _ _ _ _ _ charge inc ih => constructor <;> linarith [ih.1,ih.2]

theorem price (t : Trace b c H l m p w e z) (hb : 0 ≤ b)
    (hc : b ≤ c) (hh : 0 ≤ H) (hm : 0 ≤ m) (he : 0 ≤ e) (hw : 0 ≤ w) (pw : w ≤ p) :
    m+12*p ≤ 16*b*l ∧ z ≤ 32*b*H*(l+2*b*l) := by
  have a := bills t
  have r := mul_nonneg (sub_nonneg.mpr hc) hw
  have u : m+12*p ≤ 16*b*l := by linarith [a.1]
  have v : l+w ≤ l+2*b*l := by linarith [a.1]
  exact ⟨u, (le_trans (by linarith [a.2] : z ≤ 32*b*H*(l+w))
    (mul_le_mul_of_nonneg_left v (by positivity)))⟩

theorem scarce (t : Trace b c H l m p w e z) (hb : 0 < b) (hh : 0 ≤ H)
    (hm : 0 ≤ m) (he : 0 ≤ e) (hw : 0 ≤ w) (hp : 0 ≤ p)
    {L : ℤ} (large : (1+2*L)*b ≤ c) (one : 1 ≤ L) :
    2*L*w ≤ l ∧ z ≤ 64*b*H*l := by
  have a := bills t
  have u : 2*L*w ≤ l := by
    apply le_of_mul_le_mul_left _ hb
    linarith [a.1,mul_le_mul_of_nonneg_right large hw]
  have v : l+w ≤ 2*l := by linarith [mul_le_mul_of_nonneg_right one hw]
  exact ⟨u,by linarith [a.2,mul_le_mul_of_nonneg_left v (show 0 ≤ 32*b*H by positivity)]⟩

-- Link the actual incident list of one vertex to the global trace.
theorem shift (t : Trace b c H l m p w e z) (hc : 0 ≤ c)
    {I : Type} [Fintype I] (row : I → ℤ) {d : ℤ}
    (hd : (Fintype.card I:ℤ) ≤ d) (lost old step rest : ℤ)
    (before : e = rest + localEnergy (16*c) d b lost H old row)
    (move : (16*d < excess (16*c) b lost old row ∧ step = 1) ∨
      (excess (16*c) b lost old row < 14*d ∧ step = -1)) :
    Trace b c H l m p w (rest + localEnergy (16*c) d b lost H (old+step) row) (z+d) := by
  apply Trace.tick t
  linarith [descent (k := 16*c) (by omega) row hd b lost H old step move]

-- The lost-port count increases only at endpoints on the outside.
theorem remove (past : Trace b c H l m p w e z)
    {V E : Type} [Fintype E] (G : Graph V E) (h : V → ℤ)
    (S : Finset V) (t e' : ℤ) (hc : 0 ≤ c) (cut : ∀ i, i ∈ S ↔ t ≤ h i)
    (thin : 16*c*(∑ i ∈ band h c S t, G.d i) ≤ ∑ i ∈ S, G.d i)
    (high : ∀ i ∈ S, 14*G.d i ≤ q G h b c i)
    (inc : e' ≤ e+32*b*H*(∑ j, width G S j)) :
    Trace b c H l (m+16*b*((∑ j, width G S j)-(∑ i ∈ S, G.lost i)))
      (p+∑ i ∈ S, G.d i) (w+∑ j, width G S j) e' z :=
  Trace.trim past _ _ _ _ (HeightCut.trim G h b c S t hc cut thin high) inc

end Route1.HeightTrace
