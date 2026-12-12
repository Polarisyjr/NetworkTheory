import M213_Split

namespace Route1.Recursion

-- Each node is charged its vertex count. An output block is not a
-- recursive call. A leaf can include all isolated vertices of a node.
inductive Tree (rate : ℝ) (B : ℕ) : ℕ → ℝ → ℕ → Prop
  | leaf (n : ℕ) : Tree rate B n 0 n
  | both {x y a b v w} (left : Tree rate B x a v) (right : Tree rate B y b w)
      (le : x ≤ y) (split : x+y ≤ B*x) (c : ℝ) (cut : c ≤ rate*x) :
      Tree rate B (x+y) (c+a+b) (x+y+v+w)
  | emit {x a v} (child : Tree rate B x a v) (y : ℕ) (le : x ≤ y)
      (c : ℝ) (cut : c ≤ rate*x) : Tree rate B (x+y) (c+a) (x+y+v)

variable {rate a : ℝ} {B n v : ℕ}
theorem cost (run : Tree rate B n a v) (pos : 0 ≤ rate) (h : ℕ) (room : n ≤ 2^h) :
    a ≤ rate*(h*n:ℕ) ∧ v ≤ (B*h+2)*n := by
  induction run generalizing h with
  | leaf n =>
    constructor
    · positivity
    · exact Nat.le_mul_of_pos_left _ (by omega)
  | @both x y a b v w left right le split c cut ih jh =>
    obtain ⟨r,s⟩ := jh h (by omega)
    have l : x+(h-1)*x = h*x := by
      cases h with
      | zero => simp at room; simp [show x = 0 by omega]
      | succ h => simp [Nat.succ_mul,add_comm]
    have k : x ≤ 2^(h-1) := by
      cases h with
      | zero => simp at *; omega
      | succ h => rw [pow_succ] at room; simp; omega
    obtain ⟨u,z⟩ := ih (h-1) k
    constructor
    · have eq : h*(x+y) = x+(h-1)*x+h*y := by rw [l,Nat.mul_add]
      rw [eq,Nat.cast_add,Nat.cast_add]
      linarith
    · have eq : (B*h+2)*(x+y) = B*x+(B*(h-1)+2)*x+(B*h+2)*y := by
        rw [Nat.mul_add,add_mul,add_mul, mul_assoc B h x,← l]
        ring
      omega
  | @emit x a v child y le c cut ih =>
    have k : x ≤ 2^(h-1) := by
      cases h with
      | zero => simp at room; simp; omega
      | succ h => rw [pow_succ] at room; simp; omega
    have l : x+(h-1)*x = h*x := by
      cases h with
      | zero => simp at room; simp [show x = 0 by omega]
      | succ h => simp [Nat.succ_mul,add_comm]
    obtain ⟨u,z⟩ := ih (h-1) k
    constructor
    · have h' : x+(h-1)*x ≤ h*(x+y) := by rw [l,Nat.mul_add]; omega
      have q := mul_le_mul_of_nonneg_left (Nat.cast_le.mpr h') pos
      rw [Nat.cast_add] at q
      linarith
    · have u : (B*(h-1)+2)*x ≤ (B*h+2)*x :=
        Nat.mul_le_mul_right _ (Nat.add_le_add_right (Nat.mul_le_mul_left _ (by omega)) _)
      rw [Nat.mul_add]
      have r : 2*y ≤ (B*h+2)*y := Nat.mul_le_mul_right _ (by omega)
      omega

theorem total (d : ℝ) (hd : 0 ≤ d) (h T : ℕ) (hp : 0 < h)
    (run : Tree (16*(1/(512*h))*d) (128*T) n a v) (room : n ≤ 2^h) :
    32*a ≤ d*n ∧ v ≤ (128*T*h+2)*n := by
  obtain ⟨u,z⟩ := cost run (by positivity) h room
  refine ⟨?_,z⟩
  have e : 32*(16*(1/(512*(h:ℝ)))*d*((h*n:ℕ):ℝ)) = d*n := by
    rw [Nat.cast_mul]
    field_simp
    ring
  linarith

end Route1.Recursion
