import M152_Flat

namespace Route1.EarlyBuffer

-- A is the trigger, B the size allowed at a static build.
inductive Trace (A B : ℕ) : ℕ → ℕ → ℕ → ℕ → Prop
  | start {z} (small : z ≤ B) : Trace A B 0 0 0 z
  | keep {u g f z} (past : Trace A B u g f z)
      (a v t : ℕ) (buffer : v ≤ u+a) (room : v ≤ A) (new : t ≤ a) :
      Trace A B v (g+a) f (z+t)
  | rebuild {u g f z} (past : Trace A B u g f z)
      (a t : ℕ) (full : A ≤ u+a) (small : t ≤ B) :
      Trace A B 0 (g+a) (f+1) (z+t)

variable {A B u g f z : ℕ}

theorem shadow (t : Trace A B u g f z) :
    Flat.Trace A u g f 0 ∧ z ≤ B+g+B*f := by
  induction t with
  | start h => exact ⟨.start (by omega),by omega⟩
  | keep _ a v t buffer room new ih =>
    exact ⟨Flat.Trace.keep ih.1 a v 0 buffer room (by omega),by omega⟩
  | rebuild _ a t full small ih =>
    exact ⟨Flat.Trace.rebuild ih.1 a 0 full (by omega),by rw [Nat.mul_succ]; omega⟩

theorem costs (t : Trace A B u g f z) (n k r : ℕ)
    (early : B ≤ r*A) (room : n ≤ 4*k*B) :
    A*f+u ≤ g ∧ z ≤ B+(r+1)*g ∧ n*(1+f) ≤ n+4*k*r*g := by
  obtain ⟨a,b⟩ := shadow t
  have h := (Flat.balance_trace a).2.1
  have p : B*f ≤ r*g := by
    apply (Nat.mul_le_mul_right f early).trans
    rw [Nat.mul_assoc]
    exact Nat.mul_le_mul_left _ (by omega)
  refine ⟨h,by rw [Nat.add_mul]; omega,?_⟩
  have w := Nat.mul_le_mul_right f room
  linarith [Nat.mul_le_mul_left (4*k) p]

theorem third (B : ℕ) :
    B ≤ 5*max 1 (B/3) := by omega

end Route1.EarlyBuffer
