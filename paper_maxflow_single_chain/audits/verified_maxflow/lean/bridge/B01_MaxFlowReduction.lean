import M171_Certificate
import M260_Decode

namespace VerifiedMaxFlow.Reduction

open Classical Finset
open Route1 Route1.Certificate Route1.Coarea Route1.Terminal Route1.SpanCut
open Route1.CutBasis Route1.Demand Route1.Decode Route1.TransportTie

noncomputable section

variable {V E : Type} [Fintype V] [Fintype E]

private theorem net_eq_sum {U A : Type} [Fintype A]
    (a b : A → U) (f : A → ℝ) (v : U) :
    net a b f v = ∑ e : A, ((if a e = v then f e else 0) - (if b e = v then f e else 0)) := by
  unfold net collect
  simp [one_mul, sum_sub_distrib]

-- M101 transshipment graph types:
--   TV: inl (inl v) = original vertex v,
--       inl (inr (some e)) = midpoint of original arc e,
--       inl (inr none) = midpoint of return arc (t -> s),
--       inr () = artificial star center o.
abbrev TV (V E : Type) := (V ⊕ Option E) ⊕ Unit

--   TE: inl (some e, false) = orig (a e) -> mid e   (cost 2, carries x e)
--       inl (some e, true)  = orig (b e) -> mid e   (cost 2, carries u e - x e)
--       inl (none, false)   = orig t     -> retMid  (cost 1, carries F)
--       inl (none, true)    = orig s     -> retMid  (cost 2, carries U - F)
--       inr (u, false)      = inl u      -> star    (cost 4U + 1)
--       inr (u, true)       = star       -> inl u   (cost 4U + 1)
abbrev TE (V E : Type) := (Option E × Bool) ⊕ ((V ⊕ Option E) × Bool)

def origV (v : V) : TV V E := Sum.inl (Sum.inl v)
def midV (e : E) : TV V E := Sum.inl (Sum.inr (some e))
def retV : TV V E := Sum.inl (Sum.inr none)
def starV : TV V E := Sum.inr ()

def totalCap (capN : E → ℕ) : ℕ := ∑ e : E, capN e

def trTail (G : Network V E) : TE V E → TV V E
  | Sum.inl (some e, false) => origV (G.a e)
  | Sum.inl (some e, true)  => origV (G.b e)
  | Sum.inl (none, false)   => origV G.t
  | Sum.inl (none, true)    => origV G.s
  | Sum.inr (u, false)      => Sum.inl u
  | Sum.inr (_, true)       => starV

def trHead (_G : Network V E) : TE V E → TV V E
  | Sum.inl (some e, _) => midV e
  | Sum.inl (none, _)   => retV
  | Sum.inr (_, false)  => starV
  | Sum.inr (u, true)   => Sum.inl u

def trCost (capN : E → ℕ) : TE V E → ℝ
  | Sum.inl (none, false) => 1
  | Sum.inl _             => 2
  | Sum.inr _             => (4 * totalCap capN + 1 : ℕ)

def trSupply (G : Network V E) (capN : E → ℕ) : TV V E → ℤ
  | Sum.inl (Sum.inl v) =>
      (∑ e : E, if G.b e = v then (capN e : ℤ) else 0) +
      (if G.s = v then (totalCap capN : ℤ) else 0)
  | Sum.inl (Sum.inr (some e)) => -(capN e : ℤ)
  | Sum.inl (Sum.inr none)     => -(totalCap capN : ℤ)
  | Sum.inr ()                 => 0

omit [Fintype V] in
theorem trCost_ints (capN : E → ℕ) (j : TE V E) : ∃ z : ℤ, trCost (V := V) capN j = z := by
  cases j with
  | inl p =>
    rcases p with ⟨o, b⟩
    cases o <;> cases b <;>
      [exact ⟨1, by simp [trCost]⟩; exact ⟨2, by simp [trCost]⟩;
       exact ⟨2, by simp [trCost]⟩; exact ⟨2, by simp [trCost]⟩]
  | inr p =>
    exact ⟨(4 * totalCap capN + 1 : ℕ), by simp [trCost]⟩

omit [Fintype V] in
theorem trCost_pos (capN : E → ℕ) (j : TE V E) : 1 ≤ trCost (V := V) capN j := by
  cases j with
  | inl p =>
    rcases p with ⟨o, b⟩
    cases o <;> cases b <;> norm_num [trCost]
  | inr p =>
    simp only [trCost]
    exact_mod_cast (show 1 ≤ 4 * totalCap capN + 1 by omega)

theorem trSupply_balanced (G : Network V E) (capN : E → ℕ) :
    balanced (raw (trSupply G capN)) := by
  unfold balanced raw
  rw [Fintype.sum_sum_type, Fintype.sum_sum_type, Fintype.sum_option]
  simp only [trSupply, Fintype.sum_unique, Int.cast_zero, add_zero, Int.cast_neg,
    Int.cast_add, Int.cast_sum, Int.cast_ite, Int.cast_natCast]
  rw [sum_add_distrib, sum_comm]
  simp only [sum_ite_eq, mem_univ, if_true, sum_ite_eq']
  unfold totalCap
  push_cast
  rw [sum_neg_distrib]
  ring

-- Embed any feasible flow (x, F) with 0 ≤ F ≤ U into M101 transshipment.
def embedFlow (G : Network V E) (x : E → ℝ) (F : ℝ) (U : ℝ) : TE V E → ℝ
  | Sum.inl (some e, false) => x e
  | Sum.inl (some e, true)  => G.u e - x e
  | Sum.inl (none, false)   => F
  | Sum.inl (none, true)    => U - F
  | Sum.inr _               => 0

omit [Fintype V] in
theorem embedFlow_nonneg {G : Network V E} {x : E → ℝ} {F U : ℝ}
    (hf : Flow G x F) (hF0 : 0 ≤ F) (hFU : F ≤ U) (j : TE V E) :
    0 ≤ embedFlow G x F U j := by
  cases j with
  | inl p =>
    rcases p with ⟨o, b⟩
    cases o with
    | none => cases b <;> simp [embedFlow] <;> linarith
    | some e => cases b <;> simp [embedFlow] <;> linarith [(hf.box e).1, (hf.box e).2]
  | inr _ => simp [embedFlow]

theorem embedFlow_net {G : Network V E} {capN : E → ℕ}
    (hu : ∀ e, G.u e = (capN e : ℝ)) {x : E → ℝ} {F : ℝ}
    (hf : Flow G x F) :
    net (trTail G) (trHead G) (embedFlow G x F (totalCap capN : ℝ)) =
      raw (trSupply G capN) := by
  funext v
  rw [net_eq_sum]
  unfold raw
  rw [Fintype.sum_sum_type, Fintype.sum_prod_type, Fintype.sum_option,
    Fintype.sum_prod_type]
  simp only [Fintype.sum_bool, embedFlow, trTail, trHead, ite_self, zero_sub, sub_zero,
    sum_const_zero, add_zero, zero_add]
  cases v with
  | inr u =>
    cases u
    simp [trSupply, origV, midV, retV, starV]
  | inl w =>
    cases w with
    | inr o =>
      cases o with
      | none =>
        simp [trSupply, origV, midV, retV]
        ring
      | some e0 =>
        have hsum : (∑ e : E, ((if origV (G.b e) = midV e0 then G.u e - x e else 0) -
            (if midV (V := V) e = midV e0 then G.u e - x e else 0) +
            ((if origV (G.a e) = midV e0 then x e else 0) -
            (if midV (V := V) e = midV e0 then x e else 0)))) = -(G.u e0) := by
          have h1 : ∀ e : E, ((if origV (G.b e) = midV e0 then G.u e - x e else 0) -
              (if midV (V := V) e = midV e0 then G.u e - x e else 0) +
              ((if origV (G.a e) = midV e0 then x e else 0) -
              (if midV (V := V) e = midV e0 then x e else 0))) =
              if e = e0 then -(G.u e) else 0 := by
            intro e
            have hne1 : origV (G.a e) ≠ midV e0 := by simp [origV, midV]
            have hne2 : origV (G.b e) ≠ midV e0 := by simp [origV, midV]
            have heq : midV (V := V) e = midV e0 ↔ e = e0 := by simp [midV]
            simp only [hne1, hne2, heq, if_false]
            split_ifs <;> ring
          simp_rw [h1]
          simp
        simp only [trSupply, origV, midV, retV, reduceCtorEq, if_false, sub_zero, zero_sub,
          neg_zero, add_zero, zero_add] at hsum ⊢
        rw [hu e0] at hsum
        simpa [origV, midV, retV] using hsum
    | inl v0 =>
      have hbal := hf.balance v0
      unfold Certificate.div at hbal
      have hsum : (∑ e : E, ((if origV (E := E) (G.b e) = origV v0 then G.u e - x e else 0) -
          (if midV e = origV v0 then G.u e - x e else 0) +
          ((if origV (E := E) (G.a e) = origV v0 then x e else 0) -
          (if midV e = origV v0 then x e else 0)))) =
          (∑ e : E, ((if G.a e = v0 then x e else 0) - (if G.b e = v0 then x e else 0))) +
          (∑ e : E, if G.b e = v0 then G.u e else 0) := by
        rw [← sum_add_distrib]
        apply sum_congr rfl
        intro e _
        have hne : midV e ≠ origV v0 := by simp [midV, origV]
        have ha : origV (E := E) (G.a e) = origV v0 ↔ G.a e = v0 := by simp [origV]
        have hb : origV (E := E) (G.b e) = origV v0 ↔ G.b e = v0 := by simp [origV]
        simp only [hne, ha, hb, if_false, sub_zero]
        (by_cases h1 : G.a e = v0 <;> by_cases h2 : G.b e = v0 <;> simp [h1, h2]); ring
      have hne_ret : (retV : TV V E) ≠ origV v0 := by simp [retV, origV]
      have ht : origV (E := E) G.t = origV v0 ↔ G.t = v0 := by simp [origV]
      have hs : origV (E := E) G.s = origV v0 ↔ G.s = v0 := by simp [origV]
      change ((if origV (E := E) G.s = origV v0 then (totalCap capN : ℝ) - F else 0) -
              (if (retV : TV V E) = origV v0 then (totalCap capN : ℝ) - F else 0)) +
             ((if origV (E := E) G.t = origV v0 then F else 0) -
              (if (retV : TV V E) = origV v0 then F else 0)) +
             (∑ e : E, ((if origV (E := E) (G.b e) = origV v0 then G.u e - x e else 0) -
              (if midV e = origV v0 then G.u e - x e else 0) +
              ((if origV (E := E) (G.a e) = origV v0 then x e else 0) -
              (if midV e = origV v0 then x e else 0)))) =
             (trSupply G capN (origV v0) : ℝ)
      simp only [hne_ret, ht, hs, if_false, sub_zero]
      rw [hsum, hbal]
      simp only [origV, trSupply, Int.cast_add, Int.cast_sum, Int.cast_ite, Int.cast_natCast,
        Int.cast_zero, hu]
      by_cases h1 : G.s = v0 <;> by_cases h2 : G.t = v0 <;> simp [h1, h2] <;> ring

theorem embedFlow_cost {G : Network V E} {capN : E → ℕ}
    (hu : ∀ e, G.u e = (capN e : ℝ)) (x : E → ℝ) (F : ℝ) :
    pair (embedFlow G x F (totalCap capN : ℝ)) (trCost (V := V) capN) =
      4 * (totalCap capN : ℝ) - F := by
  unfold pair
  rw [Fintype.sum_sum_type, Fintype.sum_prod_type, Fintype.sum_option]
  simp only [Fintype.sum_bool, embedFlow, trCost, zero_mul, sum_const_zero, add_zero]
  have hsum : (∑ e : E, ((G.u e - x e) * 2 + x e * 2)) = 2 * (totalCap capN : ℝ) := by
    have h1 : ∀ e : E, (G.u e - x e) * 2 + x e * 2 = 2 * (capN e : ℝ) := by
      intro e; rw [hu e]; ring
    simp_rw [h1, ← mul_sum]
    unfold totalCap
    push_cast
    rfl
  rw [hsum]
  ring

omit [Fintype V] in
theorem zeroFlow_feasible (G : Network V E) {capN : E → ℕ}
    (hu : ∀ e, G.u e = (capN e : ℝ)) : Flow G (fun _ => 0) 0 := by
  refine ⟨fun e => ⟨le_rfl, by rw [hu e]; positivity⟩, fun v => ?_⟩
  simp [Certificate.div]

omit [Fintype V] in
theorem flow_le_totalCap {G : Network V E} {capN : E → ℕ}
    (hu : ∀ e, G.u e = (capN e : ℝ)) {x : E → ℝ} {F : ℝ}
    (hf : Flow G x F) : F ≤ (totalCap capN : ℝ) := by
  have hcut : Cut G {G.s} := ⟨mem_singleton_self _, by simpa using G.distinct.symm⟩
  have hw := Certificate.weak hf hcut
  refine hw.trans ?_
  unfold Certificate.cap totalCap
  push_cast
  apply sum_le_sum
  intro e _
  rw [hu e]
  split_ifs
  · exact le_rfl
  · positivity

-- Any optimal integer transshipment flow puts 0 on every artificial star arc.
theorem opt_zero_star {G : Network V E} {capN : E → ℕ}
    (hu : ∀ e, G.u e = (capN e : ℝ)) {g : TE V E → ℝ}
    (hg_nonneg : ∀ j, 0 ≤ g j)
    (hg_int : ∀ j, ∃ z : ℤ, g j = z)
    (hg_opt : ∀ h ∈ feasible (trTail G) (trHead G) (raw (trSupply G capN)),
      pair g (trCost (V := V) capN) ≤ pair h (trCost (V := V) capN))
    (u : (V ⊕ Option E) × Bool) :
    g (Sum.inr u) = 0 := by
  have hzero_feas : embedFlow G (fun _ => 0) 0 (totalCap capN : ℝ) ∈
      feasible (trTail G) (trHead G) (raw (trSupply G capN)) :=
    ⟨embedFlow_nonneg (zeroFlow_feasible G hu) le_rfl (by positivity),
     embedFlow_net hu (zeroFlow_feasible G hu)⟩
  have hle : pair g (trCost (V := V) capN) ≤ 4 * (totalCap capN : ℝ) := by
    have h1 := hg_opt _ hzero_feas
    rw [embedFlow_cost hu, sub_zero] at h1
    exact h1
  obtain ⟨z, hz⟩ := hg_int (Sum.inr u)
  have hz0 : 0 ≤ z := by
    have := hg_nonneg (Sum.inr u)
    rw [hz] at this
    exact_mod_cast this
  by_contra hne
  have hz1 : (1 : ℝ) ≤ g (Sum.inr u) := by
    rw [hz]
    have : z ≠ 0 := fun h0 => hne (by simp [hz, h0])
    exact_mod_cast (show (1 : ℤ) ≤ z by omega)
  have hge : (4 * totalCap capN + 1 : ℕ) ≤ pair g (trCost (V := V) capN) := by
    have hterm : g (Sum.inr u) * trCost (V := V) capN (Sum.inr u) ≤
        pair g (trCost (V := V) capN) :=
      single_le_sum (fun j _ => mul_nonneg (hg_nonneg j) (by linarith [trCost_pos (V := V) capN j]))
        (mem_univ (Sum.inr u))
    have hcost : trCost (V := V) capN (Sum.inr u) = (4 * totalCap capN + 1 : ℕ) := rfl
    rw [hcost] at hterm
    have hpos : (0 : ℝ) ≤ (4 * totalCap capN + 1 : ℕ) := by positivity
    nlinarith
  push_cast at hge
  linarith

-- Main Reduction Theorem: Decode.success on the M101 transshipment graph yields
-- an exact integer MAXIMUM flow on the original directed capacitated network G.
theorem decode_maxflow {G : Network V E} {capN : E → ℕ}
    (hu : ∀ e, G.u e = (capN e : ℝ)) {T : Finset (TE V E)}
    (hs : success (trTail G) (trHead G) (trSupply G capN) (trCost (V := V) capN) T) :
    ∃ (x : E → ℝ) (F : ℝ),
      Flow G x F ∧
      (∀ e, ∃ z : ℤ, x e = z) ∧ (∃ z : ℤ, F = z) ∧
      (∀ y H, Flow G y H → H ≤ F) := by
  obtain ⟨_, g, hg_feas, _, hg_int, hg_opt, _⟩ := hs
  have hstar : ∀ u, g (Sum.inr u) = 0 := opt_zero_star hu hg_feas.1 hg_int hg_opt
  let x : E → ℝ := fun e => g (Sum.inl (some e, false))
  let F : ℝ := g (Sum.inl (none, false))
  have hmid : ∀ e : E, g (Sum.inl (some e, true)) = G.u e - x e := by
    intro e
    have hnet := congrFun hg_feas.2 (midV e)
    rw [net_eq_sum] at hnet
    unfold raw at hnet
    rw [Fintype.sum_sum_type, Fintype.sum_prod_type, Fintype.sum_option] at hnet
    simp only [hstar, ite_self, sub_self, sum_const_zero, add_zero] at hnet
    simp only [Fintype.sum_bool, trTail, trHead] at hnet
    have hsum : (∑ e' : E, ((if origV (G.b e') = midV e then g (Sum.inl (some e', true)) else 0) -
        (if midV (V := V) e' = midV e then g (Sum.inl (some e', true)) else 0) +
        ((if origV (G.a e') = midV e then g (Sum.inl (some e', false)) else 0) -
        (if midV (V := V) e' = midV e then g (Sum.inl (some e', false)) else 0)))) =
        -(g (Sum.inl (some e, true)) + g (Sum.inl (some e, false))) := by
      have h1 : ∀ e' : E, ((if origV (G.b e') = midV e then g (Sum.inl (some e', true)) else 0) -
          (if midV (V := V) e' = midV e then g (Sum.inl (some e', true)) else 0) +
          ((if origV (G.a e') = midV e then g (Sum.inl (some e', false)) else 0) -
          (if midV (V := V) e' = midV e then g (Sum.inl (some e', false)) else 0))) =
          if e' = e then -(g (Sum.inl (some e', true)) + g (Sum.inl (some e', false))) else 0 := by
        intro e'
        have hne1 : origV (G.a e') ≠ midV e := by simp [origV, midV]
        have hne2 : origV (G.b e') ≠ midV e := by simp [origV, midV]
        have heq : midV (V := V) e' = midV e ↔ e' = e := by simp [midV]
        simp only [hne1, hne2, heq, if_false]
        split_ifs <;> ring
      simp_rw [h1]; simp
    have hne1 : origV G.t ≠ midV e := by simp [origV, midV]
    have hne2 : origV G.s ≠ midV e := by simp [origV, midV]
    have hne3 : (retV : TV V E) ≠ midV e := by simp [retV, midV]
    simp only [hne1, hne2, hne3, if_false, sub_zero, add_zero, zero_add] at hnet
    have hnet' : -(g (Sum.inl (some e, true)) + g (Sum.inl (some e, false))) =
        (trSupply G capN (midV e) : ℝ) := hsum.symm.trans (by convert hnet)
    simp only [midV, trSupply, Int.cast_neg, Int.cast_natCast] at hnet'
    rw [hu e]
    dsimp [x]
    linarith
  have hret : g (Sum.inl (none, true)) = (totalCap capN : ℝ) - F := by
    have hnet := congrFun hg_feas.2 retV
    rw [net_eq_sum] at hnet
    unfold raw at hnet
    rw [Fintype.sum_sum_type, Fintype.sum_prod_type, Fintype.sum_option] at hnet
    simp only [hstar, ite_self, sub_self, sum_const_zero, add_zero] at hnet
    simp only [Fintype.sum_bool, trTail, trHead] at hnet
    have hsum : (∑ e' : E, ((if origV (G.b e') = (retV : TV V E) then g (Sum.inl (some e', true)) else 0) -
        (if midV (V := V) e' = retV then g (Sum.inl (some e', true)) else 0) +
        ((if origV (G.a e') = (retV : TV V E) then g (Sum.inl (some e', false)) else 0) -
        (if midV (V := V) e' = retV then g (Sum.inl (some e', false)) else 0)))) = 0 := by
      apply sum_eq_zero; intro e' _; simp [origV, midV, retV]
    have hnet' :
        ((if origV G.s = (retV : TV V E) then g (Sum.inl (none, true)) else 0) -
          if (retV : TV V E) = retV then g (Sum.inl (none, true)) else 0) +
        ((if origV G.t = (retV : TV V E) then g (Sum.inl (none, false)) else 0) -
          if (retV : TV V E) = retV then g (Sum.inl (none, false)) else 0) + 0 =
        (trSupply G capN retV : ℝ) := by
      rw [← hsum]; convert hnet <;> simp
    have hne1 : origV G.t ≠ (retV : TV V E) := by simp [origV, retV]
    have hne2 : origV G.s ≠ (retV : TV V E) := by simp [origV, retV]
    simp only [hne1, hne2, if_false, if_true, zero_sub, add_zero] at hnet'
    simp only [retV, trSupply, Int.cast_neg, Int.cast_natCast] at hnet'
    dsimp [F]
    linarith
  have hflow : Flow G x F := by
    apply Certificate.decode (U := (totalCap capN : ℝ))
    · intro e
      refine ⟨hg_feas.1 (Sum.inl (some e, false)), ?_⟩
      rw [← hmid e]
      exact hg_feas.1 (Sum.inl (some e, true))
    · intro v
      have hnet := congrFun hg_feas.2 (origV v)
      rw [net_eq_sum] at hnet
      unfold raw at hnet
      rw [Fintype.sum_sum_type, Fintype.sum_prod_type, Fintype.sum_option] at hnet
      simp only [hstar, ite_self, sub_self, sum_const_zero, add_zero] at hnet
      simp only [Fintype.sum_bool, trTail, trHead] at hnet
      have hne_ret : (retV : TV V E) ≠ origV v := by simp [retV, origV]
      have ht : origV (E := E) G.t = origV v ↔ G.t = v := by simp [origV]
      have hs : origV (E := E) G.s = origV v ↔ G.s = v := by simp [origV]
      simp only [hne_ret, ht, hs, if_false, sub_zero] at hnet
      have hsum : (∑ e : E, ((if origV (E := E) (G.b e) = origV v then g (Sum.inl (some e, true)) else 0) -
          (if midV e = origV v then g (Sum.inl (some e, true)) else 0) +
          ((if origV (E := E) (G.a e) = origV v then g (Sum.inl (some e, false)) else 0) -
          (if midV e = origV v then g (Sum.inl (some e, false)) else 0)))) =
          ∑ e : E, ((if G.a e = v then x e else 0) + (if G.b e = v then G.u e - x e else 0)) := by
        apply sum_congr rfl
        intro e _
        have hne : midV e ≠ origV v := by simp [midV, origV]
        have ha : origV (E := E) (G.a e) = origV v ↔ G.a e = v := by simp [origV]
        have hb : origV (E := E) (G.b e) = origV v ↔ G.b e = v := by simp [origV]
        simp only [hne, ha, hb, if_false, sub_zero, hmid e]
        dsimp [x]
        ring
      have hnet' :
          ((if G.s = v then g (Sum.inl (none, true)) else 0) +
           (if G.t = v then g (Sum.inl (none, false)) else 0)) +
          (∑ e : E, ((if G.a e = v then x e else 0) + (if G.b e = v then G.u e - x e else 0))) =
          (trSupply G capN (origV v) : ℝ) := by
        rw [← hsum]; convert hnet
      rw [hret] at hnet'
      unfold ledger
      simp only [origV, trSupply, Int.cast_add, Int.cast_sum, Int.cast_ite, Int.cast_natCast,
        Int.cast_zero, hu] at hnet' ⊢
      dsimp [F]
      linarith
  have hg_eq : g = embedFlow G x F (totalCap capN : ℝ) := by
    funext j
    cases j with
    | inr u => simp [embedFlow, hstar u]
    | inl p =>
      rcases p with ⟨o, b⟩
      cases o with
      | none => cases b <;> simp [embedFlow, F, hret]
      | some e => cases b <;> simp [embedFlow, x, hmid e]
  have hF0 : 0 ≤ F := hg_feas.1 (Sum.inl (none, false))
  refine ⟨x, F, hflow, fun e => hg_int _, hg_int _, ?_⟩
  intro y H hy
  by_cases hH : H < 0
  · linarith
  push_neg at hH
  have hHU := flow_le_totalCap hu hy
  have hy_feas : embedFlow G y H (totalCap capN : ℝ) ∈
      feasible (trTail G) (trHead G) (raw (trSupply G capN)) :=
    ⟨embedFlow_nonneg hy hH hHU, embedFlow_net hu hy⟩
  have hopt := hg_opt _ hy_feas
  rw [hg_eq, embedFlow_cost hu, embedFlow_cost hu] at hopt
  linarith

-- Residual graph reachability yields a certified minimum s-t cut for any maximum flow.
def resEdge (G : Network V E) (x : E → ℝ) (u v : V) : Prop :=
  (∃ e : E, G.a e = u ∧ G.b e = v ∧ x e < G.u e) ∨
  (∃ e : E, G.b e = u ∧ G.a e = v ∧ 0 < x e)

def resReach (G : Network V E) (x : E → ℝ) (v : V) : Prop :=
  Relation.ReflTransGen (resEdge G x) G.s v

theorem resReach_mincut {G : Network V E} {x : E → ℝ} {F : ℝ}
    (hf : Flow G x F)
    (no_path : ¬ resReach G x G.t) :
    let S := univ.filter (resReach G x)
    Cut G S ∧ F = Certificate.cap G S ∧
      (∀ A, Cut G A → Certificate.cap G S ≤ Certificate.cap G A) := by
  intro S
  have hcut : Cut G S := by
    refine ⟨mem_filter.mpr ⟨mem_univ _, Relation.ReflTransGen.refl⟩, ?_⟩
    simp [S, no_path]
  have hout : ∀ e, G.a e ∈ S → G.b e ∉ S → x e = G.u e := by
    intro e ha hb
    have hle := (hf.box e).2
    by_contra hne
    have hlt : x e < G.u e := lt_of_le_of_ne hle hne
    have hreach : resReach G x (G.b e) :=
      Relation.ReflTransGen.tail (mem_filter.mp ha).2 (Or.inl ⟨e, rfl, rfl, hlt⟩)
    exact hb (mem_filter.mpr ⟨mem_univ _, hreach⟩)
  have hback : ∀ e, G.b e ∈ S → G.a e ∉ S → x e = 0 := by
    intro e hb ha
    have hge := (hf.box e).1
    by_contra hne
    have hgt : 0 < x e := lt_of_le_of_ne hge (Ne.symm hne)
    have hreach : resReach G x (G.a e) :=
      Relation.ReflTransGen.tail (mem_filter.mp hb).2 (Or.inr ⟨e, rfl, rfl, hgt⟩)
    exact ha (mem_filter.mpr ⟨mem_univ _, hreach⟩)
  have heq := Certificate.saturated hf hcut hout hback
  exact ⟨hcut, heq, (Certificate.optimal hf hcut heq).2⟩

-- Proof that maximum flow implies no residual path from s to t (augmenting path theorem).
omit [Fintype V] in
theorem maxflow_no_resPath {G : Network V E} {x : E → ℝ} {F : ℝ}
    (hf : Flow G x F) (hmax : ∀ y H, Flow G y H → H ≤ F) :
    ¬ resReach G x G.t := by
  intro hreach
  -- Take a shortest (minimum-length) residual path from G.s to G.t, hence edge-simple.
  -- Equivalently, prove by induction on n that if there is a residual path of length n
  -- from s to t with all intermediate vertices distinct, we can push ε > 0 along it.
  have hpath : ∃ L : List V, L.Nodup ∧ L.head? = some G.s ∧ L.getLast? = some G.t ∧
      L.Chain' (resEdge G x) := by
    -- Extract a simple (Nodup) path from ReflTransGen.
    have gen : ∀ v, Relation.ReflTransGen (resEdge G x) G.s v →
        ∃ L : List V, L.Nodup ∧ L.head? = some G.s ∧ L.getLast? = some v ∧
          L.Chain' (resEdge G x) := by
      intro v hv
      induction hv with
      | refl =>
        exact ⟨[G.s], List.nodup_singleton _, rfl, rfl, List.chain'_singleton _⟩
      | @tail u w _ huw ih =>
        obtain ⟨L, hnodup, hhead, hlast, hchain⟩ := ih
        by_cases hw : w ∈ L
        · -- Truncate L at the first occurrence of w
          obtain ⟨L1, L2, hEq⟩ := List.append_of_mem hw
          let L' := L1 ++ [w]
          have hsub : L' <+: L := by rw [hEq]; exact ⟨L2, by simp [L', List.append_assoc]⟩
          have hnodup' : L'.Nodup := hnodup.sublist hsub.sublist
          have hne' : L' ≠ [] := by simp [L']
          have hhead' : L'.head? = some G.s := by
            cases L1 with
            | nil =>
              simp [L'] at hEq ⊢
              rw [hEq] at hhead
              simpa using hhead
            | cons a t =>
              simp [L'] at hEq ⊢
              rw [hEq] at hhead
              simpa using hhead
          have hlast' : L'.getLast? = some w := by simp [L']
          have hchain' : L'.Chain' (resEdge G x) := by
            rw [hEq] at hchain
            have hchain2 : (L' ++ L2).Chain' (resEdge G x) := by
              simpa [L', List.append_assoc] using hchain
            exact (List.chain'_append.mp hchain2).1
          exact ⟨L', hnodup', hhead', hlast', hchain'⟩
        · refine ⟨L ++ [w], ?_, ?_, by simp, ?_⟩
          · rw [List.nodup_append]
            exact ⟨hnodup, List.nodup_singleton _, List.disjoint_singleton.mpr hw⟩
          · cases L with
            | nil => simp at hhead
            | cons a t => simpa using hhead
          · rw [List.chain'_append]
            refine ⟨hchain, List.chain'_singleton _, fun a ha b hb => ?_⟩
            rw [hlast] at ha
            cases Option.some.inj ha
            rw [List.head?_cons] at hb
            cases Option.some.inj hb
            exact huw
    exact gen G.t hreach
  obtain ⟨L, hnodup, hhead, hlast, hchain⟩ := hpath
  -- Convert the vertex-simple path L into a list of distinct signed arcs with positive slack.
  have hsteps : ∀ M : List V, M.Nodup → M.Chain' (resEdge G x) →
      ∀ s0 t0, M.head? = some s0 → M.getLast? = some t0 →
      ∃ (delta : E → ℝ) (eps : ℝ), 0 < eps ∧
        (∀ e, delta e ≠ 0 → G.a e ∈ M ∧ G.b e ∈ M) ∧
        (∀ e, 0 ≤ x e + delta e ∧ x e + delta e ≤ G.u e) ∧
        (∀ v, Certificate.div G delta v =
          (if s0 = v then eps else 0) - (if t0 = v then eps else 0)) := by
    intro M
    induction M with
    | nil => intro _ _ _ _ h _; simp at h
    | cons u rest ih =>
      intro hnodup hchain s0 t0 hhead hlast
      cases Option.some.inj hhead
      cases rest with
      | nil =>
        cases Option.some.inj hlast
        exact ⟨fun _ => 0, 1, zero_lt_one,
          fun _ h => absurd rfl h,
          fun e => by simpa using hf.box e,
          fun v => by simp [Certificate.div]⟩
      | cons w tail =>
        have hnodup_wt : (w :: tail).Nodup := (List.nodup_cons.mp hnodup).2
        have hu_notin : u ∉ (w :: tail) := (List.nodup_cons.mp hnodup).1
        have hchain_cons := List.chain'_cons.mp hchain
        have huw : resEdge G x u w := hchain_cons.1
        have hchain_wt : (w :: tail).Chain' (resEdge G x) := hchain_cons.2
        have hlast_wt : (w :: tail).getLast? = some t0 := by
          simpa using hlast
        obtain ⟨delta1, eps1, heps1, hsupp1, hbox1, hdiv1⟩ :=
          ih hnodup_wt hchain_wt w t0 rfl hlast_wt
        -- Pick arc e0 for residual edge u -> w and its positive slack s_e0.
        -- Since u ∉ (w :: tail), delta1 e0 = 0!
        have combine : ∀ (e0 : E) (sgn : ℝ) (slack : ℝ),
            (sgn = 1 ∧ G.a e0 = u ∧ G.b e0 = w ∧ slack = G.u e0 - x e0 ∧ 0 < slack) ∨
            (sgn = -1 ∧ G.b e0 = u ∧ G.a e0 = w ∧ slack = x e0 ∧ 0 < slack) →
            ∃ (delta : E → ℝ) (eps : ℝ), 0 < eps ∧
              (∀ e, delta e ≠ 0 → G.a e ∈ (u :: w :: tail) ∧ G.b e ∈ (u :: w :: tail)) ∧
              (∀ e, 0 ≤ x e + delta e ∧ x e + delta e ≤ G.u e) ∧
              (∀ v, Certificate.div G delta v =
                (if u = v then eps else 0) - (if t0 = v then eps else 0)) := by
          intro e0 sgn slack hcase
          have hslack : 0 < slack := by rcases hcase with h | h <;> exact h.2.2.2.2
          have hd1_zero : delta1 e0 = 0 := by
            by_contra hne
            have hmem := hsupp1 e0 hne
            rcases hcase with h | h
            · exact hu_notin (h.2.1 ▸ hmem.1)
            · exact hu_notin (h.2.1 ▸ hmem.2)
          let eps := min eps1 slack
          have heps : 0 < eps := lt_min heps1 hslack
          let alpha := eps / eps1
          have halpha0 : 0 ≤ alpha := div_nonneg heps.le heps1.le
          have halpha1 : alpha ≤ 1 := (div_le_one heps1).mpr (min_le_left _ _)
          let delta : E → ℝ := fun e => alpha * delta1 e + if e = e0 then sgn * eps else 0
          refine ⟨delta, eps, heps, ?_, ?_, ?_⟩
          · intro e hne
            by_cases he : e = e0
            · subst he
              rcases hcase with ⟨_, ha, hb, _, _⟩ | ⟨_, hb, ha, _, _⟩
              · exact ⟨ha ▸ List.mem_cons_self _ _, hb ▸ List.mem_cons_of_mem _ (List.mem_cons_self _ _)⟩
              · exact ⟨ha ▸ List.mem_cons_of_mem _ (List.mem_cons_self _ _), hb ▸ List.mem_cons_self _ _⟩
            · have hne1 : delta1 e ≠ 0 := by
                intro h0; apply hne; simp [delta, he, h0]
              have hm := hsupp1 e hne1
              exact ⟨List.mem_cons_of_mem _ hm.1, List.mem_cons_of_mem _ hm.2⟩
          · intro e
            by_cases he : e = e0
            · subst he
              simp only [delta, hd1_zero, mul_zero, zero_add, if_true]
              have heps_le : eps ≤ slack := min_le_right _ _
              rcases hcase with ⟨rfl, _, _, hsl, _⟩ | ⟨rfl, _, _, hsl, _⟩
              · constructor <;> linarith [(hf.box e).1, (hf.box e).2]
              · constructor <;> linarith [(hf.box e).1, (hf.box e).2]
            · simp only [delta, he, if_false, add_zero]
              have h0 := hf.box e
              have h1 := hbox1 e
              -- x e + alpha * delta1 e = (1 - alpha) * x e + alpha * (x e + delta1 e)
              have eqc : x e + alpha * delta1 e = (1 - alpha) * x e + alpha * (x e + delta1 e) := by ring
              rw [eqc]
              constructor
              · nlinarith
              · nlinarith
          · intro v
            unfold Certificate.div
            have hsplit : ∀ e : E,
                ((if G.a e = v then delta e else 0) - (if G.b e = v then delta e else 0)) =
                alpha * ((if G.a e = v then delta1 e else 0) - (if G.b e = v then delta1 e else 0)) +
                ((if G.a e = v then (if e = e0 then sgn * eps else 0) else 0) -
                 (if G.b e = v then (if e = e0 then sgn * eps else 0) else 0)) := by
              intro e; dsimp [delta]; split_ifs <;> ring
            simp_rw [hsplit]
            rw [sum_add_distrib, ← mul_sum]
            have h1 := hdiv1 v
            unfold Certificate.div at h1
            rw [h1]
            have h2 : ∑ e : E,
                ((if G.a e = v then (if e = e0 then sgn * eps else 0) else 0) -
                 (if G.b e = v then (if e = e0 then sgn * eps else 0) else 0)) =
                (if u = v then eps else 0) - (if w = v then eps else 0) := by
              rw [sum_sub_distrib]
              have hs1 : (∑ e : E, if G.a e = v then (if e = e0 then sgn * eps else 0) else 0) =
                  if G.a e0 = v then sgn * eps else 0 := by
                rw [sum_eq_single e0]
                · simp
                · intro e _ hne; simp [hne]
                · intro h; exact absurd (mem_univ e0) h
              have hs2 : (∑ e : E, if G.b e = v then (if e = e0 then sgn * eps else 0) else 0) =
                  if G.b e0 = v then sgn * eps else 0 := by
                rw [sum_eq_single e0]
                · simp
                · intro e _ hne; simp [hne]
                · intro h; exact absurd (mem_univ e0) h
              rw [hs1, hs2]
              rcases hcase with ⟨rfl, ha, hb, _, _⟩ | ⟨rfl, hb, ha, _, _⟩
              · simp [ha, hb]
              · simp [ha, hb]; split_ifs <;> ring
            rw [h2]
            have haeps : alpha * eps1 = eps := div_mul_cancel₀ eps heps1.ne'
            by_cases h1v : w = v <;> by_cases h2v : t0 = v <;> by_cases h3v : u = v <;>
              simp [h1v, h2v, h3v, haeps]
        rcases huw with ⟨e0, ha, hb, hlt⟩ | ⟨e0, hb, ha, hgt⟩
        · exact combine e0 1 (G.u e0 - x e0) (Or.inl ⟨rfl, ha, hb, rfl, sub_pos.mpr hlt⟩)
        · exact combine e0 (-1) (x e0) (Or.inr ⟨rfl, hb, ha, rfl, hgt⟩)
  obtain ⟨delta, eps, heps, _, hbox, hdiv⟩ := hsteps L hnodup hchain G.s G.t hhead hlast
  have hnew : Flow G (fun e => x e + delta e) (F + eps) := by
    refine ⟨hbox, fun v => ?_⟩
    unfold Certificate.div
    have hsplit : ∀ e : E,
        ((if G.a e = v then x e + delta e else 0) - (if G.b e = v then x e + delta e else 0)) =
        ((if G.a e = v then x e else 0) - (if G.b e = v then x e else 0)) +
        ((if G.a e = v then delta e else 0) - (if G.b e = v then delta e else 0)) := by
      intro e; split_ifs <;> ring
    simp_rw [hsplit]
    rw [sum_add_distrib]
    have hx := hf.balance v
    have hd := hdiv v
    unfold Certificate.div at hx hd
    rw [hx, hd]
    (by_cases h1 : G.s = v <;> by_cases h2 : G.t = v <;> simp [h1, h2]); ring
  have hle := hmax _ _ hnew
  linarith

-- Full M101 + Ford-Fulkerson Certificate Theorem:
-- Decode.success on the M101 transshipment graph yields an EXACT certified
-- integer maximum flow AND minimum s-t cut on the original directed network G.
theorem decode_exact_flow_and_cut {G : Network V E} {capN : E → ℕ}
    (hu : ∀ e, G.u e = (capN e : ℝ)) {T : Finset (TE V E)}
    (hs : success (trTail G) (trHead G) (trSupply G capN) (trCost (V := V) capN) T) :
    ∃ (x : E → ℝ) (F : ℝ) (S : Finset V),
      Flow G x F ∧ Cut G S ∧ F = Certificate.cap G S ∧
      (∀ e, ∃ z : ℤ, x e = z) ∧ (∃ z : ℤ, F = z) ∧
      (∀ y H, Flow G y H → H ≤ F) ∧
      (∀ A, Cut G A → Certificate.cap G S ≤ Certificate.cap G A) := by
  obtain ⟨x, F, hf, hx_int, hF_int, hmax⟩ := decode_maxflow hu hs
  have hno := maxflow_no_resPath hf hmax
  obtain ⟨hcut, heq, hmin⟩ := resReach_mincut hf hno
  exact ⟨x, F, univ.filter (resReach G x), hf, hcut, heq, hx_int, hF_int, hmax, hmin⟩

end
end VerifiedMaxFlow.Reduction
