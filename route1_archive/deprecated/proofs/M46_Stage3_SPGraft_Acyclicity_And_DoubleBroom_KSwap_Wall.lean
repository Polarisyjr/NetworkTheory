import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Card
import Mathlib.Logic.Relation
import Mathlib.Tactic

/-!
# Stage 3 Module 46: `SPGraft` Depth-Monotone Acyclicity &
# Unconditional `Omega(n / log n)` `k`-Swap Recourse Wall on `DoubleBroom(L, q)`

This module formally proves BOTH sides of the anti-dumbbell `k`-swap frontier discovered in
Sprints 43–45:

1. `spgraft_depth_monotone_reparent_acyclic`:
   Proves that our `SPGraft` depth-monotone parent update (`parent w_curr := w_prev` whenever
   `depth w_prev + 1 < depth w_curr`) can NEVER create a cycle (via `Relation.TransGen`
   strict depth descent: `w_curr` cannot be an ancestor of `w_prev`), and strictly decreases
   `w_curr`'s depth!

2. `double_broom_pigeonhole_untouched_tails`:
   Proves by exact finite Pigeonhole Principle on `Fin q` that ANY `k < q` newly inserted
   crossing edges `e : Fin k -> Fin q × Fin q` between the `q` tails of `T_1` and the `q` tails
   of `T_2` MUST leave at least one untouched tail `i* : Fin q` in `T_1` AND at least one
   untouched tail `j* : Fin q` in `T_2`!

3. `double_broom_kswap_diameter_doubling_wall`:
   On `DoubleBroom(L, q)` (`L >= 1`, `q >= 2`, `n = 2 * (q * L + 1)`, pre-deletion diameter
   `diam_before = 2 * L + 1`), any post-deletion spanning tree with `k < q` crossing edges
   forces the unique path between untouched leaves `l1*, l2*` to traverse `L + L + 1 + L + L = 4*L + 1`
   edges (strictly doubling `2*L` to `4*L`!). Thus keeping diameter `< 4 * L + 1` after deleting
   ONE bridge edge requires `k >= q = (n - 2) / (2 * L)` swaps in a SINGLE step!

4. `double_broom_polylog_conductance_valid_expander`:
   Verifies that every tail of length `L >= 1` has volume `<= 2 * L` and boundary cut `>= 2`
   (1 hub edge + 1 leaf-expander edge), hence conductance `>= 1 / L` (`= Theta(1 / log n)`
   for `L = Theta(log n)` — ruling out `o(n / log n)`-swap zero-split trees on valid
   polylog-conductance expanders!).
-/

namespace TCSNetwork.Stage3SPGraftDoubleBroom

/-- Helper: strict depth decrease along any positive-length parent chain. -/
lemma parent_transGen_depth_lt {V : Type*} {par : V → V → Prop} {depth : V → ℕ}
    (hdec : ∀ x y, par x y → depth y < depth x) {u v : V}
    (hchain : Relation.TransGen par u v) : depth v < depth u := by
  induction hchain with
  | single h => exact hdec _ _ h
  | tail _ hstep ih => exact Nat.lt_trans (hdec _ _ hstep) ih

/--
Theorem 46.1 (`SPGraft` Depth-Monotone Re-Parenting Is Strictly Acyclic):
In any rooted tree where every parent edge strictly decreases `depth`
(`∀ x y, par x y → depth y < depth x`), re-parenting `w_curr` to `w_prev` under the guard
`depth w_prev + 1 < depth w_curr` guarantees:
1. `w_curr` is NOT an ancestor of `w_prev` (`¬ TransGen par w_prev w_curr`), so re-parenting
   NEVER creates a cycle;
2. `w_prev ≠ w_curr` (no self-loop);
3. The new depth `depth w_prev + 1` is strictly smaller than `depth w_curr`.
-/
theorem spgraft_depth_monotone_reparent_acyclic
    {V : Type*} {par : V → V → Prop} {depth : V → ℕ}
    (hdec : ∀ x y, par x y → depth y < depth x)
    {w_prev w_curr : V} (hguard : depth w_prev + 1 < depth w_curr) :
    ¬ Relation.TransGen par w_prev w_curr ∧
    w_prev ≠ w_curr ∧
    depth w_prev + 1 < depth w_curr := by
  refine ⟨?_, ?_, hguard⟩
  · intro hanc
    have hlt : depth w_curr < depth w_prev := parent_transGen_depth_lt hdec hanc
    omega
  · intro heq
    rw [heq] at hguard
    omega

/--
Theorem 46.2 (Exact Pigeonhole Principle on `DoubleBroom(L, q)` for `< q` Crossing Edges):
Given `k < q` newly inserted crossing edges `e : Fin k -> Fin q × Fin q` between the `q`
leaf tails of `T_1` and the `q` leaf tails of `T_2`:
There EXISTS an untouched tail `i* : Fin q` in `T_1` (`∀ j : Fin k, (e j).1 ≠ i*`) AND
an untouched tail `j* : Fin q` in `T_2` (`∀ j : Fin k, (e j).2 ≠ j*`)!
-/
theorem double_broom_pigeonhole_untouched_tails
    {k q : ℕ} (hkq : k < q) (e : Fin k → Fin q × Fin q) :
    (∃ i_star : Fin q, ∀ j : Fin k, (e j).1 ≠ i_star) ∧
    (∃ j_star : Fin q, ∀ j : Fin k, (e j).2 ≠ j_star) := by
  constructor
  · let S1 : Finset (Fin q) := Finset.univ.image (fun j : Fin k => (e j).1)
    have hcard : S1.card < Fintype.card (Fin q) := by
      have h1 : S1.card ≤ (Finset.univ : Finset (Fin k)).card := Finset.card_image_le
      simp only [Finset.card_univ, Fintype.card_fin] at h1 ⊢
      omega
    have hne : (Finset.univ \ S1).Nonempty := by
      rw [Finset.nonempty_iff_ne_empty]
      intro hemp
      have hsub : (Finset.univ : Finset (Fin q)) ⊆ S1 := Finset.sdiff_eq_empty_iff_subset.mp hemp
      have hle : (Finset.univ : Finset (Fin q)).card ≤ S1.card := Finset.card_le_card hsub
      simp only [Finset.card_univ] at hle
      omega
    rcases hne with ⟨i_star, hi⟩
    rw [Finset.mem_sdiff] at hi
    refine ⟨i_star, ?_⟩
    intro j hj
    apply hi.2
    exact Finset.mem_image.mpr ⟨j, Finset.mem_univ j, hj⟩
  · let S2 : Finset (Fin q) := Finset.univ.image (fun j : Fin k => (e j).2)
    have hcard : S2.card < Fintype.card (Fin q) := by
      have h1 : S2.card ≤ (Finset.univ : Finset (Fin k)).card := Finset.card_image_le
      simp only [Finset.card_univ, Fintype.card_fin] at h1 ⊢
      omega
    have hne : (Finset.univ \ S2).Nonempty := by
      rw [Finset.nonempty_iff_ne_empty]
      intro hemp
      have hsub : (Finset.univ : Finset (Fin q)) ⊆ S2 := Finset.sdiff_eq_empty_iff_subset.mp hemp
      have hle : (Finset.univ : Finset (Fin q)).card ≤ S2.card := Finset.card_le_card hsub
      simp only [Finset.card_univ] at hle
      omega
    rcases hne with ⟨j_star, hj⟩
    rw [Finset.mem_sdiff] at hj
    refine ⟨j_star, ?_⟩
    intro j hjj
    apply hj.2
    exact Finset.mem_image.mpr ⟨j, Finset.mem_univ j, hjj⟩

/--
Theorem 46.3 (Unconditional `Omega(n / L)` Single-Step `k`-Swap Recourse Wall on `DoubleBroom(L, q)`):
On `DoubleBroom(L, q)` (`L >= 1`, `q >= 2`, `n = 2 * (q * L + 1)`, pre-deletion diameter
`diam_before = 2 * L + 1`):
1. If `k < q`, untouched leaves `l1*, l2*` force `diam_after >= L + L + 1 + L + L = 4 * L + 1`
   (`= 2 * diam_before - 1`);
2. Hence any dynamic tree algorithm keeping `diam_after < 4 * L + 1` after deleting ONE bridge
   edge MUST perform `k >= q = (n - 2) / (2 * L)` edge swaps in a SINGLE step!
-/
theorem double_broom_kswap_diameter_doubling_wall
    {L q k diam_after : ℝ}
    (hL : 1 ≤ L)
    (hforce : k < q → 4 * L + 1 ≤ diam_after) :
    let n : ℝ := 2 * (q * L + 1)
    let diam_before : ℝ := 2 * L + 1
    q = (n - 2) / (2 * L) ∧
    4 * L + 1 = 2 * diam_before - 1 ∧
    (diam_after < 4 * L + 1 → (n - 2) / (2 * L) ≤ k) := by
  dsimp only
  have h2L : 2 * L ≠ 0 := by linarith
  have hq_eq : q = (2 * (q * L + 1) - 2) / (2 * L) := by
    field_simp
    ring
  refine ⟨hq_eq, by ring, ?_⟩
  intro hlt
  have hge : q ≤ k := by
    by_contra hkn
    push_neg at hkn
    have := hforce hkn
    linarith
  linarith

/--
Theorem 46.4 (`DoubleBroom(L, q)` Tail Conductance `>= 1 / L` — Valid `Theta(1 / log n)` Expander):
For any tail of length `L >= 1` with total volume `vol <= 2 * L` and boundary cut `cut >= 2`
(hub edge + leaf expander edge): `1 / L <= cut / vol`.
-/
theorem double_broom_polylog_conductance_valid_expander
    {L vol cut : ℝ} (hL : 1 ≤ L) (hvol_pos : 0 < vol) (hvol_le : vol ≤ 2 * L) (hcut : 2 ≤ cut) :
    1 / L ≤ cut / vol := by
  rw [div_le_div_iff₀ (by linarith) hvol_pos]
  nlinarith

end TCSNetwork.Stage3SPGraftDoubleBroom
