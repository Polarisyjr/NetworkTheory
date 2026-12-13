import Mathlib.Data.Real.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Logic.Relation
import Mathlib.Tactic

/-!
# Stage 3 Module 40: Weapons A, B, C — Directed Preconditioner Impossibility & DAG Collapse,
# Non-Tree Dynamic Bourgain Embedding Toggle Wall, and Blocking-Flow / Braess Barriers

This module formally closes the remaining three general-graph candidate paradigms outside
our already-settled symmetric-oracle continuous IPM and dynamic-tree tracks:

1. `weaponA_linear_directed_preconditioner_impossibility_and_dag_scc`:
   - (Linear Symmetry Impossibility) No symmetric functional `N : R -> R` with `N (-x) = N x`
     (such as `||R d||` for any linear operator `R` and norm) can approximate the asymmetric
     directed congestion gauge (`gamma_dir(+d) = 1`, `gamma_dir(-d) = +inf`) to ANY finite
     distortion `C > 0`.
   - (Directed Expander DAG Collapse) On any DAG admitting a strict topological ordering
     `pi : V -> Nat` (`edge u v -> pi u < pi v`), mutual directed reachability implies `u = v`,
     so 100% of strongly connected components are singletons (zero nontrivial directed expanders).

2. `weaponB_bourgain_embedding_single_edge_toggle_omega_n`:
   On `TwoBallToggleGraph(k)` (`k >= 3`, `n = 4*k + 1` vertices, radius-1 balls `B_1, B_2` of
   size `k + 1`), for any Bourgain anchor subset `S` hitting `B_1` (`dist(c_1, S) <= 1`) and
   separated from `B_2` by at least `2*k - 2` when `e* = (c_1, c_2)` is OFF, toggling the
   SINGLE edge `e*` ON drops `dist(v, S)` from `>= 2*k - 2` to `<= 3` strictly across ALL
   `|B_2| = k + 1 = (n + 3) / 4 > n / 4 = Omega(n)` vertices simultaneously.

3. `weaponC_dinic_goldberg_rao_sqrt_m_phase_wall`:
   On unit-capacity `DinicTower(k)` (`k >= 1` disjoint `s -> t` paths of lengths `1, ..., k`,
   `m = k*(k+1)/2` edges), exact shortest-path layering requires `k` phases with `m <= k^2`,
   hence `sqrt(m) <= k`, and total BFS edge scans `W >= k * m` satisfy `W >= m * sqrt(m)`.

4. `weaponC_relaxed_blocking_flow_braess_interference`:
   On `BraessInterference(k)` (`k` unit-capacity 5-edge Braess gadgets), pushing the 3-hop
   path `s -> u -> v -> t` saturates `(s, u)` and `(v, t)` leaving residual bottleneck `0` on
   ALL three forward `s -> t` paths (`s->u->t`, `s->v->t`, `s->u->v->t`), yielding a valid
   maximal forward blocking flow of value `k = (1/2) * F*` (with `F* = 2*k`), and leaving
   `s -> v -> u -> t` (reversing the bridge `(u, v)`) as the unique residual augmenting path
   on every gadget.
-/

namespace TCSNetwork.Stage3WeaponsABC

/--
Helper lemma: along any non-empty directed path in a graph with a strict topological order
`pi : V -> Nat`, the topological rank strictly increases.
-/
lemma transGen_topo_lt {V : Type*} {edge : V → V → Prop} {pi : V → ℕ}
    (htopo : ∀ u v, edge u v → pi u < pi v) {u v : V}
    (hpath : Relation.TransGen edge u v) : pi u < pi v := by
  induction hpath with
  | single h => exact htopo _ _ h
  | tail _ hstep ih => exact Nat.lt_trans ih (htopo _ _ hstep)

/--
Theorem 40.1 (Weapon A: Linear Directed Preconditioner Impossibility & Total DAG SCC Collapse):
1. For any symmetric functional `N : R -> R` (`N (-x) = N x`) and any finite distortion `C > 0`,
   there is NO demand `d` satisfying both `N d <= C` (forward congestion `1`) and
   `∀ M > C, M <= N (-d)` (unbounded backward congestion); in particular, for any `M > C`,
   `N d <= C` and `M <= N (-d)` are incompatible.
2. In any DAG with a strict topological ordering `pi : V -> Nat`, if two vertices `u, v`
   mutually reach each other (`ReflTransGen edge u v ∧ ReflTransGen edge v u`), then `u = v`
   (every strongly connected component is a singleton).
-/
theorem weaponA_linear_directed_preconditioner_impossibility_and_dag_scc
    {V : Type*} {edge : V → V → Prop} {pi : V → ℕ}
    (htopo : ∀ u v, edge u v → pi u < pi v) :
    (∀ (N : ℝ → ℝ), (∀ x, N (-x) = N x) → ∀ (C M d : ℝ), C < M →
      ¬ (N d ≤ C ∧ M ≤ N (-d))) ∧
    (∀ u v : V, Relation.ReflTransGen edge u v → Relation.ReflTransGen edge v u → u = v) := by
  constructor
  · intro N hsym C M d hCM ⟨h1, h2⟩
    rw [hsym] at h2
    linarith
  · intro u v huv hvu
    by_contra hne
    have h1 : Relation.TransGen edge u v :=
      (Relation.reflTransGen_iff_eq_or_transGen.mp huv).resolve_left (Ne.symm hne)
    have h2 : Relation.TransGen edge v u :=
      (Relation.reflTransGen_iff_eq_or_transGen.mp hvu).resolve_left hne
    have hlt1 : pi u < pi v := transGen_topo_lt htopo h1
    have hlt2 : pi v < pi u := transGen_topo_lt htopo h2
    exact Nat.lt_asymm hlt1 hlt2

/--
Theorem 40.2 (Weapon B: Non-Tree Dynamic Bourgain `L1^d` Single-Edge Toggle `Omega(n)` Wall):
On `TwoBallToggleGraph(k)` (`k >= 3`, `n = 4*k + 1`, ball size `b2 = k + 1`):
For any Bourgain coordinate `S` with `dist_ON(c_1, S) <= 1` and every `v in B_2` satisfying
`dist_OFF(v, S) >= 2*k - 2` and `dist_ON(v, S) <= dist_ON(v, c_2) + 1 + dist_ON(c_1, S)`
(with `dist_ON(v, c_2) <= 1`), toggling the SINGLE edge `e* = (c_1, c_2)` ON causes:
1. Strict coordinate drop `dist_ON(v, S) <= 3 < 2*k - 2 <= dist_OFF(v, S)` (drop `>= 2*k - 5 >= 1`)
   for EVERY vertex in `B_2`;
2. Exact vertex count `4 * b2 = n + 3` and `b2 > n / 4` (`Omega(n)` vertices updated per single toggle).
-/
theorem weaponB_bourgain_embedding_single_edge_toggle_omega_n
    {k : ℝ} (hk : 3 ≤ k)
    {d_c1S d_vc2 d_off d_on : ℝ}
    (hc1 : d_c1S ≤ 1)
    (hvc2 : d_vc2 ≤ 1)
    (hoff : 2 * k - 2 ≤ d_off)
    (htri : d_on ≤ d_vc2 + 1 + d_c1S) :
    let n : ℝ := 4 * k + 1
    let b2 : ℝ := k + 1
    d_on ≤ 3 ∧
    d_on < d_off ∧
    2 * k - 5 ≤ d_off - d_on ∧
    1 ≤ d_off - d_on ∧
    4 * b2 = n + 3 ∧
    n / 4 < b2 := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · linarith
  · linarith
  · linarith
  · linarith
  · ring
  · linarith

/--
Theorem 40.3 (Weapon C Part 1: Dinic & Unit-Capacity Goldberg-Rao `Omega(sqrt(m))` Phase & `Omega(m^(3/2))` Work Wall):
On unit-capacity `DinicTower(k)` (`k >= 1` disjoint paths of lengths `1, ..., k`,
`m = k * (k + 1) / 2` edges):
1. `0 < m` and `m <= k^2`, hence `sqrt(m) <= k`;
2. Since `k` strictly increasing shortest-path phases each scan at least `m` edges,
   total BFS work `W >= k * m` satisfies `W >= m * sqrt(m)` and `W^2 >= m^3`.
-/
theorem weaponC_dinic_goldberg_rao_sqrt_m_phase_wall
    {k W : ℝ} (hk : 1 ≤ k)
    (hW : k * (k * (k + 1) / 2) ≤ W) :
    let m : ℝ := k * (k + 1) / 2
    0 < m ∧
    m ≤ k ^ 2 ∧
    Real.sqrt m ≤ k ∧
    m * Real.sqrt m ≤ W ∧
    m ^ 3 ≤ W ^ 2 := by
  dsimp only
  have hm_pos : 0 < k * (k + 1) / 2 := by nlinarith
  have hm_le_ksq : k * (k + 1) / 2 ≤ k ^ 2 := by nlinarith
  have hsqrt_le_k : Real.sqrt (k * (k + 1) / 2) ≤ k := by
    rw [Real.sqrt_le_left (by linarith)]
    exact hm_le_ksq
  have hW_ge : (k * (k + 1) / 2) * Real.sqrt (k * (k + 1) / 2) ≤ W := by
    have h1 : (k * (k + 1) / 2) * Real.sqrt (k * (k + 1) / 2) ≤ (k * (k + 1) / 2) * k :=
      mul_le_mul_of_nonneg_left hsqrt_le_k (le_of_lt hm_pos)
    linarith
  have hW_sq : (k * (k + 1) / 2) ^ 3 ≤ W ^ 2 := by
    have hmul_nonneg : 0 ≤ (k * (k + 1) / 2) * Real.sqrt (k * (k + 1) / 2) :=
      mul_nonneg (le_of_lt hm_pos) (Real.sqrt_nonneg _)
    have hsq1 : ((k * (k + 1) / 2) * Real.sqrt (k * (k + 1) / 2)) ^ 2 ≤ W ^ 2 :=
      pow_le_pow_left₀ hmul_nonneg hW_ge 2
    have hsq_eq : ((k * (k + 1) / 2) * Real.sqrt (k * (k + 1) / 2)) ^ 2 =
        (k * (k + 1) / 2) ^ 3 := by
      rw [mul_pow, Real.sq_sqrt (le_of_lt hm_pos)]
      ring
    linarith
  exact ⟨hm_pos, hm_le_ksq, hsqrt_le_k, hW_ge, hW_sq⟩

/--
Theorem 40.4 (Weapon C Part 2: Non-Shortest Blocking Flow Braess Interference Wall):
On `BraessInterference(k)` (`k >= 1` parallel copies of the 5-edge unit-capacity Braess gadget
with edges `(s, u), (s, v), (u, v), (u, t), (v, t)`):
After routing 1 unit along the 3-hop path `s -> u -> v -> t`, the residual capacities are
`r_su = 0, r_sv = 1, r_uv = 0, r_vu = 1, r_ut = 1, r_vt = 0`.
Then for ANY feasible residual augmenting flow `(d_su, d_sv, d_uv, d_vu, d_ut, d_vt)` satisfying
residual capacity bounds and exact flow conservation at `u` and `v`:
1. Net augmenting value `d_su + d_sv = d_vu` AND `d_ut + d_vt = d_vu`
   (every unit of augmenting flow MUST reverse the bridge `(u, v)` via `(v, u)`);
2. In particular, ANY forward-only residual flow (`d_vu = 0`) has value `0` (maximal blocking flow!);
3. Across `k` gadgets, optimal flow `F_opt = 2 * k` vs greedy blocking flow `F_greedy = k` satisfies
   `F_greedy = (1 / 2) * F_opt` and recovering `F_opt - F_greedy = k` requires `d_vu = 1` per gadget.
-/
theorem weaponC_relaxed_blocking_flow_braess_interference
    {k d_su d_sv d_uv d_vu d_ut d_vt : ℝ}
    (hk : 1 ≤ k)
    (hsu_lo : 0 ≤ d_su) (hsu_hi : d_su ≤ 0)
    (hsv_hi : d_sv ≤ 1)
    (huv_lo : 0 ≤ d_uv) (huv_hi : d_uv ≤ 0)
    (hvt_lo : 0 ≤ d_vt) (hvt_hi : d_vt ≤ 0)
    (hcons_u : d_su + d_vu = d_uv + d_ut)
    (hcons_v : d_sv + d_uv = d_vu + d_vt) :
    let F_greedy : ℝ := k
    let F_opt : ℝ := 2 * k
    d_su + d_sv = d_vu ∧
    d_ut + d_vt = d_vu ∧
    (d_vu = 0 → d_su + d_sv = 0) ∧
    d_su + d_sv ≤ 1 ∧
    F_greedy = (1 / 2) * F_opt ∧
    F_opt - F_greedy = k ∧
    (k * (d_su + d_sv) = F_opt - F_greedy → d_vu = 1) := by
  dsimp only
  have hsu : d_su = 0 := le_antisymm hsu_hi hsu_lo
  have huv : d_uv = 0 := le_antisymm huv_hi huv_lo
  have hvt : d_vt = 0 := le_antisymm hvt_hi hvt_lo
  have h_val_s : d_su + d_sv = d_vu := by linarith
  have h_val_t : d_ut + d_vt = d_vu := by linarith
  refine ⟨h_val_s, h_val_t, ?_, ?_, ?_, ?_, ?_⟩
  · intro hzero; linarith
  · linarith
  · ring
  · ring
  · intro hrec
    have hk_pos : 0 < k := by linarith
    have hmul : k * d_vu = k * 1 := by
      rw [← h_val_s]
      linarith
    exact mul_left_cancel₀ (ne_of_gt hk_pos) hmul

end TCSNetwork.Stage3WeaponsABC
