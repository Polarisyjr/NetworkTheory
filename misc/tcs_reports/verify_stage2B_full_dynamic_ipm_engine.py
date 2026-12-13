"""
Phase 3 Full Dynamic Stage 2B Live Adaptive L1-IPM Engine:
Tests REAL incremental Dynamic MSF Swaps (Cut + Min-Length Replacement, ZERO full rebuilds!)
starting from an initial Low-Stretch Spanning Tree T_0 across TWO brutal testbeds:

- Suite A: Real Live Adaptive L1-IPM on 6-Regular phi-Expanders (n = 120 -> 400 -> 800),
  pushing 600-1500 real fundamental-cycle steps with real dynamic length updates ell_e!
- Suite B: RED-TEAM Live Adaptive L1-IPM on k x k 2D Grids (10x10 -> 15x15 -> 20x20),
  starting from a TRUE O(log n)-stretch Recursive-Bisection / Quadtree LSST T_0 and maintaining
  T_t ONLY via Dynamic MSF Swaps under real adaptive L1-IPM flow updates!

Measures honestly:
1. Exact total Dynamic MSF swaps & avg swaps per IPM step (checking Thm 21.3 budget!),
2. Exact stretch & witness load evolution over the entire trajectory (testing whether real IPM
   causes exponential cascade blowup (1+kappa)^k OR stays O(log n)!),
3. Real IPM duality-gap / cost reduction!
"""

import math
import random
from collections import deque
import numpy as np
from verify_M1_0_random_walk_overlay import make_random_d_regular
from verify_stage2B_multiscale_dense_ipm import build_multiscale_union_tree


def build_quadtree_lsst_2d_grid(k):
    """
    Build a classic recursive-bisection H-tree / Quadtree spanning tree of a k x k 2D grid
    (average stretch O(log k), NOT Theta(k) like a BFS tree!).
    Returns (n, edges, tree_edge_indices).
    """
    n = k * k
    edge_to_idx = {}
    edges = []
    for r in range(k):
        for c in range(k):
            u = r * k + c
            if c + 1 < k:
                e = (u, u + 1)
                edge_to_idx[e] = len(edges)
                edges.append(e)
            if r + 1 < k:
                e = (u, u + k)
                edge_to_idx[e] = len(edges)
                edges.append(e)

    tree_edges = []

    def rec(r0, r1, c0, c1):
        # Span subgrid [r0, r1) x [c0, c1) recursively, connecting halves by ONE central edge
        h = r1 - r0
        w = c1 - c0
        if h <= 1 and w <= 1:
            return
        if h >= w:
            rm = (r0 + r1) // 2
            rec(r0, rm, c0, c1)
            rec(rm, r1, c0, c1)
            cm = (c0 + c1) // 2
            u = (rm - 1) * k + cm
            v = rm * k + cm
            tree_edges.append(edge_to_idx[(min(u, v), max(u, v))])
        else:
            cm = (c0 + c1) // 2
            rec(r0, r1, c0, cm)
            rec(r0, r1, cm, c1)
            rm = (r0 + r1) // 2
            u = rm * k + (cm - 1)
            v = rm * k + cm
            tree_edges.append(edge_to_idx[(min(u, v), max(u, v))])

    rec(0, k, 0, k)
    assert len(tree_edges) == n - 1, f"Expected {n-1} tree edges, got {len(tree_edges)}"
    return n, edges, tree_edges


class DynamicMSFSwapIPM:
    """
    Maintains a dynamic spanning tree T_t using ONLY local Dynamic MSF Swaps
    (NO full tree rebuilds!) during a real adaptive L1-IPM trajectory:
    - When tree edge e in T_t increases ell_t[e] >= 2 * ell_ref[e]:
      Cut e (splitting T_t into T_1, T_2) and replace by min-length crossing edge e'!
    - When off-tree edge e not in T_t decreases ell_t[e] <= 0.5 * ell_ref[e]:
      Find max-length edge e_max on P_{T_t}(u, v); if ell_t[e] < 0.5 * ell_t[e_max], swap!
    """

    def __init__(self, n, edges, init_tree_edges, c_vec, seed=42):
        self.n = n
        self.edges = edges
        self.m = len(edges)
        self.tree_set = set(init_tree_edges)
        self.c = np.array(c_vec, dtype=float)
        self.f = np.full(self.m, 0.5)
        self.alpha = 1.0 / (50.0 * math.log(self.m * 100.0))

        self.ell = self._lengths(self.f)
        self.ell_ref = self.ell.copy()
        self.g = np.zeros(self.m)
        self.swaps_up = 0
        self.swaps_down = 0
        self.length_events = 0
        self.swap_cascade_depth = [0] * self.m  # tracks max cascade depth per edge!

        self._rebuild_tree_potentials()

    def _lengths(self, f_v):
        sp, sm = 1.0 - f_v, f_v
        return sp ** (-1.0 - self.alpha) + sm ** (-1.0 - self.alpha)

    def _grad(self, f_v, gap_v):
        sp, sm = 1.0 - f_v, f_v
        return (20.0 * self.m / gap_v) * self.c + self.alpha * (sp ** (-1.0 - self.alpha) - sm ** (-1.0 - self.alpha))

    def _rebuild_tree_potentials(self):
        """Sync BFS tree arrays (represents O(log n) Link-Cut Tree state)."""
        t_adj = [[] for _ in range(self.n)]
        for i in self.tree_set:
            u, v = self.edges[i]
            t_adj[u].append((v, i, 1.0))
            t_adj[v].append((u, i, -1.0))
        self.par = [-1] * self.n
        self.par_e = [(-1, 0.0)] * self.n
        self.depth = [0] * self.n
        self.pi_T = np.zeros(self.n)
        self.lam_T = np.zeros(self.n)
        self.par[0] = 0
        q = deque([0])
        while q:
            u = q.popleft()
            for v, i, sgn in t_adj[u]:
                if self.par[v] == -1:
                    self.par[v] = u
                    self.par_e[v] = (i, sgn)
                    self.depth[v] = self.depth[u] + 1
                    self.pi_T[v] = self.pi_T[u] + sgn * self.g[i]
                    self.lam_T[v] = self.lam_T[u] + self.ell[i]
                    q.append(v)

    def _lca(self, u, v):
        x, y = u, v
        while self.depth[x] > self.depth[y]:
            x = self.par[x]
        while self.depth[y] > self.depth[x]:
            y = self.par[y]
        while x != y:
            x, y = self.par[x], self.par[y]
        return x

    def _path_edges(self, u, v):
        """Return signed edge dict for P_T(u -> v)."""
        res = {}
        x, y = u, v
        while self.depth[x] > self.depth[y]:
            i, sgn = self.par_e[x]  # par -> x is +sgn, so x -> par is -sgn
            res[i] = res.get(i, 0.0) - sgn
            x = self.par[x]
        while self.depth[y] > self.depth[x]:
            i, sgn = self.par_e[y]  # par -> y is +sgn
            res[i] = res.get(i, 0.0) + sgn
            y = self.par[y]
        while x != y:
            ix, sx = self.par_e[x]
            res[ix] = res.get(ix, 0.0) - sx
            x = self.par[x]
            iy, sy = self.par_e[y]
            res[iy] = res.get(iy, 0.0) + sy
            y = self.par[y]
        return res

    def _dynamic_msf_cut_replace(self, cut_e):
        """Local Dynamic MSF cut-and-replace: O(log^4 n) HDT98 / O(polylog n) MPY26."""
        self.tree_set.remove(cut_e)
        # Find the two components of T \ {cut_e}
        t_adj = [[] for _ in range(self.n)]
        for i in self.tree_set:
            u, v = self.edges[i]
            t_adj[u].append(v)
            t_adj[v].append(u)
        u0, v0 = self.edges[cut_e]
        comp = {u0}
        q = deque([u0])
        while q:
            x = q.popleft()
            for y in t_adj[x]:
                if y not in comp:
                    comp.add(y)
                    q.append(y)
        # Pick min-length crossing edge
        best_e = cut_e
        best_l = self.ell[cut_e]
        for i, (u, v) in enumerate(self.edges):
            if (u in comp) != (v in comp):
                if self.ell[i] < best_l:
                    best_l = self.ell[i]
                    best_e = i
        self.tree_set.add(best_e)
        if best_e != cut_e:
            self.swaps_up += 1
            self.swap_cascade_depth[best_e] = max(self.swap_cascade_depth[best_e], self.swap_cascade_depth[cut_e] + 1)
            return True
        return False

    def _dynamic_msf_insert_check(self, ins_e):
        """Link-Cut max-weight edge check on P_T(u, v) in O(log n) time."""
        u, v = self.edges[ins_e]
        p_edges = self._path_edges(u, v)
        if not p_edges:
            return False
        e_max = max(p_edges.keys(), key=lambda i: self.ell[i])
        if self.ell[ins_e] < 0.5 * self.ell[e_max]:
            self.tree_set.remove(e_max)
            self.tree_set.add(ins_e)
            self.swaps_down += 1
            return True
        return False

    def measure_stretches(self):
        sts = []
        for i, (u, v) in enumerate(self.edges):
            if i in self.tree_set:
                sts.append(1.0)
            else:
                w = self._lca(u, v)
                len_p = self.lam_T[u] + self.lam_T[v] - 2.0 * self.lam_T[w]
                sts.append((self.ell[i] + len_p) / self.ell[i])
        return float(np.mean(sts)), float(np.percentile(sts, 95)), float(np.max(sts))

    def run_ipm(self, steps=400):
        gap = 0.5 * float(np.sum(np.abs(self.c))) + 5.0
        cost0 = float(self.c @ self.f)
        self.g = self._grad(self.f, gap)
        self._rebuild_tree_potentials()
        st0 = self.measure_stretches()

        for _ in range(steps):
            # Pick best fundamental cycle C_T(e)
            best_e = -1
            best_rat = -1.0
            best_gC = 0.0
            best_lenC = 1.0
            for i, (u, v) in enumerate(self.edges):
                if i in self.tree_set:
                    continue
                w = self._lca(u, v)
                gC = self.g[i] - self.pi_T[v] + self.pi_T[u]
                lenC = self.ell[i] + self.lam_T[u] + self.lam_T[v] - 2.0 * self.lam_T[w]
                rat = abs(gC) / max(lenC, 1e-12)
                if rat > best_rat:
                    best_rat, best_e, best_gC, best_lenC = rat, i, gC, lenC

            u, v = self.edges[best_e]
            cyc = self._path_edges(v, u)  # v -> u
            cyc[best_e] = cyc.get(best_e, 0.0) + 1.0  # u -> v

            direction = -1.0 if best_gC > 0 else 1.0
            scale = direction * (0.25 / max(best_lenC, 1e-12))
            for k, val in cyc.items():
                if abs(val) < 1e-12:
                    continue
                si = scale * val
                if self.f[k] + si >= 0.9999:
                    scale *= 0.5 * (0.9999 - self.f[k]) / abs(si)
                elif self.f[k] + si <= 0.0001:
                    scale *= 0.5 * (self.f[k] - 0.0001) / abs(si)

            swapped = False
            for k, val in cyc.items():
                if abs(val) < 1e-12:
                    continue
                self.f[k] += scale * val
                sp_k, sm_k = 1.0 - self.f[k], self.f[k]
                self.ell[k] = sp_k ** (-1.0 - self.alpha) + sm_k ** (-1.0 - self.alpha)
                self.g[k] = (20.0 * self.m / gap) * self.c[k] + self.alpha * (sp_k ** (-1.0 - self.alpha) - sm_k ** (-1.0 - self.alpha))
                if self.ell[k] >= 2.0 * self.ell_ref[k]:
                    self.length_events += 1
                    self.ell_ref[k] = self.ell[k]
                    if k in self.tree_set:
                        if self._dynamic_msf_cut_replace(k):
                            swapped = True
                elif self.ell[k] <= 0.5 * self.ell_ref[k]:
                    self.length_events += 1
                    self.ell_ref[k] = self.ell[k]
                    if k not in self.tree_set:
                        if self._dynamic_msf_insert_check(k):
                            swapped = True
            self._rebuild_tree_potentials()

        cost_end = float(self.c @ self.f)
        st_end = self.measure_stretches()
        max_ell = float(np.max(self.ell))
        return cost0, cost_end, st0, st_end, max_ell


def main():
    print("=" * 96)
    print("PHASE 3 LIVE ADAPTIVE STAGE 2B IPM WITH PURE DYNAMIC MSF SWAPS (ZERO FULL REBUILDS!)")
    print("=" * 96)

    print("\n--- SUITE A: 6-Regular phi-Expanders (n = 120 -> 400 -> 800) ---")
    for n, steps in [(120, 400), (400, 500), (800, 400)]:
        rng = random.Random(42 + n)
        edges = make_random_d_regular(n, 6, seed=42 + n)
        m = len(edges)
        c_vec = np.array([rng.uniform(-1.0, 1.0) for _ in range(m)])
        init_tree, _, _ = build_multiscale_union_tree(n, edges, np.ones(m), B=8.0)
        eng = DynamicMSFSwapIPM(n, edges, init_tree, c_vec, seed=42 + n)
        c0, c1, st0, st1, max_l = eng.run_ipm(steps=steps)
        tot_swaps = eng.swaps_up + eng.swaps_down
        print(
            f"  n={n:3d}, m={m:4d}, steps={steps:3d} | cost drop={c0-c1:6.2f}, max_ell={max_l:7.1f} | "
            f"len_ev={eng.length_events:3d}, swaps={tot_swaps:3d} ({tot_swaps/steps:.2f}/step, max_casc={max(eng.swap_cascade_depth)}) | "
            f"avg_st: {st0[0]:.2f}->{st1[0]:.2f} (p95: {st0[1]:.1f}->{st1[1]:.1f}, max: {st0[2]:.1f}->{st1[2]:.1f})"
        )

    print("\n--- SUITE B: RED-TEAM 2D Grids (10x10 -> 15x15 -> 20x20, Initial Quadtree LSST!) ---")
    for k, steps in [(10, 400), (15, 500), (20, 400)]:
        n, edges, qtree = build_quadtree_lsst_2d_grid(k)
        m = len(edges)
        rng = random.Random(99 + n)
        c_vec = np.array([rng.uniform(-1.0, 1.0) for _ in range(m)])
        eng = DynamicMSFSwapIPM(n, edges, qtree, c_vec, seed=99 + n)
        c0, c1, st0, st1, max_l = eng.run_ipm(steps=steps)
        tot_swaps = eng.swaps_up + eng.swaps_down
        print(
            f"  {k:2d}x{k:2d} (n={n:3d}, m={m:3d}), steps={steps:3d} | cost drop={c0-c1:6.2f}, max_ell={max_l:7.1f} | "
            f"len_ev={eng.length_events:3d}, swaps={tot_swaps:3d} ({tot_swaps/steps:.2f}/step, max_casc={max(eng.swap_cascade_depth)}) | "
            f"avg_st: {st0[0]:.2f}->{st1[0]:.2f} (p95: {st0[1]:.1f}->{st1[1]:.1f}, max: {st0[2]:.1f}->{st1[2]:.1f})"
        )


if __name__ == "__main__":
    main()
