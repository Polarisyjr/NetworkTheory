"""
Stage 2B Dense-Saturation Multi-Super-Scale Diagnostic (Testing Module 19 + Gap 3!):
Builds the SINGLE-TREE Multi-Super-Scale Union Forest T = F_0 U F_1 U ... U F_{S-1}
on a REAL dense-saturation Stage 2B L1-IPM trajectory (driving >75% of edges of a 6-regular
expander from ell=4 up to ell > 10^4 across multiple length orders of magnitude!):

Directly measures:
1. Exact average & worst-case weighted stretch of T = F_0 U ... U F_{S-1} across all edges!
2. Exact witness-specific load ratio: (sum_e |c*_e| * ||L C_T(e)||_1) / ||L c*||_1!
3. Exact best fundamental-cycle min-ratio on T vs true exact OPT (Bellman-Ford)!
4. Gap 3 diagnostic: how large are the intra-super-scale diameters D_s in G^(s) when 75%+
   of edges saturate (checking whether real dense IPM saturation stays low-diameter per
   super-scale OR creates 2D-grid-like intra-scale long paths!), and how many edges migrate
   across super-scale boundaries per IPM step!
"""

import math
import random
from collections import deque
import numpy as np
from verify_M1_0_random_walk_overlay import make_random_d_regular
from verify_stage2B_core_cut_live_ipm import exact_min_ratio_bellman_ford_check


class UnionFind:
    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.sz[ra] < self.sz[rb]:
            ra, rb = rb, ra
        self.p[rb] = ra
        self.sz[ra] += self.sz[rb]
        return True


def build_multiscale_union_tree(n, edges, ell, B=8.0):
    """
    Build single spanning tree T = F_0 U F_1 U ... U F_{S-1} scale-by-scale:
    At each super-scale s (ell_e in [ell_min * B^s, ell_min * B^(s+1))):
    - Form contracted graph G^(s) on current UF components,
    - Run BFS spanning forest F_s on G^(s) (minimizing intra-super-scale hop diameter D_s!),
    - Add original edges of F_s into single spanning tree T!
    Returns (tree_edge_indices, per_scale_hop_diams, edge_scales).
    """
    ell_min = float(np.min(ell))
    m = len(edges)
    scales = [int(max(0, math.floor(math.log(max(1.0, ell[i] / ell_min)) / math.log(B)))) for i in range(m)]
    max_s = max(scales)

    uf = UnionFind(n)
    tree_edges = []
    scale_diams = {}

    for s in range(max_s + 1):
        # Collect edges at super-scale s connecting distinct current components
        comp_adj = {}
        for i in range(m):
            if scales[i] == s:
                u, v = edges[i]
                ru, rv = uf.find(u), uf.find(v)
                if ru != rv:
                    comp_adj.setdefault(ru, []).append((rv, i))
                    comp_adj.setdefault(rv, []).append((ru, i))
        if not comp_adj:
            continue
        # BFS spanning forest on contracted graph G^(s) to minimize intra-scale hop diameter!
        vis = set()
        max_hop_d = 0
        for start in list(comp_adj.keys()):
            if start in vis:
                continue
            vis.add(start)
            dist = {start: 0}
            q = deque([start])
            while q:
                x = q.popleft()
                for y, eidx in comp_adj[x]:
                    if y not in vis:
                        vis.add(y)
                        dist[y] = dist[x] + 1
                        max_hop_d = max(max_hop_d, dist[y])
                        tree_edges.append(eidx)
                        q.append(y)
            # Merge all vertices in this BFS component in UF
            for node in dist:
                uf.union(start, node)
        scale_diams[s] = max_hop_d

    return tree_edges, scale_diams, scales


def evaluate_tree_metrics(n, edges, tree_edges, g, ell, witness_c):
    """Compute exact fundamental-cycle ratios, average stretch, and witness load on single tree T."""
    m = len(edges)
    t_adj = [[] for _ in range(n)]
    for i in tree_edges:
        u, v = edges[i]
        t_adj[u].append((v, i, 1.0))
        t_adj[v].append((u, i, -1.0))

    # Root T at 0, compute depth, parent, pi_T (gradient potential), lam_T (weighted length potential)
    par = [-1] * n
    par_e = [(-1, 0.0)] * n
    depth = [0] * n
    pi_T = np.zeros(n)
    lam_T = np.zeros(n)
    par[0] = 0
    q = deque([0])
    while q:
        u = q.popleft()
        for v, i, sgn in t_adj[u]:
            if par[v] == -1:
                par[v] = u
                par_e[v] = (i, sgn)
                depth[v] = depth[u] + 1
                pi_T[v] = pi_T[u] + sgn * g[i]
                lam_T[v] = lam_T[u] + ell[i]
                q.append(v)

    def lca(u, v):
        x, y = u, v
        while depth[x] > depth[y]:
            x = par[x]
        while depth[y] > depth[x]:
            y = par[y]
        while x != y:
            x, y = par[x], par[y]
        return x

    tree_set = set(tree_edges)
    stretches = []
    best_ratio = 0.0
    wit_load = 0.0
    wit_L1 = float(np.sum(ell * np.abs(witness_c)))

    for i, (u, v) in enumerate(edges):
        if i in tree_set:
            stretches.append(1.0)
            continue
        w = lca(u, v)
        # Exact cycle C_T(i): u -> v (+g[i]), v -> w -> u (-pi_T[v] + pi_T[u])
        gC = g[i] - pi_T[v] + pi_T[u]
        lenC = ell[i] + lam_T[u] + lam_T[v] - 2.0 * lam_T[w]
        stretches.append(lenC / ell[i])
        best_ratio = max(best_ratio, abs(gC) / max(lenC, 1e-12))
        wit_load += abs(witness_c[i]) * lenC

    return float(np.mean(stretches)), float(np.max(stretches)), wit_load / max(wit_L1, 1e-12), best_ratio


def run_dense_saturation_diagnostic():
    print("=" * 94)
    print("STAGE 2B DENSE-SATURATION MULTI-SUPER-SCALE UNION TREE DIAGNOSTIC (Module 19 + Gap 3)")
    print("=" * 94)
    for n in [120, 400]:
        rng = random.Random(123 + n)
        edges = make_random_d_regular(n, 6, seed=123 + n)
        m = len(edges)
        B_mat = np.zeros((m, n))
        for i, (u, v) in enumerate(edges):
            B_mat[i, u] = 1.0
            B_mat[i, v] = -1.0

        c = np.array([rng.uniform(-1.0, 1.0) for _ in range(m)])
        f = np.full(m, 0.5)
        alpha = 1.0 / (50.0 * math.log(m * 100.0))

        prev_scales = None
        print(f"\n--- 6-Regular Expander n={n}, m={m} (Super-scale spacing B=8) ---")
        for step in range(25):
            sp, sm = 1.0 - f, f
            ell = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
            inv_ell = 1.0 / ell
            B_w = inv_ell[:, None] * B_mat
            L_w = B_w.T @ B_w
            evals, evecs = np.linalg.eigh(L_w)
            inv_ev = np.where(evals > 1e-12, 1.0 / evals, 0.0)
            Lw_pinv = (evecs * inv_ev) @ evecs.T

            g = 10.0 * c + alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))
            g_hat = g * inv_ell
            h = g_hat - B_w @ (Lw_pinv @ (B_w.T @ g_hat))
            delta = -(inv_ell * h)  # exact circulation witness!

            tree_edges, scale_diams, scales = build_multiscale_union_tree(n, edges, ell, B=8.0)
            migrated = 0 if prev_scales is None else sum(1 for a, b in zip(prev_scales, scales) if a != b)
            prev_scales = scales

            if step in [0, 5, 10, 15, 20, 24]:
                avg_st, max_st, wit_fac, best_rat = evaluate_tree_metrics(n, edges, tree_edges, g, ell, delta)
                opt_rat = exact_min_ratio_bellman_ford_check(n, edges, g, ell) if n == 120 else -1.0
                sat_cnt = int(np.sum(ell > 100.0))
                max_hop_d = max(scale_diams.values()) if scale_diams else 0
                opt_str = f" | OPT={opt_rat:.3f} ({opt_rat/max(best_rat,1e-9):.2f}x)" if opt_rat > 0 else ""
                print(
                    f"  step={step:2d} | sat(>100)={sat_cnt:4d}/{m} | max_ell={np.max(ell):8.1f} | "
                    f"scales={len(scale_diams)}, max_intra_D={max_hop_d:2d}, mig={migrated:3d} | "
                    f"avg_st={avg_st:5.2f}, wit_load={wit_fac:5.2f}x | best_rat={best_rat:.3f}{opt_str}"
                )

            # Take real interior step toward optimal vertex
            max_step = 1e9
            for i in range(m):
                if delta[i] > 1e-15:
                    max_step = min(max_step, 0.4 * (1.0 - f[i]) / delta[i])
                elif delta[i] < -1e-15:
                    max_step = min(max_step, 0.4 * f[i] / (-delta[i]))
            f = f + max_step * delta


if __name__ == "__main__":
    run_dense_saturation_diagnostic()
