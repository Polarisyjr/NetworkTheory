#!/usr/bin/env python3
"""
Phase 30 Sprint — TESTING WHETHER `GlobalTotalStretch 1-Swap` HAS AN UNBOUNDED-RATIO
STRICT 1-SWAP LOCAL MINIMUM!

Constructs and tests `TwoScaleLocalMinGadget(M)` (only n = 5 vertices, m = 7 edges, OR a simple
graph with star-clusters of size M!):
  Let's first search small weighted graphs (n = 5..8) to find the CLEANEST, MOST ELEMENTARY
  strict 1-swap local minimum T_loc of Total Stretch Phi_str(T) = sum_e ell_T(e) / w(e),
  and verify its stretch ratio Phi_str(T_loc) / Phi_str(T_opt) scales as Omega(M) -> infinity!
"""
import math
import itertools
import numpy as np


def all_spanning_trees(n, edges):
    """Enumerate all spanning trees of small graph (n <= 6)."""
    m = len(edges)
    trees = []
    for comb in itertools.combinations(range(m), n - 1):
        # Check connectivity via union-find
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for idx in comb:
            u, v = edges[idx]
            ru, rv = find(u), find(v)
            if ru == rv:
                ok = False
                break
            par[ru] = rv
        if ok:
            trees.append(frozenset(comb))
    return trees


def total_stretch(n, edges, weights, tree_set):
    """Exact total stretch sum_e dist_T(u, v) / w(e)."""
    adj = [[] for _ in range(n)]
    for idx in tree_set:
        u, v = edges[idx]
        w = weights[idx]
        adj[u].append((v, w))
        adj[v].append((u, w))
    # All-pairs tree distances by BFS from each node (n <= 10!)
    dist = [[0.0] * n for _ in range(n)]
    for s in range(n):
        stack = [(s, -1, 0.0)]
        while stack:
            u, p, d = stack.pop()
            dist[s][u] = d
            for v, w in adj[u]:
                if v != p:
                    stack.append((v, u, d + w))
    return sum(dist[u][v] / weights[idx] for idx, (u, v) in enumerate(edges))


def find_worst_1swap_local_min():
    """
    Search over K_5 (n=5, m=10) with random log-scale weights to discover if strict 1-swap local
    minima with huge ratio Phi(T_loc)/Phi(T_opt) exist!
    """
    n = 5
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    trees = all_spanning_trees(n, edges)
    # Build 1-swap adjacency among trees
    adj_t = {t: [] for t in trees}
    for i, t1 in enumerate(trees):
        for j in range(i + 1, len(trees)):
            t2 = trees[j]
            if len(t1 ^ t2) == 2:
                adj_t[t1].append(t2)
                adj_t[t2].append(t1)

    rng = np.random.default_rng(7)
    best_ratio = 1.0
    best_info = None
    for trial in range(400):
        # Random weights spanning [1, 1000]
        w = 10.0 ** rng.uniform(0.0, 3.0, size=len(edges))
        vals = {t: total_stretch(n, edges, w, t) for t in trees}
        t_opt = min(trees, key=lambda t: vals[t])
        v_opt = vals[t_opt]
        for t in trees:
            if t == t_opt:
                continue
            # Check if STRICT 1-swap local minimum!
            if all(vals[nb] > vals[t] + 1e-9 for nb in adj_t[t]):
                ratio = vals[t] / v_opt
                if ratio > best_ratio:
                    best_ratio = ratio
                    best_info = (w.copy(), t, vals[t], t_opt, v_opt)

    print(f"=== Search on K_5 (400 random weightings): Best strict 1-swap local min ratio = {best_ratio:.2f}x ===")
    if best_info is not None:
        w, t_loc, v_loc, t_opt, v_opt = best_info
        print("Edges & weights:", [(edges[i], round(float(w[i]), 2)) for i in range(len(edges))])
        print("T_loc edges:", [edges[i] for i in sorted(t_loc)], f"Phi = {v_loc:.2f}")
        print("T_opt edges:", [edges[i] for i in sorted(t_opt)], f"Phi = {v_opt:.2f}")
        print("Common edges:", [edges[i] for i in sorted(t_loc & t_opt)])
        print("T_loc \\ T_opt:", [edges[i] for i in sorted(t_loc - t_opt)])
        print("T_opt \\ T_loc:", [edges[i] for i in sorted(t_opt - t_loc)])


def verify_explicit_parametric_1swap_local_min():
    """
    EXPLICIT 5-VERTEX PARAMETRIC FAMILY `FiveVertex1SwapLock(M)` (ONLY n = 5, m = 7, weights in {1, M, M^2}!!):
    Let's test if we can construct an explicit closed-form 5-vertex (or 4-vertex!) graph with
    strict 1-swap local minimum ratio Theta(M) -> infinity!
    Check the structure discovered by K_5 search above, and test an explicit clean 4/5-vertex gadget:
      Vertices: 0, 1, 2, 3 (ONLY 4 VERTICES? Wait: K_4 has 16 spanning trees!).
      Let's test K_4 first too!
    """
    n = 4
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    trees = all_spanning_trees(n, edges)
    adj_t = {t: [] for t in trees}
    for i, t1 in enumerate(trees):
        for j in range(i + 1, len(trees)):
            t2 = trees[j]
            if len(t1 ^ t2) == 2:
                adj_t[t1].append(t2)
                adj_t[t2].append(t1)
    rng = np.random.default_rng(13)
    best_r4 = 1.0
    best4 = None
    for _ in range(500):
        w = 10.0 ** rng.uniform(0.0, 4.0, size=len(edges))
        vals = {t: total_stretch(n, edges, w, t) for t in trees}
        t_opt = min(trees, key=lambda t: vals[t])
        v_opt = vals[t_opt]
        for t in trees:
            if t != t_opt and all(vals[nb] > vals[t] + 1e-9 for nb in adj_t[t]):
                r = vals[t] / v_opt
                if r > best_r4:
                    best_r4 = r
                    best4 = (w.copy(), t, vals[t], t_opt, v_opt)
    print(f"\n=== Search on K_4 (500 random weightings): Best strict 1-swap local min ratio = {best_r4:.2f}x ===")
    if best4 is not None:
        w, t_loc, v_loc, t_opt, v_opt = best4
        print("Edges & weights:", [(edges[i], round(float(w[i]), 2)) for i in range(len(edges))])
        print("T_loc edges:", [edges[i] for i in sorted(t_loc)], f"Phi = {v_loc:.2f}")
        print("T_opt edges:", [edges[i] for i in sorted(t_opt)], f"Phi = {v_opt:.2f}")


def main():
    verify_explicit_parametric_1swap_local_min()
    find_worst_1swap_local_min()


if __name__ == "__main__":
    main()
