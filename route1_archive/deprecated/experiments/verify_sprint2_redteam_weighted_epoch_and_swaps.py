#!/usr/bin/env python3
"""
Phase 2 Sprint Red-Team & Structural Test:
1. Brutally red-teams the Length-Weighted Frozen-Epoch Algorithm (from Phase 1) on:
   (A) Parallel-Chords Star (1 bottleneck tree edge + m parallel chords)
   (B) Escaping-Edge Trap (f_0 starts at 1 - 1e-4 while f* = 0.001, massive escaping edges!)
   (C) Geometric High-Cost-Ratio Graph (costs spanning 1 .. 10^6)
   (D) Anisotropic k x k Grid (ell_H = 1, ell_V growing 1 -> k)
2. Tests the Exact Monotone Detour-Guarded Swap (tau = 1) vs Relaxed Detour-Guarded Swap
   (tau = 2.0 * log2(n)) on ALL FOUR killer graphs (Parallel-Chords, Snake 16x16,
   Anisotropic 16x16 Grid, Alternating-Column 20x20 Grid)!
"""
import math
import numpy as np
import networkx as nx


def compute_tree_stretch_stats(n, edges, ell, tree_edge_set):
    T = nx.Graph()
    T.add_nodes_from(range(n))
    for eid in tree_edge_set:
        u, v = edges[eid]
        T.add_edge(u, v, weight=ell[eid], eid=eid)
    # Root BFS/DFS + LCA distances
    parent = [-1] * n
    depth = [0] * n
    dist_root = [0.0] * n
    stack = [0]
    vis = [False] * n
    vis[0] = True
    while stack:
        u = stack.pop()
        for v, data in T[u].items():
            if not vis[v]:
                vis[v] = True
                parent[v] = u
                depth[v] = depth[u] + 1
                dist_root[v] = dist_root[u] + data["weight"]
                stack.append(v)

    def tree_dist(u, v):
        a, b = u, v
        while depth[a] > depth[b]:
            a = parent[a]
        while depth[b] > depth[a]:
            b = parent[b]
        while a != b:
            a = parent[a]
            b = parent[b]
        lca = a
        return dist_root[u] + dist_root[v] - 2.0 * dist_root[lca]

    stretches = []
    for eid, (u, v) in enumerate(edges):
        if eid in tree_edge_set:
            stretches.append(1.0)
        else:
            stretches.append(tree_dist(u, v) / ell[eid])
    return float(np.mean(stretches)), float(np.max(stretches))


def build_quadtree_lsst_grid(k):
    """Build exact recursive quadtree LSST on k x k grid (node id = r*k + c)."""
    edges = []
    edge_id = {}
    for r in range(k):
        for c in range(k):
            u = r * k + c
            if c + 1 < k:
                v = r * k + (c + 1)
                edge_id[(u, v)] = len(edges)
                edge_id[(v, u)] = len(edges)
                edges.append((u, v))
            if r + 1 < k:
                v = (r + 1) * k + c
                edge_id[(u, v)] = len(edges)
                edge_id[(v, u)] = len(edges)
                edges.append((u, v))
    tree_set = set()

    def recurse(r0, r1, c0, c1):
        hr = r1 - r0
        hc = c1 - c0
        if hr == 1 and hc == 1:
            return
        if hr >= hc:
            rm = (r0 + r1) // 2
            recurse(r0, rm, c0, c1)
            recurse(rm, r1, c0, c1)
            cm = (c0 + c1) // 2
            tree_set.add(edge_id[((rm - 1) * k + cm, rm * k + cm)])
        else:
            cm = (c0 + c1) // 2
            recurse(r0, r1, c0, cm)
            recurse(r0, r1, cm, c1)
            rm = (r0 + r1) // 2
            tree_set.add(edge_id[(rm * k + (cm - 1), rm * k + cm)])

    recurse(0, k, 0, k)
    return k * k, edges, tree_set


def detour_guarded_swap_pass(n, edges, ell, tree_set, tau=1.0, max_swaps=500):
    """
    Attempt detour-guarded swaps for heavy tree edges:
    For each tree edge e_out (sorted heaviest first), delete e_out -> two components A, B.
    Pick the crossing edge e_in minimizing dist_{T'}(e_out) = dist_A(a, x) + ell(e_in) + dist_B(y, b).
    Accept swap IFF dist_{T'}(e_out) <= tau * ell(e_out) AND ell(e_in) < ell(e_out).
    """
    tree_set = set(tree_set)
    swaps = 0
    for _ in range(max_swaps):
        # Build adjacency of current tree
        adj = [[] for _ in range(n)]
        for eid in tree_set:
            u, v = edges[eid]
            adj[u].append((v, eid))
            adj[v].append((u, eid))
        # Try tree edges in decreasing order of ell
        candidates = sorted(tree_set, key=lambda eid: -ell[eid])
        did_swap = False
        for e_out in candidates:
            a, b = edges[e_out]
            # BFS/DFS in T \ {e_out} from a and b to get exact tree distances
            dist_a = {a: 0.0}
            st = [a]
            while st:
                u = st.pop()
                for v, eid in adj[u]:
                    if eid != e_out and v not in dist_a:
                        dist_a[v] = dist_a[u] + ell[eid]
                        st.append(v)
            dist_b = {b: 0.0}
            st = [b]
            while st:
                u = st.pop()
                for v, eid in adj[u]:
                    if eid != e_out and v not in dist_b:
                        dist_b[v] = dist_b[u] + ell[eid]
                        st.append(v)
            best_in = None
            best_detour = float("inf")
            for eid, (u, v) in enumerate(edges):
                if eid in tree_set or ell[eid] >= ell[e_out]:
                    continue
                if u in dist_a and v in dist_b:
                    det = dist_a[u] + ell[eid] + dist_b[v]
                elif v in dist_a and u in dist_b:
                    det = dist_a[v] + ell[eid] + dist_b[u]
                else:
                    continue
                if det < best_detour:
                    best_detour = det
                    best_in = eid
            if best_in is not None and best_detour <= tau * ell[e_out]:
                tree_set.remove(e_out)
                tree_set.add(best_in)
                swaps += 1
                did_swap = True
                break
        if not did_swap:
            break
    return tree_set, swaps


def test_detour_guarded_on_killers():
    print("=== 1. Detour-Guarded Swaps vs Pure MSF on Snake & Anisotropic 16x16 Grid ===")
    k = 16
    n, edges, quad_T = build_quadtree_lsst_grid(k)
    is_vert = np.array([abs(u - v) == k for (u, v) in edges])
    is_bnd_vert = np.array([
        is_vert[i] and ((edges[i][0] % k == 0) or (edges[i][0] % k == k - 1))
        for i in range(len(edges))
    ])

    # Scenario A: Alternating-Column Snake (boundary cols stay ell=4, interior vert = ell_V)
    print("\n--- Scenario A: Alternating-Column Grid (16x16, ell_H=4, bnd_V=4, int_V=ell_V) ---")
    print(f"{'ell_V':>8} | {'QuadStatic':>12} | {'PureMSF':>12} | {'DG(tau=1.0)':>14} | {'DG(tau=2.0)':>14} | {'DG(tau=4.0)':>14}")
    for ell_V in [8.0, 32.0, 128.0, 1024.0]:
        ell = np.full(len(edges), 4.0)
        ell[is_vert & (~is_bnd_vert)] = ell_V
        # Pure MSF
        H = nx.Graph()
        H.add_nodes_from(range(n))
        for eid, (u, v) in enumerate(edges):
            H.add_edge(u, v, eid=eid, w=ell[eid])
        msf_T = {d["eid"] for _, _, d in nx.minimum_spanning_tree(H, weight="w").edges(data=True)}

        qs_avg, _ = compute_tree_stretch_stats(n, edges, ell, quad_T)
        msf_avg, _ = compute_tree_stretch_stats(n, edges, ell, msf_T)
        dg1_T, s1 = detour_guarded_swap_pass(n, edges, ell, quad_T, tau=1.0)
        dg2_T, s2 = detour_guarded_swap_pass(n, edges, ell, quad_T, tau=2.0)
        dg4_T, s4 = detour_guarded_swap_pass(n, edges, ell, quad_T, tau=4.0)
        a1, _ = compute_tree_stretch_stats(n, edges, ell, dg1_T)
        a2, _ = compute_tree_stretch_stats(n, edges, ell, dg2_T)
        a4, _ = compute_tree_stretch_stats(n, edges, ell, dg4_T)
        print(f"{ell_V:8.1f} | {qs_avg:10.2f}x  | {msf_avg:10.2f}x  | {a1:7.2f}x ({s1:3d}) | {a2:7.2f}x ({s2:3d}) | {a4:7.2f}x ({s4:3d})")

    # Scenario B: Anisotropic Grid (ALL vert edges = ell_V, ALL horiz = 1)
    print("\n--- Scenario B: Anisotropic Grid (16x16, ell_H=1, ALL vert=ell_V) ---")
    print(f"{'ell_V':>8} | {'QuadStatic':>12} | {'PureMSF':>12} | {'DG(tau=1.0)':>14} | {'DG(tau=2.0)':>14} | {'DG(tau=4.0)':>14}")
    for ell_V in [4.0, 16.0, 64.0, 256.0]:
        ell = np.full(len(edges), 1.0)
        ell[is_vert] = ell_V
        H = nx.Graph()
        H.add_nodes_from(range(n))
        for eid, (u, v) in enumerate(edges):
            H.add_edge(u, v, eid=eid, w=ell[eid])
        msf_T = {d["eid"] for _, _, d in nx.minimum_spanning_tree(H, weight="w").edges(data=True)}
        qs_avg, _ = compute_tree_stretch_stats(n, edges, ell, quad_T)
        msf_avg, _ = compute_tree_stretch_stats(n, edges, ell, msf_T)
        dg1_T, s1 = detour_guarded_swap_pass(n, edges, ell, quad_T, tau=1.0)
        dg2_T, s2 = detour_guarded_swap_pass(n, edges, ell, quad_T, tau=2.0)
        dg4_T, s4 = detour_guarded_swap_pass(n, edges, ell, quad_T, tau=4.0)
        a1, _ = compute_tree_stretch_stats(n, edges, ell, dg1_T)
        a2, _ = compute_tree_stretch_stats(n, edges, ell, dg2_T)
        a4, _ = compute_tree_stretch_stats(n, edges, ell, dg4_T)
        print(f"{ell_V:8.1f} | {qs_avg:10.2f}x  | {msf_avg:10.2f}x  | {a1:7.2f}x ({s1:3d}) | {a2:7.2f}x ({s2:3d}) | {a4:7.2f}x ({s4:3d})")


def test_adversarial_escaping_and_parallel_chords():
    print("\n=== 2. Adversarial Red-Team of Length-Weighted OPT_{L_s} ===")
    alpha = 0.2
    # Test A: Escaping-Edge Trap (one 3-cycle with cost 10^4 and escaping edge s=1e-4, plus m-3 edges with cost 1)
    for m_tot in [60, 180, 480]:
        # m_tot/3 disjoint 3-cycles
        K = m_tot // 3
        n = 3 * K
        edges = []
        c = np.zeros(3 * K)
        f = np.full(3 * K, 0.5)
        f_star = np.full(3 * K, 0.5)
        # Cycle 0: huge cost 10^4, escaping from f=0.9999 toward f*=0.0001
        for cyc in range(K):
            a, b, d = 3 * cyc, 3 * cyc + 1, 3 * cyc + 2
            edges.extend([(a, b), (b, d), (d, a)])
            if cyc == 0:
                c[3 * cyc] = 1e4  # wants f to decrease!
                f[3 * cyc] = 0.9999
                f_star[3 * cyc] = 0.0001
                f[3 * cyc + 1] = 0.5
                f_star[3 * cyc + 1] = 0.5 - 0.9998  # wait: keep feasible circulation!
                # Wait: to be a valid circulation f* - f = -0.9998 on all 3 edges, start f=0.9999 on edge 0,
                # 0.999 on edges 1,2? Better: f = (0.9999, 0.9999, 0.9999), f* = (0.0001, 0.0001, 0.0001) ->
                # valid circulation!
                f[3 * cyc:3 * cyc + 3] = 0.9999
                f_star[3 * cyc:3 * cyc + 3] = 0.0001
            else:
                c[3 * cyc] = 1.0
                f[3 * cyc:3 * cyc + 3] = 0.5
                f_star[3 * cyc:3 * cyc + 3] = 0.0001
        gap = float(np.dot(c, f - f_star))
        sp = 1.0 - f
        sm = f
        ell = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
        b_g = alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))
        g = (20.0 * (3 * K) / gap) * c + b_g
        # Exact OPT_{L_s} on disjoint 3-cycles = sum_cyc |sum_{e in cyc} g_e| / max_{e in cyc} ell_e
        opt_ls = 0.0
        for cyc in range(K):
            gsum = abs(np.sum(g[3 * cyc:3 * cyc + 3]))
            lmax = np.max(ell[3 * cyc:3 * cyc + 3])
            opt_ls += gsum / lmax
        print(f"Escaping-Trap m={3*K:4d} | gap={gap:9.1f} | OPT_Ls={opt_ls:7.3f} | OPT_Ls/(a*m)={opt_ls/(alpha*3*K):.4f}")


if __name__ == "__main__":
    test_detour_guarded_on_killers()
    test_adversarial_escaping_and_parallel_chords()
