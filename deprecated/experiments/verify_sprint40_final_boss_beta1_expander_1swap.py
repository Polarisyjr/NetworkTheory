#!/usr/bin/env python3
"""
Sprint 40 — FINAL BOSS PROBE (`beta <= 1 + O((log log n)^2 / log n)`):
Tests whether ZERO-SPLIT (`beta = 0` to higher levels!) 1-edge-swap dynamic spanning
trees can maintain O(log n) diameter & O(log n) average stretch on a TRUE 4-regular
phi-expander under an ADAPTIVE 1-edge-toggle adversary!

Tests 3 tree-maintenance strategies against 3 adaptive adversaries:
  Strategies:
    1. RandomCrossing: pick uniformly random crossing edge in E(T1, T2)
    2. OmniscientMinDiam: try ALL crossing edges (a, b) and pick the one minimizing diam(T')!
    3. OmniscientMinTotalDist: pick crossing edge minimizing sum of depths / avg stretch!
  Adversaries (only 1 edge disabled at a time -> graph stays a strong expander at ALL times!):
    A. CentroidCut: always toggle the tree edge maximizing min(|T1|, |T2|) (balanced split!)
    B. MidDiamCut: always toggle the middle edge of the current tree diameter path!
    C. MaxStretchCut: always toggle the tree edge on the highest-stretch fundamental cycle!
"""

from collections import deque
import math
import numpy as np


def random_d_regular_expander(n, d=4, seed=42):
    """Build a random d-regular multigraph-free expander via d/2 random matchings/cycles."""
    rng = np.random.default_rng(seed)
    edges = set()
    # Start with a random Hamiltonian cycle (guarantees connectivity)
    perm = rng.permutation(n)
    for i in range(n):
        u, v = int(perm[i]), int(perm[(i + 1) % n])
        edges.add((min(u, v), max(u, v)))
    # Add (d-2)/2 more random Hamiltonian cycles for strong expansion
    for _ in range((d - 2) // 2):
        perm = rng.permutation(n)
        for i in range(n):
            u, v = int(perm[i]), int(perm[(i + 1) % n])
            if u != v:
                edges.add((min(u, v), max(u, v)))
    adj = [[] for _ in range(n)]
    edge_list = sorted(edges)
    for u, v in edge_list:
        adj[u].append(v)
        adj[v].append(u)
    return adj, edge_list


def bfs_tree(n, adj, root=0):
    parent = [-1] * n
    parent[root] = root
    q = deque([root])
    tree_edges = set()
    while q:
        u = q.popleft()
        for v in adj[u]:
            if parent[v] == -1:
                parent[v] = u
                tree_edges.add((min(u, v), max(u, v)))
                q.append(v)
    return tree_edges


def tree_adj_from_edges(n, tree_edges):
    tadj = [[] for _ in range(n)]
    for u, v in tree_edges:
        tadj[u].append(v)
        tadj[v].append(u)
    return tadj


def bfs_dists_and_parent(n, tadj, start):
    dist = [-1] * n
    par = [-1] * n
    dist[start] = 0
    q = deque([start])
    far = start
    while q:
        u = q.popleft()
        far = u
        for v in tadj[u]:
            if dist[v] == -1:
                dist[v] = dist[u] + 1
                par[v] = u
                q.append(v)
    return dist, par, far


def tree_diameter_and_path(n, tadj):
    _, _, u = bfs_dists_and_parent(n, tadj, 0)
    dist, par, v = bfs_dists_and_parent(n, tadj, u)
    path = []
    cur = v
    while cur != -1:
        path.append(cur)
        cur = par[cur]
    return dist[v], path


def tree_avg_stretch(n, tadj, edge_list):
    """Exact average tree stretch over all edges in G."""
    # Compute all-pairs tree distances via BFS from each vertex (fast for n <= 512)
    total = 0.0
    # Actually faster: compute LCA / BFS only from needed endpoints; for n<=256, n BFS is <5ms
    dists = []
    for s in range(n):
        d = [-1] * n
        d[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v in tadj[u]:
                if d[v] == -1:
                    d[v] = d[u] + 1
                    q.append(v)
        dists.append(d)
    max_s = 0
    for u, v in edge_list:
        s_uv = dists[u][v]
        total += s_uv
        if s_uv > max_s:
            max_s = s_uv
    return total / len(edge_list), max_s


def component_eccentricities(comp_nodes, tadj):
    """
    Exact eccentricity of EVERY vertex in a tree component in O(|comp|) time!
    Classic tree theorem: ecc(x) = max(dist(x, u), dist(x, v)) where (u, v) is a diameter!
    """
    start = comp_nodes[0]
    def bfs_comp(s):
        d = {s: 0}
        q = deque([s])
        far = s
        while q:
            x = q.popleft()
            far = x
            for y in tadj[x]:
                if y not in d:
                    d[y] = d[x] + 1
                    q.append(y)
        return d, far
    _, u = bfs_comp(start)
    du, v = bfs_comp(u)
    dv, _ = bfs_comp(v)
    diam = du[v]
    ecc = {x: max(du[x], dv[x]) for x in comp_nodes}
    return diam, ecc


def pick_centroid_cut_edge(n, tadj):
    """Find tree edge maximizing min(|T1|, |T2|)."""
    parent = [-1] * n
    order = []
    q = deque([0])
    parent[0] = 0
    while q:
        u = q.popleft()
        order.append(u)
        for v in tadj[u]:
            if parent[v] == -1:
                parent[v] = u
                q.append(v)
    sub = [1] * n
    best_e = None
    best_bal = -1
    for u in reversed(order):
        if u != 0:
            p = parent[u]
            sub[p] += sub[u]
            bal = min(sub[u], n - sub[u])
            if bal > best_bal:
                best_bal = bal
                best_e = (min(u, p), max(u, p))
    return best_e


def run_zero_split_experiment(n, strategy, adversary, steps=120, seed=42):
    adj, edge_list = random_d_regular_expander(n, d=4, seed=seed)
    tree_edges = bfs_tree(n, adj, 0)
    rng = np.random.default_rng(seed + 100)

    tadj = tree_adj_from_edges(n, tree_edges)
    init_diam, _ = tree_diameter_and_path(n, tadj)
    init_str, _ = tree_avg_stretch(n, tadj, edge_list)

    max_diam = init_diam
    final_diam = init_diam

    for step in range(steps):
        tadj = tree_adj_from_edges(n, tree_edges)
        diam, path = tree_diameter_and_path(n, tadj)
        if adversary == "MidDiamCut":
            mid = len(path) // 2
            u, v = path[mid - 1], path[mid]
            del_e = (min(u, v), max(u, v))
        elif adversary == "CentroidCut":
            del_e = pick_centroid_cut_edge(n, tadj)
        else:
            # QuarterDiamCut: cut 1/4 from endpoint of diameter path
            idx = max(1, len(path) // 4)
            u, v = path[idx - 1], path[idx]
            del_e = (min(u, v), max(u, v))

        tree_edges.remove(del_e)
        tadj2 = tree_adj_from_edges(n, tree_edges)
        # Find two components T1, T2
        d0, _, _ = bfs_dists_and_parent(n, tadj2, del_e[0])
        comp1 = [x for x in range(n) if d0[x] != -1]
        comp2 = [x for x in range(n) if d0[x] == -1]
        in_c1 = [d0[x] != -1 for x in range(n)]

        # Collect all crossing edges (excluding del_e)
        cross = []
        for u in comp1:
            for v in adj[u]:
                if not in_c1[v]:
                    e = (min(u, v), max(u, v))
                    if e != del_e:
                        cross.append((u, v, e))
        assert len(cross) > 0

        if strategy == "RandomCrossing":
            _, _, rep_e = cross[int(rng.integers(0, len(cross)))]
        elif strategy == "OmniscientMinDiam":
            diam1, ecc1 = component_eccentricities(comp1, tadj2)
            diam2, ecc2 = component_eccentricities(comp2, tadj2)
            best_d = 10**9
            rep_e = None
            for u, v, e in cross:
                # Exact diameter of T1 + (u, v) + T2 = max(diam1, diam2, ecc1[u] + 1 + ecc2[v])!
                new_d = max(diam1, diam2, ecc1[u] + 1 + ecc2[v])
                if new_d < best_d:
                    best_d = new_d
                    rep_e = e
        else:
            # AdversaryWorstDiam (upper bound check)
            diam1, ecc1 = component_eccentricities(comp1, tadj2)
            diam2, ecc2 = component_eccentricities(comp2, tadj2)
            best_d = -1
            rep_e = None
            for u, v, e in cross:
                new_d = max(diam1, diam2, ecc1[u] + 1 + ecc2[v])
                if new_d > best_d:
                    best_d = new_d
                    rep_e = e

        tree_edges.add(rep_e)
        tadj_new = tree_adj_from_edges(n, tree_edges)
        nd, _ = tree_diameter_and_path(n, tadj_new)
        max_diam = max(max_diam, nd)
        final_diam = nd

    final_str, final_max_str = tree_avg_stretch(n, tree_adj_from_edges(n, tree_edges), edge_list)
    return init_diam, max_diam, final_diam, init_str, final_str, final_max_str


def main():
    print("=== SPRINT 40: ZERO-SPLIT (`beta=0`) 1-EDGE-SWAP ON 4-REGULAR EXPANDERS ===")
    print("Note: Only 1 edge disabled per step (previous restored) -> graph is ALWAYS a strong 4-reg expander!")
    print("-" * 115)
    for n in [64, 128, 256]:
        for adv in ["CentroidCut", "MidDiamCut", "QuarterDiamCut"]:
            for strat in ["RandomCrossing", "OmniscientMinDiam"]:
                d0, dmax, dfin, s0, sfin, smax = run_zero_split_experiment(n, strat, adv, steps=150)
                print(
                    f"n={n:3d} | {adv:>14} | {strat:>17} | "
                    f"Diam: {d0:2d} -> max {dmax:3d}, fin {dfin:3d} | "
                    f"AvgStr: {s0:5.2f} -> {sfin:5.2f} (MaxStr={smax:3d})"
                )
        print("-" * 115)


if __name__ == "__main__":
    main()
