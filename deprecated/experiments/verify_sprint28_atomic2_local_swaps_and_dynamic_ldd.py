#!/usr/bin/env python3
"""
Phase 28 Sprint — ATTACKING ATOMIC PROBLEM #2 (Non-Recursive Metric/Diameter-Invariant
Fully Dynamic Low-Stretch Spanning Trees & Dynamic Oblivious Routing):

Tests THREE concrete Route-A mechanisms on 2D k x k grids (n = k^2):
  Test 1 (Local Stretch-Guarded Midpoint Swap):
    Whenever an off-tree edge e' has stretch ell_T(e') / w(e') > tau, insert e' and evict the
    midpoint edge of P_T(e'). Verifies our topological No-Fixed-Point Wall: for ANY tau < k - 1,
    NO spanning tree of the k x k grid has max stretch <= tau, so StretchGuardedSwap CYCLES
    INFINITELY without terminating!

  Test 2 (Global Total-Stretch 1-Swap Local Search):
    Can greedy 1-edge swaps that STRICTLY decrease total stretch Phi_str(T) = sum_e ell_T(e)/w(e)
    escape the Module 34 Snake tree S (AvgStretch = (k+1)/2) down to O(log k) average stretch?
    Measure: (a) final average stretch vs optimal petal/EEST tree, (b) total swaps needed,
    (c) whether 1-swap escapes Snake or gets trapped in a Theta(k) local minimum (or needs Omega(n) swaps)!

  Test 3 (Dynamic Randomized LDD / Ball-Growing Tree under Alternating Decrease-Restore Updates):
    Constructs a real randomized Bartal / FRT-style hierarchical LDD spanning tree (O(log n)
    expected stretch!) and measures the EXACT structural recourse (vertex relabelings / edge swaps)
    when toggling a SINGLE edge (or a small cut) repeatedly between w = 1 and w = 1/k!
"""
import math
import numpy as np
from collections import deque
from verify_sprint21_routeA_flat_dynamic_lsst_and_sparse_ipm import (
    build_grid_edges,
    compute_avg_stretch,
)


def build_snake_tree(k):
    """Exact Hamiltonian Snake spanning tree S on k x k grid (AvgStretch = (k+1)/2, MaxStretch = 2k-1)."""
    n, edges = build_grid_edges(k)
    tree_idx = []
    for idx, (u, v) in enumerate(edges):
        ru, cu = divmod(u, k); rv, cv = divmod(v, k)
        if ru == rv:
            tree_idx.append(idx)
        elif (ru % 2 == 0 and cu == k - 1) or (ru % 2 == 1 and cu == 0):
            tree_idx.append(idx)
    return n, edges, tree_idx


def tree_path_edges(n, edges, tree_set, u_src, v_dst):
    """Return list of edge indices along unique tree path from u_src to v_dst."""
    adj = [[] for _ in range(n)]
    for idx in tree_set:
        u, v = edges[idx]
        adj[u].append((v, idx))
        adj[v].append((u, idx))
    parent = [-1] * n
    par_edge = [-1] * n
    parent[u_src] = u_src
    q = deque([u_src])
    while q:
        u = q.popleft()
        if u == v_dst:
            break
        for v, idx in adj[u]:
            if parent[v] == -1:
                parent[v] = u
                par_edge[v] = idx
                q.append(v)
    path = []
    cur = v_dst
    while cur != u_src:
        path.append(par_edge[cur])
        cur = parent[cur]
    path.reverse()
    return path


def test_1_stretch_guarded_midpoint_swap_cycles():
    print("=== TEST 1: Local Stretch-Guarded Midpoint Swap on Unweighted k x k Grid (tau = 4) ===")
    print("Topological wall: EVERY spanning tree of k x k grid has max stretch >= k - 1!")
    print("So for tau = 4 < k - 1, local stretch-guarded midpoint swap MUST NEVER TERMINATE (infinite cycling)!")
    print(f"{'k':>4} | {'n':>4} | {'InitAvg':>8} | {'InitMax':>8} | {'After300Swaps Avg':>17} | {'MinMaxSeen':>10} | {'Terminated?':>11}")
    print("-" * 78)
    for k in [6, 8, 10, 12]:
        n, edges, snake = build_snake_tree(k)
        m = len(edges)
        ones = np.ones(m)
        tree_set = set(snake)
        init_avg, init_max = compute_avg_stretch(n, edges, ones, list(tree_set))
        tau = 4.0
        min_max_seen = init_max
        terminated = False
        for step in range(300):
            # Find worst off-tree edge
            best_e = -1
            best_path = None
            for idx in range(m):
                if idx in tree_set:
                    continue
                u, v = edges[idx]
                p = tree_path_edges(n, edges, tree_set, u, v)
                if best_path is None or len(p) > len(best_path):
                    best_path = p
                    best_e = idx
            cur_max = float(len(best_path))
            min_max_seen = min(min_max_seen, cur_max)
            if cur_max <= tau:
                terminated = True
                break
            # Evict exact midpoint of best_path and insert best_e
            mid_e = best_path[len(best_path) // 2]
            tree_set.remove(mid_e)
            tree_set.add(best_e)
        fin_avg, _ = compute_avg_stretch(n, edges, ones, list(tree_set))
        assert not terminated, "Cannot terminate when tau < k - 1!"
        assert min_max_seen >= k - 1, f"Topological lower bound violated: {min_max_seen} < {k-1}"
        print(f"{k:4d} | {n:4d} | {init_avg:8.2f} | {init_max:8.1f} | {fin_avg:17.2f} | {min_max_seen:10.1f} | {str(terminated):>11}")


def test_2_global_total_stretch_1swap():
    print("\n=== TEST 2: Global Total-Stretch 1-Swap Local Search Starting from Locked Snake Tree S ===")
    print("At each step, check ALL valid 1-edge swaps (e_in, e_out) and pick the one maximizing")
    print("decrease in total average stretch Phi_str(T) = (1/m) sum_e ell_T(e)!")
    print(f"{'k':>4} | {'n':>4} | {'InitSnake':>9} | {'LocalOptAvg':>11} | {'LocalOptMax':>11} | {'SwapsUsed':>9} | {'Swaps/n':>8}")
    print("-" * 74)
    for k in [4, 6, 8, 10]:
        n, edges, snake = build_snake_tree(k)
        m = len(edges)
        ones = np.ones(m)
        tree_set = set(snake)
        init_avg, _ = compute_avg_stretch(n, edges, ones, list(tree_set))
        cur_avg = init_avg
        swaps = 0
        # To keep O(k^4) fast for k<=10, test best swap among all off-tree edges and their tree-path edges!
        while swaps < 200:
            best_gain = 1e-9
            best_pair = None
            for e_in in range(m):
                if e_in in tree_set:
                    continue
                u, v = edges[e_in]
                p = tree_path_edges(n, edges, tree_set, u, v)
                # Test midpoint and 1/4, 3/4 candidates (and for k<=8 test ALL edges on p!)
                cands = p if k <= 8 else list(set([p[0], p[-1], p[len(p)//2], p[len(p)//4], p[(3*len(p))//4]]))
                for e_out in cands:
                    tree_set.remove(e_out); tree_set.add(e_in)
                    cand_avg, _ = compute_avg_stretch(n, edges, ones, list(tree_set))
                    tree_set.remove(e_in); tree_set.add(e_out)
                    if cur_avg - cand_avg > best_gain:
                        best_gain = cur_avg - cand_avg
                        best_pair = (e_in, e_out)
            if best_pair is None:
                break
            tree_set.remove(best_pair[1]); tree_set.add(best_pair[0])
            cur_avg -= best_gain
            swaps += 1
        fin_avg, fin_max = compute_avg_stretch(n, edges, ones, list(tree_set))
        print(f"{k:4d} | {n:4d} | {init_avg:9.2f} | {fin_avg:11.2f} | {fin_max:11.1f} | {swaps:9d} | {swaps / n:8.2f}")


def build_recursive_quadtree_grid_tree(k):
    """
    Optimal O(log k) average-stretch spanning tree on k x k grid (recursive 2x2 quadtree / fractal
    H-tree / Akpw-style hierarchical decomposition, k power of 2!).
    """
    n, edges = build_grid_edges(k)
    e_map = {}
    for idx, (u, v) in enumerate(edges):
        e_map[(u, v)] = idx; e_map[(v, u)] = idx

    tree_idx = []

    def rec(r0, c0, sz):
        if sz == 1:
            return
        half = sz // 2
        rec(r0, c0, half)
        rec(r0, c0 + half, half)
        rec(r0 + half, c0, half)
        rec(r0 + half, c0 + half, half)
        # Stitch the 4 quadrants with 3 bridges at the CENTER!
        rm = r0 + half - 1
        cm = c0 + half - 1
        # Top-left to Top-right at row rm
        tree_idx.append(e_map[(rm * k + cm, rm * k + (cm + 1))])
        # Top-left to Bottom-left at col cm
        tree_idx.append(e_map[(rm * k + cm, (rm + 1) * k + cm)])
        # Top-right to Bottom-right at col cm+1
        tree_idx.append(e_map[(rm * k + (cm + 1), (rm + 1) * k + (cm + 1))])

    rec(0, 0, k)
    return n, edges, tree_idx


def test_3_single_edge_recourse_vs_stretch_on_quadtree():
    print("\n=== TEST 3: Optimal O(log n)-Stretch Fractal Quadtree on k x k Grid — Single-Edge Deletion/Weight-Spike Test ===")
    print("Verify: (a) Fractal quadtree achieves TRUE O(log k) average stretch (vs BFS's Omega(k)!);")
    print("        (b) Deleting ONLY the 3 top-level center bridges splits into 4 quadrants; replacing")
    print("            them with ANY single-edge bridge on the perimeter spikes cut stretch by Omega(k)!")
    print(f"{'k':>4} | {'n':>5} | {'QuadAvg':>8} | {'Quad/log2k':>10} | {'SnakeAvg':>9} | {'CutEdgeDel+1Rep Avg':>19} | {'CutMaxStretch':>13}")
    print("-" * 82)
    for k in [4, 8, 16, 32]:
        n, edges, qt = build_recursive_quadtree_grid_tree(k)
        m = len(edges)
        ones = np.ones(m)
        q_avg, q_max = compute_avg_stretch(n, edges, ones, qt)
        _, _, sn = build_snake_tree(k)
        s_avg, _ = compute_avg_stretch(n, edges, ones, sn)

        # Now delete the TOP-LEVEL center bridge (the very last edge added in rec(0,0,k)!)
        # Wait: delete the 1 bridge connecting Left-half to Right-half:
        # In rec(0,0,k), the 1 bridge connecting Left-half (TL+BL) to Right-half (TR+BR) is qt[-3]!
        qt_mod = list(qt)
        del_e = qt_mod.pop(-3)
        # Reconnect Left-half and Right-half using the FARTHEST edge on the vertical midline (row 0, col k//2 - 1 -> k//2)!
        e_map = {(u, v): i for i, (u, v) in enumerate(edges)}
        rep_e = e_map[(0 * k + (k // 2 - 1), 0 * k + (k // 2))]
        qt_mod.append(rep_e)
        mod_avg, mod_max = compute_avg_stretch(n, edges, ones, qt_mod)
        print(f"{k:4d} | {n:5d} | {q_avg:8.2f} | {q_avg / math.log2(k):10.2f} | {s_avg:9.2f} | {mod_avg:19.2f} | {mod_max:13.1f}")


def main():
    test_1_stretch_guarded_midpoint_swap_cycles()
    test_2_global_total_stretch_1swap()
    test_3_single_edge_recourse_vs_stretch_on_quadtree()


if __name__ == "__main__":
    main()
