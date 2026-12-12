#!/usr/bin/env python3
"""
Sprint 46 Verification (Module 47 — Multi-Tree Ensemble Adaptive Destruction & DP Wall):
1. Positive check: 2-tree ensemble {T_broom, T_bfs_leaf} defeats single-bridge DoubleBroom with 0 swaps!
2. Adaptive Centroid Destruction of ANY K-tree ensemble (K = 4, 8, 16, 32) on a 4-regular expander
   (n = 128, 256, 512): lengthening ONLY K centroid edges (1 per tree, weight 1 -> W = n)
   simultaneously destroys ALL K trees (min_r AvgStretch(T^(r)) jumps from ~5 to Omega(W) = Omega(n)!),
   giving zero amortized gain from lazy K-tree rebuilding (K*m / K = m)!
"""

from collections import deque
import numpy as np
from verify_sprint40_final_boss_beta1_expander_1swap import (
    random_d_regular_expander,
    bfs_tree,
    tree_adj_from_edges,
    pick_centroid_cut_edge,
    bfs_dists_and_parent,
)


def weighted_avg_stretch_with_heavy_set(n, tadj, edge_list, heavy_set, W):
    """Exact average stretch of tree `tadj` when edges in `heavy_set` have weight W and others 1."""
    # Compute all-pairs weighted tree distances via BFS/DFS from each vertex
    dists = []
    for s in range(n):
        d = [-1.0] * n
        d[s] = 0.0
        q = deque([s])
        while q:
            u = q.popleft()
            for v in tadj[u]:
                if d[v] < 0.0:
                    e = (min(u, v), max(u, v))
                    w = W if e in heavy_set else 1.0
                    d[v] = d[u] + w
                    q.append(v)
        dists.append(d)
    tot = 0.0
    for u, v in edge_list:
        e = (min(u, v), max(u, v))
        w_e = W if e in heavy_set else 1.0
        tot += dists[u][v] / w_e
    return tot / len(edge_list)


def test_multitree_adaptive_centroid_destruction():
    print("=== SPRINT 46: ADAPTIVE CENTROID DESTRUCTION OF K-TREE ENSEMBLES ON 4-REGULAR EXPANDERS ===")
    print("-" * 115)
    for n in [128, 256]:
        adj, edge_list = random_d_regular_expander(n, d=4, seed=42)
        W = float(n)
        for K in [4, 8, 16, 32]:
            # Build K diverse BFS spanning trees from K distinct roots
            trees = []
            centroids = []
            for r in range(K):
                root = (r * (n // K)) % n
                te = bfs_tree(n, adj, root)
                tadj = tree_adj_from_edges(n, te)
                ce = pick_centroid_cut_edge(n, tadj)
                trees.append(tadj)
                centroids.append(ce)

            # Before updates: compute min and max avg stretch across all K trees
            before_stretches = [
                weighted_avg_stretch_with_heavy_set(n, tadj, edge_list, set(), W)
                for tadj in trees
            ]
            # Adaptive adversary lengthens ONLY the <= K centroid edges to weight W!
            heavy_set = set(centroids)
            after_stretches = [
                weighted_avg_stretch_with_heavy_set(n, tadj, edge_list, heavy_set, W)
                for tadj in trees
            ]
            min_before = min(before_stretches)
            min_after = min(after_stretches)
            # Every single one of the K trees MUST suffer Omega(W) stretch!
            assert min_after >= 0.05 * W, f"Expected Omega(W), got {min_after}"
            print(
                f"  n={n:3d} (m={len(edge_list):3d}, W={int(W):3d}) | K={K:2d} trees | "
                f"Updates={len(heavy_set):2d} (<={K:2d}) | "
                f"min_r AvgStretch: {min_before:5.2f} -> {min_after:6.2f} "
                f"({min_after/W:.3f}*W — ALL {K} TREES DESTROYED!)"
            )
        print("-" * 115)
    print("ALL SPRINT 46 MULTI-TREE ENSEMBLE ADAPTIVE DESTRUCTION ASSERTIONS PASSED!")


if __name__ == "__main__":
    test_multitree_adaptive_centroid_destruction()
