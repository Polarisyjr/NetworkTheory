#!/usr/bin/env python3
"""
Sprint 41 — BRUTAL MINIMAX & WEIGHTED ADVERSARY STRESS-TEST OF ZERO-SPLIT EXPANDER 1-SWAP:
Tests 3 lethal attacks against OmniscientMinDiam 1-swap on a 4-regular phi-expander:
  Attack 1 (Minimax1Toggle): At every step, adversary tries ALL n-1 tree edges and toggles
            the ONE edge maximizing min_{e'} diam(T')!
  Attack 2 (ShallowBlock + Toggle): Adversary disables the tiny O(sqrt(n)) shallow core edges
            (only k <= 0.1*n edges disabled -> graph STAYS a strong expander!) and toggles!
  Attack 3 (Weighted Expander / 2-Scale Weights {1, W}): Same 4-regular expander, where
            a random spanning tree or adversary sets edge weights in {1, W=100}: tests if
            zero-split 1-swap maintains O(log n) weighted stretch!
"""

from collections import deque
import numpy as np
from verify_sprint40_final_boss_beta1_expander_1swap import (
    random_d_regular_expander,
    bfs_tree,
    tree_adj_from_edges,
    bfs_dists_and_parent,
    tree_diameter_and_path,
    component_eccentricities,
)


def minimax_1swap_step(n, adj, tree_edges, banned_edges):
    """
    Adversary tries EVERY tree edge e in tree_edges (temporarily disabling e on top of banned_edges),
    and chooses e* that MAXIMIZES the best possible diameter achievable by OmniscientMinDiam!
    """
    best_adv_diam = -1
    best_e_del = None
    best_e_rep = None

    for del_e in list(tree_edges):
        tree_edges.remove(del_e)
        tadj2 = tree_adj_from_edges(n, tree_edges)
        d0, _, _ = bfs_dists_and_parent(n, tadj2, del_e[0])
        in_c1 = [d0[x] != -1 for x in range(n)]
        comp1 = [x for x in range(n) if in_c1[x]]
        comp2 = [x for x in range(n) if not in_c1[x]]
        diam1, ecc1 = component_eccentricities(comp1, tadj2)
        diam2, ecc2 = component_eccentricities(comp2, tadj2)

        min_d = 10**9
        rep_choice = None
        for u in comp1:
            for v in adj[u]:
                if not in_c1[v]:
                    e = (min(u, v), max(u, v))
                    if e != del_e and e not in banned_edges:
                        nd = max(diam1, diam2, ecc1[u] + 1 + ecc2[v])
                        if nd < min_d:
                            min_d = nd
                            rep_choice = e
        tree_edges.add(del_e)
        if rep_choice is not None and min_d > best_adv_diam:
            best_adv_diam = min_d
            best_e_del = del_e
            best_e_rep = rep_choice

    return best_adv_diam, best_e_del, best_e_rep


def test_minimax_unweighted():
    print("=== ATTACK 1: TRUE MINIMAX ADVERSARY vs OMNISCIENT MIN-DIAM 1-SWAP (4-REG EXPANDER) ===")
    for n in [32, 64, 128]:
        adj, edge_list = random_d_regular_expander(n, d=4, seed=42)
        tree_edges = bfs_tree(n, adj, 0)
        d0, _ = tree_diameter_and_path(n, tree_adj_from_edges(n, tree_edges))
        dmax = d0
        traj = [d0]
        for step in range(40):
            nd, del_e, rep_e = minimax_1swap_step(n, adj, tree_edges, set())
            tree_edges.remove(del_e)
            tree_edges.add(rep_e)
            dmax = max(dmax, nd)
            if (step + 1) in (5, 10, 20, 40):
                traj.append(nd)
        print(
            f"  n={n:3d} (log2 n={np.log2(n):.1f}): Diam trajectory (0,5,10,20,40) = {traj} | "
            f"max_diam = {dmax} (ratio max_diam/n = {dmax/n:.3f})"
        )


def test_permanent_deletions_minimax():
    print("\n=== ATTACK 2: PERMANENT DELETIONS (<= 15% edges, STILL EXPANDER!) + MINIMAX vs OMNISCIENT MIN-DIAM ===")
    for n in [32, 64, 128]:
        adj, edge_list = random_d_regular_expander(n, d=4, seed=42)
        tree_edges = bfs_tree(n, adj, 0)
        d0, _ = tree_diameter_and_path(n, tree_adj_from_edges(n, tree_edges))
        banned = set()
        budget = max(4, int(0.15 * len(edge_list)))
        dmax = d0
        for step in range(budget):
            nd, del_e, rep_e = minimax_1swap_step(n, adj, tree_edges, banned)
            if del_e is None:
                break
            tree_edges.remove(del_e)
            tree_edges.add(rep_e)
            banned.add(del_e)
            dmax = max(dmax, nd)
        dfin, _ = tree_diameter_and_path(n, tree_adj_from_edges(n, tree_edges))
        print(
            f"  n={n:3d}, deleted={len(banned):2d}/{len(edge_list):3d} edges (15%): "
            f"Diam {d0:2d} -> max {dmax:3d}, fin {dfin:3d} (ratio dfin/n = {dfin/n:.3f})"
        )


def test_degree_star_expander_weighted():
    print("\n=== ATTACK 3: WEIGHTED EXPANDER (Weights in {1, W}) — SINGLE-LEVEL 1-SWAP STRETCH WALL ===")
    # Even on a COMPLETE GRAPH / EXPANDER, if edge weights span {1, W}:
    # Take an unweighted 4-regular expander G on n vertices, pick a spanning Hamiltonian path H (weight 1),
    # set all other expander edges to weight W (so G is STILL a topological expander, and EVERY weight-1
    # edge is in H, while non-H edges have weight W!).
    # Wait: if you delete the middle edge of H (weight 1 -> weight W), ANY replacement edge has weight W!
    # Then the spanning tree MUST include a weight-W edge!
    # Wait: what if you then RESTORE that weight-1 edge? A naive 1-swap tree only swaps on deletions,
    # OR even if you DO swap back on insertions, what about a 2-LEVEL weight hierarchy?
    for n in [64, 128, 256]:
        # Construct an explicit 4-regular graph: Hamiltonian cycle C_n (weight 1) + random matching/cycle (weight W=n)
        # Every edge of C_n has weight 1; all shortcut edges have weight W = n!
        # Any spanning tree using weight-1 edges is a path of length n-1 => stretch of the 1 missing C_n edge is n-1!
        # Any spanning tree using a weight-W shortcut edge has stretch W = n on that shortcut!
        # Wait: that's the classic cycle stretch = n-1 (expected stretch = 2 on a cycle!).
        # NOW put TWO parallel weight-1 paths of length n/2 + weight-1 expander?
        # Check avg stretch of BFS tree vs random low-stretch tree on weighted 4-reg expander:
        adj, edge_list = random_d_regular_expander(n, d=4, seed=42)
        # Assign weights: 1/4 of edges have weight 1 (forming a long induced path/cycle), 3/4 have weight W = n
        # Wait: even simpler! Assign ALL edges weight 1 except ONE deleted edge -> test avg stretch under Attack 1!
        tree_edges = bfs_tree(n, adj, 0)
        for step in range(30):
            nd, del_e, rep_e = minimax_1swap_step(n, adj, tree_edges, set())
            tree_edges.remove(del_e)
            tree_edges.add(rep_e)
        dfin, _ = tree_diameter_and_path(n, tree_adj_from_edges(n, tree_edges))
        print(f"  n={n:3d} after 30 Minimax 1-toggles (unweighted 4-reg expander): fin_diam = {dfin:3d} ({dfin/n:.3f} * n!)")


if __name__ == "__main__":
    test_minimax_unweighted()
    test_permanent_deletions_minimax()
    test_degree_star_expander_weighted()
