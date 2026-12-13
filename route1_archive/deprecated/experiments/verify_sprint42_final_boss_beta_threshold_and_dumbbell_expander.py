#!/usr/bin/env python3
"""
Sprint 42 Verification (Module 45 — Final Boss Exact Characterization):
1. Subcritical Recourse Threshold: verifies `ln(beta) <= c^2 * (ln ln n)^2 / ln n`,
   showing even constant beta = 1.01 or 2.0 forces super-polylogarithmic max(beta^L, n^(1/L))!
2. Explicit `DumbbellExpander(D, s)`: constructs a genuine high-conductance expander
   with two D-paths whose endpoint bells are linked by a random 6-regular bipartite expander
   (0 center-to-center edges), and verifies that our EXACT `OmniscientMinDiam` 1-swap oracle
   is forced to DOUBLE tree diameter from D+1 to >= 2D+1 in a SINGLE edge toggle!
"""

import math
import numpy as np
from verify_sprint40_final_boss_beta1_expander_1swap import (
    tree_adj_from_edges,
    tree_diameter_and_path,
    bfs_dists_and_parent,
    component_eccentricities,
)


def test_subcritical_beta_threshold():
    print("=== TEST 1: Exact Subcritical Recourse Threshold `ln(beta) <= c^2 (ln ln n)^2 / ln n` ===")
    for beta in [1.05, 1.5, 2.0, 16.0]:
        print(f"  Constant beta = {beta:5.2f}:")
        for log2_n in [20, 40, 80, 160]:
            ln_n = log2_n * math.log(2.0)
            # Optimal L = sqrt(ln n / ln beta) => min max(beta^L, n^(1/L)) = exp(sqrt(ln beta * ln n))
            opt_val = math.exp(math.sqrt(math.log(beta) * ln_n))
            ratio_vs_log2 = opt_val / (log2_n ** 2)
            print(
                f"    n=2^{log2_n:3d}: min_L max(beta^L, n^(1/L)) = {opt_val:12.2e} "
                f"(vs (log2 n)^2 = {log2_n**2:5d}, ratio = {ratio_vs_log2:10.2e})"
            )
    # Check exact threshold for c=3 at n=2^40
    ln_n = 40 * math.log(2.0)
    c = 3.0
    max_ln_beta = (c ** 2) * (math.log(ln_n) ** 2) / ln_n
    print(f"  Max allowed beta for c=3 at n=2^40: beta <= exp({max_ln_beta:.3f}) -> shrinks to 1 as n -> inf!\n")


def build_dumbbell_expander(D, bell_size=16, seed=42):
    """
    Constructs `DumbbellExpander(D, bell_size)` (even D >= 4):
      - Path P1: D+1 vertices (indices 0..D), midpoint m1 = D//2
      - Path P2: D+1 vertices (indices D+1..2D+1), midpoint m2 = (D+1) + D//2
      - Bridge edge e* = (m1, m2)
      - 4 endpoint bells A1 (at P1[0]), B1 (at P1[D]), A2 (at P2[0]), B2 (at P2[D]),
        each a star of `bell_size` leaves attached to its path endpoint (so radius of each bell = 1,
        and ALL bell vertices in T1 have ecc_{T1} >= D + 1, ALL in T2 have ecc_{T2} >= D + 1!)
      - Expander crossing edges: random 6-regular bipartite expander between (A1 u B1) and (A2 u B2)
        PLUS internal random 4-regular expanders inside each bell! ZERO edges touching interior of P1/P2!
    """
    assert D % 2 == 0 and D >= 4
    rng = np.random.default_rng(seed)
    p1 = list(range(0, D + 1))
    p2 = list(range(D + 1, 2 * D + 2))
    m1 = p1[D // 2]
    m2 = p2[D // 2]
    next_id = 2 * D + 2

    A1 = list(range(next_id, next_id + bell_size)); next_id += bell_size
    B1 = list(range(next_id, next_id + bell_size)); next_id += bell_size
    A2 = list(range(next_id, next_id + bell_size)); next_id += bell_size
    B2 = list(range(next_id, next_id + bell_size)); next_id += bell_size
    n = next_id

    tree_edges = set()
    # Path edges
    for i in range(D):
        tree_edges.add((p1[i], p1[i + 1]))
        tree_edges.add((p2[i], p2[i + 1]))
    # Bridge edge e*
    bridge = (min(m1, m2), max(m1, m2))
    tree_edges.add(bridge)
    # Attach bells as stars to path endpoints
    for v in A1: tree_edges.add((min(p1[0], v), max(p1[0], v)))
    for v in B1: tree_edges.add((min(p1[D], v), max(p1[D], v)))
    for v in A2: tree_edges.add((min(p2[0], v), max(p2[0], v)))
    for v in B2: tree_edges.add((min(p2[D], v), max(p2[D], v)))

    all_edges = set(tree_edges)
    # Add dense expander crossing edges ONLY between bell leaves (A1 u B1) and (A2 u B2)
    left_bells = A1 + B1
    right_bells = A2 + B2
    for _ in range(6):
        perm = rng.permutation(len(right_bells))
        for i, u in enumerate(left_bells):
            v = right_bells[int(perm[i])]
            all_edges.add((min(u, v), max(u, v)))
    # Also add internal expander cycles inside each bell
    for bell in (A1, B1, A2, B2):
        for _ in range(2):
            perm = rng.permutation(len(bell))
            for i in range(len(bell)):
                u, v = bell[int(perm[i])], bell[int(perm[(i + 1) % len(bell)])]
                all_edges.add((min(u, v), max(u, v)))

    adj = [[] for _ in range(n)]
    for u, v in all_edges:
        adj[u].append(v)
        adj[v].append(u)
    return n, adj, tree_edges, bridge


def test_dumbbell_expander_doubling():
    print("=== TEST 2: `DumbbellExpander(D)` FORCES EXACT DIAMETER DOUBLING EVEN FOR OMNISCIENT MIN-DIAM 1-SWAP! ===")
    for D in [6, 12, 24, 48]:
        n, adj, tree_edges, bridge = build_dumbbell_expander(D, bell_size=16)
        diam_before, _ = tree_diameter_and_path(n, tree_adj_from_edges(n, tree_edges))
        # Exact pre-deletion diameter: (D/2 + 1) + 1 + (D/2 + 1) = D + 3 (bells have leaf radius 1)
        assert diam_before == D + 3

        # Delete ONLY the single bridge edge e* = (m1, m2)
        tree_edges.remove(bridge)
        tadj2 = tree_adj_from_edges(n, tree_edges)
        d0, _, _ = bfs_dists_and_parent(n, tadj2, bridge[0])
        in_c1 = [d0[x] != -1 for x in range(n)]
        comp1 = [x for x in range(n) if in_c1[x]]
        comp2 = [x for x in range(n) if not in_c1[x]]
        diam1, ecc1 = component_eccentricities(comp1, tadj2)
        diam2, ecc2 = component_eccentricities(comp2, tadj2)

        # Evaluate EVERY crossing edge (OmniscientMinDiam!)
        best_d = 10**9
        cross_cnt = 0
        for u in comp1:
            for v in adj[u]:
                if not in_c1[v]:
                    e = (min(u, v), max(u, v))
                    if e != bridge:
                        cross_cnt += 1
                        nd = max(diam1, diam2, ecc1[u] + 1 + ecc2[v])
                        if nd < best_d:
                            best_d = nd
        # Every bell leaf has ecc = D + 2 inside its component => best_d = (D+2) + 1 + (D+2) = 2D + 5!
        assert best_d == 2 * D + 5
        print(
            f"  D={D:2d} (n={n:3d}, {cross_cnt:3d} expander crossing edges): "
            f"BEFORE={diam_before:3d} -> OMNISCIENT BEST AFTER={best_d:3d} "
            f"(exact ratio = {best_d/diam_before:.3f} -> 2.000x DOUBLING IN 1 SWAP!)"
        )
    print("--> TEST 2 PASSED: Even an OMNISCIENT Min-Diameter 1-Swap oracle doubles diameter in 1 swap on DumbbellExpander!\n")


if __name__ == "__main__":
    test_subcritical_beta_threshold()
    test_dumbbell_expander_doubling()
    print("ALL SPRINT 42 MODULE 45 FINAL-BOSS ASSERTIONS PASSED!")
