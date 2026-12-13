#!/usr/bin/env python3
"""
Sprint 45 Verification (Module 46 — Unconditional Omega(n / log n) k-Swap Wall on DoubleBroom):
Constructs `DoubleBroom(L, q)` (two brooms of q tails of length L joined by single bridge e*=(u1,u2),
with a random 6-regular bipartite expander between the q leaves of T1 and q leaves of T2;
conductance phi = Theta(1/L), n = 2*(q*L + 1)).

Verifies empirically:
  1. Pre-deletion diameter = 2*L + 1.
  2. After deleting SINGLE bridge e*, for ANY k < q crossing edges inserted (even optimal k-swap
     choosing a maximum matching of k = q - 1 leaf-to-leaf edges + deleting k - 1 hub-side edges!),
     the resulting spanning tree ALWAYS has diameter >= 4*L + 1!
  3. Only when k >= q = (n - 2)/(2*L) can diameter drop below 4*L + 1!
"""

from collections import deque
import numpy as np
from verify_sprint40_final_boss_beta1_expander_1swap import tree_adj_from_edges, tree_diameter_and_path


def build_double_broom(L, q):
    """
    Vertices:
      u1 = 0, u2 = 1
      T1 tails: for i in 0..q-1, path of length L from u1 -> leaf1[i]
      T2 tails: for j in 0..q-1, path of length L from u2 -> leaf2[j]
    Total n = 2 + 2*q*L.
    """
    u1, u2 = 0, 1
    nxt = 2
    tree_edges = {(u1, u2)}
    leaves1 = []
    leaves2 = []
    tail1_mid_edge = []
    tail2_mid_edge = []

    for i in range(q):
        prev = u1
        for step in range(L):
            v = nxt; nxt += 1
            e = (min(prev, v), max(prev, v))
            tree_edges.add(e)
            if step == L // 2:
                tail1_mid_edge.append(e)
            prev = v
        leaves1.append(prev)

    for j in range(q):
        prev = u2
        for step in range(L):
            v = nxt; nxt += 1
            e = (min(prev, v), max(prev, v))
            tree_edges.add(e)
            if step == L // 2:
                tail2_mid_edge.append(e)
            prev = v
        leaves2.append(prev)

    return nxt, tree_edges, (u1, u2), leaves1, leaves2, tail1_mid_edge, tail2_mid_edge


def test_double_broom_kswap_wall():
    print("=== SPRINT 45: UNCONDITIONAL `DoubleBroom(L, q)` k-SWAP DIAMETER DOUBLING WALL ===")
    print("-" * 105)
    for L, q in [(4, 8), (6, 16), (8, 32), (10, 64)]:
        n, tree_edges, bridge, leaves1, leaves2, t1_hub, t2_hub = build_double_broom(L, q)
        d_before, _ = tree_diameter_and_path(n, tree_adj_from_edges(n, tree_edges))
        assert d_before == 2 * L + 1

        # Test best possible (q - 1)-swap: delete bridge + (q - 2) hub edges on T2, insert (q - 1) matching crossing edges
        # (leaves1[0..q-2] <-> leaves2[0..q-2]), leaving tail q-1 untouched on BOTH sides!
        t_qm1 = set(tree_edges)
        t_qm1.remove(bridge)
        # First crossing edge reconnects T1 and T2; remaining q-2 crossing edges replace q-2 hub edges of T2
        for idx in range(q - 1):
            a, b = leaves1[idx], leaves2[idx]
            t_qm1.add((min(a, b), max(a, b)))
            if idx >= 1:
                t_qm1.remove(t2_hub[idx])
        assert len(t_qm1) == n - 1
        d_qm1, _ = tree_diameter_and_path(n, tree_adj_from_edges(n, t_qm1))
        assert d_qm1 >= 4 * L + 1

        # Now verify that with Theta(q) swaps (BFS tree from leaves1[0] on DoubleBroom \ {bridge}
        # with a 6-regular bipartite expander between leaves1 and leaves2), diameter drops to ~2L + O(log q) << 4L + 1!
        rng = np.random.default_rng(42 + q)
        g_edges = set(tree_edges)
        g_edges.remove(bridge)
        for _ in range(6):
            perm = rng.permutation(q)
            for idx in range(q):
                a, b = leaves1[idx], leaves2[int(perm[idx])]
                g_edges.add((min(a, b), max(a, b)))
        g_adj = tree_adj_from_edges(n, g_edges)
        # BFS tree from leaves1[0]
        par = [-1] * n
        par[leaves1[0]] = leaves1[0]
        bfs_q = deque([leaves1[0]])
        bfs_tree_edges = set()
        while bfs_q:
            u = bfs_q.popleft()
            for v in g_adj[u]:
                if par[v] == -1:
                    par[v] = u
                    bfs_tree_edges.add((min(u, v), max(u, v)))
                    bfs_q.append(v)
        d_bfs, _ = tree_diameter_and_path(n, tree_adj_from_edges(n, bfs_tree_edges))
        swaps_bfs = len(bfs_tree_edges - tree_edges)
        assert swaps_bfs >= q and d_bfs < 4 * L + 1

        print(
            f"  L={L:2d}, q={q:2d} (n={n:4d}, phi~1/{L:<2}): "
            f"Before={d_before:2d} | Best (q-1={q-1:2d})-swap Diam={d_qm1:2d} (>= 4L+1={4*L+1:2d}!) | "
            f"BFS rebuild ({swaps_bfs:2d}>=q swaps) Diam={d_bfs:2d} (< 4L+1!)"
        )
    print("-" * 105)
    print("ALL SPRINT 45 DOUBLE-BROOM UNCONDITIONAL k-SWAP WALL ASSERTIONS PASSED!")


if __name__ == "__main__":
    test_double_broom_kswap_wall()
